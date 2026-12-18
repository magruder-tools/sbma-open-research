"""X12b-c. Public mouse studies. Run after prepare.py and refstream.py."""
from pathlib import Path
import csv,os,sys,re,hashlib,subprocess as sp
import numpy as np,pandas as pd
from prepare import download,table,root,make_map
from atlasbins import profiles
from report import counts,read,six,summary

m05='Acta1 Ttn Ckm Myh1 Myh2 Myh4 Myh7 Neb Atp2a1 Tnnt3 Myl1'.split()
raw='GSE193539_Raw_gene_counts_matrix.txt.gz'
gencode='gencode.vM25.transcripts.fa.gz'

def fetch_common(cache):
    cache.mkdir(exist_ok=True,parents=True)
    common=table('../archive-check/results/inputs.tsv')
    for name in [gencode,raw]:
        r,=[v for v in common if v['name']==name]
        download(dict(**r,file=name),cache)

def extra(cache,label):
    rr=table('extended_'+label+'.tsv')
    assert len(rr)==(4 if label=='W' else 8)
    for r in rr:
        download(r,cache)
        old,=[x for x in table('reads.tsv') if x['block']=='second' and x['run']==r['run']]
        assert old['url']==r['url']
        with (cache/r['file']).open('rb') as f:
            assert hashlib.sha256(f.read(int(old['bytes']))).hexdigest()==old['sha256']
    p=Path(label.lower()+'_ext.txt')
    with p.open('w') as stream:
        for r in rr:
            stream.write(r['run']+'\t'+str(cache/r['file'])+'\n')
    dest=label.lower()+'_full.tsv'
    command=['./vote31','candidates.tsv','Mus_musculus.GRCm38.cdna.all.fa.gz',
         'Mus_musculus_aj.A_J_v1.cdna.all.fa.gz','extended31.tsv',dest,str(p),'700000','750000']
    err=sp.run(command,check=True,stderr=sp.PIPE,text=True).stderr
    assert dict(re.findall(r'(SRR\d+) (\d+) records',err))=={r['run']:'750000' for r in rr}
    assert Path('extended31.tsv').read_bytes()==Path('rb31.tsv').read_bytes()
    print(err)
    return read(dest)

def expression(cache):
    p=pd.read_csv(cache/raw,sep='\t',index_col=0)
    assert p.index.is_unique
    assert ' '.join(p.columns)=='EHX_S25 EHY_S26 EHZ_S27 EIA_S28 EIC_S30 EID_S31 EIE_S32 EIG_S34 EIH_S35 EII_S36 EIJ_S37 EIK_S38'
    return p*1e6/p.sum()

def setup(cache):
    _,ann=make_map(Path.cwd())
    a=profiles(Path.cwd())+.5
    strength=a.Limb_Muscle/a.drop(columns=['Limb_Muscle']).max(1)
    atlas=pd.read_csv('tissues.csv').set_index('gene')
    atlas['strength']=ann.symbol.map(strength)
    atlas['m05']=ann.symbol.isin(m05)
    ph=pd.read_csv(root.parent/'comparator'/'results'/'panel.csv')
    ph=ph[(ph.units=='counts')&(ph['mask']=='masked')]
    for name,d in ph.groupby('kind'):
        assert len(d)==75
        atlas['X01_'+name]=atlas.index.isin(d.gene)
    atlas['symbol']=ann.symbol
    p=expression(cache)
    w=p.iloc[:,:4].mean(1)
    d=p.iloc[:,4:7].mean(1)
    t=p.iloc[:,7:].mean(1)
    ratio=(1+w)/(1+.5*(d+t))
    for k,b in [('Whigh',ratio>=10),('DThigh',ratio<=.1),('other',(ratio<10)&(ratio>.1))]:
        atlas[k]=b
    atlas['W']=w
    atlas['D']=d
    atlas['T']=t
    atlas['muscle']=atlas.fourfold=='Limb_Muscle'
    for limit in [4,10,20,50,100]:
        atlas['limb'+str(limit)]=atlas.strength>=limit
    atlas['limb4to10']=atlas.muscle&atlas.strength.lt(10)
    return atlas

def mapping():
    assert hashlib.sha256(Path('specific.tsv').read_bytes()).hexdigest()=='779d7d6288bb97220d8cfafd144b3cbe89f635c47f6a9b3f80ef07c8145761e2'
    u=pd.read_csv('specific.tsv',sep='\t',index_col=0)
    assert len(u)==57684
    u['exact']=(u.genomic==1)&(u.tx>0)&(u.wrongg==0)&(u.wrongt==0)
    u['strict']=u.exact&(u.gnear==0)&(u.tnear==0)
    return u

def augment(a,info,m,i=2):
    v=counts(a,i).join(info,on='gene',validate='many_to_one').join(m)
    return v[(v.n>0)&(~v.chr.isin(six))]

def bins(t):
    yield 'all',t
    for tag in ['m05','X01_muscle','X01_neural','muscle','limb4to10','limb10','limb20','limb50','limb100','broad','Whigh','DThigh','other']:
        yield tag,t[t[tag].eq(True)]

def describe(t):
    v=summary(t)
    # Report reference for W and alternate for the reciprocal test. Third bases are separate.
    return dict(sites=len(t),genes=t.gene.nunique(),ref=int(t.b.sum()),alt=int(t.a.sum()),third=int(t.e.sum()),
                site_ref=1-v['fraction'],gene_ref=1-v['genes_equal'],pooled_ref=1-v['pooled'] if len(t)>0 else None)

def write(rows,outfile):
    outfile.parent.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(rows).to_csv(outfile,index=False,float_format='%.10g')

def wreport(a,info,m,out):
    frames=[];contrast=[]
    for run,x in [('all',a)]+list(a.groupby('run')):
        for qmin in ([2,0,3] if run=='all' else [2]):
            s=augment(x,info,m,qmin)
            for filt,t in [('base',s),('exact',s[s.exact]),('strict',s[s.strict])]:
                tags=dict(run=run,quality=qmin,filter=filt)
                for k,g in bins(t):
                    frames.append(dict(**tags,panel=k,**describe(g)))
                a1=t[t.muscle.eq(True)]
                b1=t[t.broad.eq(True)]
                assert not set(a1.gene)&set(b1.gene)
                remove=['none']+sorted(set(a1.gene)|set(b1.gene))
                for r in remove:
                    f=a1[a1.gene!=r];g=b1[b1.gene!=r]
                    contrast.append(dict(**tags,drop=r,n_muscle=len(f),n_broad=len(g),
                         site_difference=g.f.mean()-f.f.mean(),
                         gene_difference=g.groupby('gene').f.mean().mean()-f.groupby('gene').f.mean().mean(),
                         pooled_difference=g.a.sum()/g.n.sum()-f.a.sum()/f.n.sum()))
    write(frames,out/'x12_w.csv')
    diff=pd.DataFrame(contrast)
    write([dict(run=r,quality=q,filter=k,**{i:val for col in ['site_difference','gene_difference','pooled_difference']
              for i,val in [(col,g.iloc[0][col]),(col+'_min',g.iloc[1:][col].min()),(col+'_max',g.iloc[1:][col].max())]})
              for (r,q,k),g in diff.groupby(['run','quality','filter'])],out/'x12_difference.csv')
    s=augment(a,info,m)
    genes=[]
    for gene,v in s[s.muscle.eq(True)|s.m05.eq(True)|s.X01_muscle.eq(True)].groupby('gene'):
        z=v.iloc[0]
        genes.append(dict(gene=gene,**{k:z[k] for k in ['symbol','chr','m05','X01_muscle','muscle','strength','W','D','T']},
            **describe(v),strict_sites=v.strict.sum()))
    write(genes,out/'x12_genes.csv')
    b=pd.read_csv('rb31.tsv',sep='\t',header=None,index_col=0)
    write([dict(panel=k,sites=len(x),exact=x.exact.sum(),strict=x.strict.sum(),
       missing_genome=(x.genomic!=1).sum(),missing_tx=(x.tx<1).sum(),extra_genome=(x.wrongg>0).sum(),
       extra_tx=(x.wrongt>0).sum(),near_genome=(x.gnear>0).sum(),near_tx=(x.tnear>0).sum())
       for k,x in [('rb31',m.loc[b.index])]+list(bins(s))],out/'x12_mapping.csv')
    rows=[]
    for block,path in [('first','counts.tsv'),('second','later.tsv')]:
        b=read(path)
        b=b[b.study.isin(['193539','166655','185977','278035'])]
        for (study,group),g in b[b.group.isin(['WT','A','B','D','T','hippo_C57BL/6J'])].groupby(['study','group']):
            q=augment(g,info,m)
            for k,v in [('all',q),('W90',q[q.index.isin(s[s.f>=.90].index)])]:
                for tag,t in bins(v):
                    rows.append(dict(block=block,GSE=study,group=group,sites_rule=k,panel=tag,**describe(t)))
    write(rows,out/'x12_pilot.csv')

def run(cache,scratch,out):
    assert root not in out.parents and root!=out
    assert root not in scratch.parents and root!=scratch
    os.chdir(scratch)
    fetch_common(cache)
    if not Path('specific.tsv').exists():
        import refstream
        refstream.run(cache/gencode)
    w=extra(cache,'W')
    wreport(w,setup(cache),mapping(),out)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
