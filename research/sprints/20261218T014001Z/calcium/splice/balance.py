"""P65c,f. Re-read the three matrix rows directly. Contrast abundance and splicing."""
from injury import *
import re,hashlib,csv
from collections import Counter

ANNSHA='bb4e41893a8c3aef5ee543def18840654786508329f7d20c59166ccc64b2b57a'
SETS='Atp2a1 Atp2a2 Pln Sln Chrng Chrne Myh3 Myh8 Myh7 Myh4 Tnni1 Tnni2 Cacna1s Clcn1 Uchl1 Ppargc1a Hdac4 Myog Eda Eda2r Celf1 Mbnl1 Myh2 Myh1 Acta1 Ankrd1 Gadd45a'.split()


def direct(d,c,s,out):
    md,gs=prior(c,s)
    root=d/f'sra.junctions.{s}.ALL'
    known=[646993,647005,646997] if s==SEP[0] else [355931,355943,355933]
    regions=pd.read_table(str(root)+'.RR.gz',usecols=[0,1,2,4])
    for i,coords in zip(known,[A,B,K]):
        assert regions.iloc[i-1].to_list()==['chr7',*coords,'-']
    k=pd.read_table(str(root)+'.ID.gz')
    keys=k.merge(md.rename_axis('external_id').reset_index(),on='rail_id',validate='one_to_one')
    assert list(keys.rail_id)==list(k.rail_id)
    vals=np.zeros((len(md),3),dtype=int)
    key={str(u).encode():i for i,u in enumerate(known)}
    counts=Counter()
    with gzip.open(str(root)+'.MM.gz','rb') as f:
        while True:
            buf=f.readline()
            if buf[:1]!=b'%':break
        a,b,n=map(int,buf.split())
        assert a==len(regions) and b==len(keys)
        rows=0
        for line in f:
            rows+=1
            if not line.startswith((b'646',b'647',b'355')):continue
            r,j,v=line.split()
            if r not in key:continue
            vals[int(j)-1,key[r]]+=int(v)
        assert rows==n
    z=pd.DataFrame(vals,index=keys.external_id,columns=['j23','j21','skip']).loc[md.index]
    z['adultJ']=(z.j23+z.j21)/2
    z['fraction']=100*z['skip']/(z['skip']+z.adultJ)
    prev=pd.read_csv(out/'injury.csv')
    prev=prev[(prev.study==s)&(prev.window=='exact')&(prev.inclusion=='mean')].set_index('group')
    for arm,k in groups(md):
        if arm=='all':continue
        t=prev.loc[arm]
        v=z.loc[k]
        assert np.allclose(t[['skip','j23','j21']].to_numpy(float),v[['skip','j23','j21']].sum())
        assert np.isclose(t['mean'],v.fraction.mean(),rtol=1e-8)
    return md,gs,z


def more(d,c,s,out):
    md,gs,z=direct(d,c,s,out)
    ann=c/'mouse.gene_sums.M023.gtf.gz'
    assert hashlib.sha256(ann.read_bytes()).hexdigest()==ANNSHA
    genes={}
    with gzip.open(ann,'rt') as h:
        for row in h:
            if row.startswith('#'):continue
            g=re.search('gene_name "([^"]+)"',row)
            if g and g[1] in SETS:
                assert g[1] not in genes
                genes[g[1]]=re.search('gene_id "([^"]+)"',row)[1]
    mat=pd.read_table(c/('sra.gene_sums.'+s+'.M023.gz'),index_col=0,skiprows=2).T
    assert list(md.index)==list(mat.index)==list(gs.index)
    t=mat[[genes[g] for g in SETS]].copy()
    t.columns=SETS
    t['skip']=z['skip']
    t['meanInclusion']=z.adultJ
    # Normalize by total gene coverage or the median positive gene ratio.
    common=mat.loc[:,(mat>0).all(axis=0)]
    ratios=np.log2(common)
    size=2**(ratios-ratios.mean(axis=0)).median(axis=1)
    rows=[];tab=[]
    for ref,r in [('sums',gs/gs.mean()),('median',size/size.mean())]:
        q=t.div(r,axis=0)
        for arm,k in groups(md):
            if arm=='all':continue
            for g in q:
                v=q.loc[k,g]
                tab.append([s,ref,arm,g,len(v),v.sum(),v.mean(),v.min(),v.max(),v.gt(0).sum()])
        cases=([('DN_'+str(t),'CTL_'+str(t),True)for t in [0,1,3,7,14,30,90]] if s==SEP[0] else
               [('WT_VEH_DEN','WT_VEH_CON',False),('WT_NVS-HD1_DEN','WT_VEH_DEN',False),
                ('iRKO_VEH_DEN','WT_VEH_DEN',False)])
        for a,b,paired in cases:
            def idx(arm):
                w=md.loc[md.arm==arm]
                return w.sort_values('pair').index if paired else w.index
            for g in q:
                u,v=(q.loc[idx(k),g].values for k in (a,b))
                # log ratio of arithmetic means within experiment. No offsets.
                if min(np.sum(u)-np.max(u),np.sum(v)-np.max(v))<=0:
                    omitMin=omitMax=np.nan
                else:
                    m=(u.sum()-u)/(len(u)-1)
                    n=(v.sum()-v)/(len(v)-1)
                    drop=m/n if paired else np.r_[m/v.mean(),u.mean()/n]
                    omitMin,omitMax=np.log2(drop.min()),np.log2(drop.max())
                delta=np.log2(u.mean()/v.mean()) if min(u.mean(),v.mean())>0 else np.nan
                y=u-v if paired else (u[:,None]-v).ravel()
                rows.append([s,ref,a,b,g,delta,int(sum(y>0)),len(y),omitMin,omitMax])
    return rows,tab


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4]);sources(d,False)
    rows=[];tabs=[]
    for s in SEP:
        a,b=more(d,c,s,out)
        rows.extend(a);tabs.extend(b)
        print(s,len(a),len(b),flush=True)
    for name,r,columns in [
        ('balance',rows,'study method case ref measure effect positive comparisons omitMin omitMax'),
        ('levels',tabs,'study method arm measure n total mean min max detected')]:
        pd.DataFrame(r,columns=columns.split()).to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
