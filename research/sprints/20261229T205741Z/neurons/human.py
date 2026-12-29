"""Descriptive paired reanalysis of published normalized cell-line RNA quantities.
The source labels refer to publicly released cell lines. Do not infer identities.
"""
from common import *
from itertools import combinations
from collections import defaultdict,Counter
from scipy.stats import spearmanr

PEP='UTS2 CALCA CALCB VIP UCN UTS2B UTS2R'.split()
MN='MNX1 ISL1 ISL2 CHAT SLC18A3 SLC5A7'.split()
PAN='SNAP25 TUBB3 MAP2 ELAVL3 RBFOX3'.split()
CON='AR REST NEFH NEFL PRPH STMN2 SYP SLC17A6 PHOX2B LHX3 FOXP1 HOXC6 HOXC8 HOXC9 HOXA5 SOX2 PAX6 NES GFAP S100B OLIG2 COL1A1 MKI67'.split()
T=PEP+MN+PAN+CON
LINES='SBMA1E SBMA2E SBMA3E SBMA4E EKA TIGE9 YFE16 YFE19'.split()
GROUPS=['case1','case2','case3','case4','ctrlA','ctrlB','ctrlC1','ctrlC2']

def raw(folder,out):
    src=files(folder,['GSE142612','release96'])
    md=meta(src,'GSE142612')
    cols=[name+'_'+s for s in ['NT','P4'] for name in LINES]
    assert md['title'][0]==cols
    rows=[];xs=[];support=[];qc=[]
    paths=[a.rsplit('/',1)[-1] for a in md['supplementary_file_1'][0]]
    with tarfile.open(src['GSE142612_RAW.tar']) as f:
        assert sorted(paths)==sorted(i.name for i in f)
        for j,(sid,col,path) in enumerate(zip(md['geo_accession'][0],cols,paths)):
            assert path.startswith(sid+'_') and path.endswith(col+'.txt.gz')
            assert (md['characteristics_ch1'][1][j]=='disease state: control')==(j%8>=4)
            t=pd.read_csv(f.extractfile(path),compression='gzip',sep='\t',keep_default_na=False,dtype=str)
            assert t.columns[0]=='GeneSymbol' and t.columns[1].upper()==col
            s=t.iloc[:,0].tolist()
            if j==0:labels=s
            assert labels==s
            v=t.iloc[:,1].astype(float).to_numpy()
            assert np.isfinite(v).all() and v.min()>=0
            unit=v[v>0].min()
            err=abs(v/unit-np.rint(v/unit))
            qa=dict(line=GROUPS[j%8],fraction=col.split('_')[-1],rows=len(s),unique=len(set(s)),
                numeric=sum(i.isnumeric() for i in s),ensg=sum(i.startswith('ENSG') for i in s),
                nonzero=(v>0).sum(),unit=unit,max_integer_error=err.max(),
                over_01=int((err>.01).sum()),over_001=int((err>.001).sum()))
            qc.append(qa)
            xs.append(v);support.append(v/unit)
    freq=Counter(labels)
    ref=defaultdict(list)
    with gzip.open(src['Homo_sapiens.GRCh38.96.chr.gtf.gz'],'rt') as f:
        for l in f:
            if '\tgene\t' not in l:continue
            chr,_,_,start,end,_,strand,_,tags=l.split('\t')
            a=dict(re.findall(r'(\w+) "([^"]+)"',tags))
            if 'gene_name' in a:ref[a['gene_name']].append((a['gene_id'],chr,strand,start,end))
    sel=[]
    for k in T:
        a=ref[k]
        q=dict(gene=k,rows=freq[k],reference=len(a),ids='|'.join(i[0] for i in a),
               chrom='|'.join(i[1] for i in a))
        rows.append(q)
        if q['rows']==1 and q['reference']==1:sel.append(k)
    write(out,'human_symbols',rows)
    write(out,'human_library',qc)
    counts=Counter(x for x in labels if x.isnumeric())
    write(out,'human_numeric',[dict(label=k,n=v) for k,v in sorted(counts.items())])
    assert all(k in sel for k in PEP+MN+PAN)
    idx=[labels.index(k) for k in sel]
    def block(x):return np.array(x)[:,idx].reshape(2,8,len(idx))
    return block(xs),block(support),sel,pd.DataFrame(qc).max_integer_error.max()

def branches(z):
    # Averages always in transformed space for the contrast. The floor uses original units.
    yield 'donors',np.concatenate([z[:,:6],z[:,6:].mean(1,keepdims=True)],axis=1),4
    yield 'lines',z,4
    for j,k in [(7,'clone1'),(6,'clone2')]:yield k,np.delete(z,j,axis=1),4
    for j,k in enumerate(GROUPS[:6]+['ctrlC']):
        a=np.concatenate([z[:,:6],z[:,6:].mean(1,keepdims=True)],axis=1)
        yield 'drop_'+k,np.delete(a,j,axis=1),4-int(j<4)

def ranks(a,k):
    n=a.shape[0];choices=list(combinations(range(n),k))
    G=np.zeros((len(choices),n))
    for j,c in enumerate(choices):G[j,list(c)]=1.
    D=(G/k-(1-G)/(n-k)) @ a
    assert np.allclose(D[0],a[:k].mean(0)-a[k:].mean(0))
    return D

def run(folder,out):
    y,support,sel,error=raw(folder,out)
    print(y.shape,error,flush=True)
    def idx(names):return [sel.index(x) for x in names]
    W=PEP+['AR','motor','pan']
    def logplus(p):
        z=np.log2(y+p)
        m=np.median(z[:,:,idx(MN)],axis=-1);v=np.median(z[:,:,idx(PAN)],axis=-1)
        return z,m,v
    z,m,v=logplus(1)
    changes=z[1]-z[0]
    rows=[];controls=[]
    for j,code in enumerate(GROUPS):
        controls.append(dict(line=code,motor=np.median(changes[j,idx(MN)]),pan=np.median(changes[j,idx(PAN)]),
              motor_pos=np.sum(changes[j,idx(MN)]>0),pan_pos=np.sum(changes[j,idx(PAN)]>0)))
        for k,gene in enumerate(sel):
            rows.append(dict(line=code,gene=gene,NT=y[0,j,k],P4=y[1,j,k],delta=changes[j,k],
                 implied_NT=int(np.rint(support[0,j,k])) if error<.01 else None,
                 implied_P4=int(np.rint(support[1,j,k])) if error<.01 else None))
    write(out,'human_values',rows)
    write(out,'human_controls',controls)
    gates=[];summ=[];senses=[];background=[]
    for state,s,k in branches(y):
        for j,gene in enumerate(sel):
            for u,f in enumerate(['NT','P4']):
                a=s[u,:k,j];b=s[u,k:,j]
                passes=lambda t:int((t>=1).sum())
                gates.append(dict(grouping=state,gene=gene,fraction=f,n_case=k,n_ctrl=len(b),
                       case_above=passes(a),ctrl_above=passes(b),case_mean=a.mean(),ctrl_mean=b.mean(),
                       case_positive=(a>0).sum(),ctrl_positive=(b>0).sum(),
                       eligible=(passes(a)*2>=k or passes(b)*2>=len(b))))
    write(out,'human_floor',gates)
    for p in [1,.1,.5,5]:
        z,m,v=logplus(p)
        vals=np.dstack([z[:,:,idx(PEP+['AR'])],m,v])
        for adj,ref in [('none',0.),('motor',m[:,:,None]),('pan',v[:,:,None])]:
            for group,a,k in branches(vals-ref):
                for stat,t in [('NT',a[0]),('P4',a[1]),('paired',a[1]-a[0])]:
                    ca=t[:k].mean(0);ct=t[k:].mean(0)
                    if group in ['donors','lines'] and p==1:
                        D=ranks(t,k)
                        for i,gene in enumerate(W):
                            if adj!='none' and gene in ['motor','pan']:continue
                            contrast=D[:,i];obs=contrast[0];order=np.subtract.outer(t[:k,i],t[k:,i])
                            summar=dict(gene=gene,grouping=group,reference=adj,endpoint=stat,case=ca[i],
                                ctrl=ct[i],gap=obs,fold=2.**obs,higher=(order>0).sum(),ties=(order==0).sum(),pairs=order.size,
                                n=len(D),ge=(contrast>=obs-1e-10).sum(),le=(contrast<=obs+1e-10).sum(),
                                absolute=(np.abs(contrast)>=abs(obs)-1e-10).sum())
                            if i<len(PEP):summar['max7']=(np.abs(D[:,:len(PEP)]).max(1)>=abs(obs)-1e-10).sum()
                            summ.append(summar)
                    for i,gene in enumerate(W[:7]):
                        if p!=1 and group!='donors' and gene!='UTS2':continue
                        if adj!='none' and group!='donors' and gene!='UTS2':continue
                        senses.append(dict(gene=gene,grouping=group,reference=adj,p=p,endpoint=stat,gap=ca[i]-ct[i]))
        if p==1:
            _,a,k=next(branches(z))
            for j,gene in enumerate(sel):
                for name,t in [('NT',a[0]),('P4',a[1]),('paired',a[1]-a[0])]:
                    background.append(dict(gene=gene,endpoint=name,gap=t[:k,j].mean()-t[k:,j].mean(),
                      median_case=np.median(t[:k,j]),median_ctrl=np.median(t[k:,j])))
    write(out,'human_summary',summ);write(out,'human_context',background)
    write(out,'human_sensitivity',senses)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
