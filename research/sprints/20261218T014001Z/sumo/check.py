"""H10b. Confirm public metadata by header and RNA profiles. Python 3, NumPy, pandas, SciPy, minimap2 2.27."""
from pathlib import Path
import gzip,re,sys,csv,subprocess as sp,threading,json,hashlib
from collections import Counter
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
N=60000
MM='Mus_musculus.GRCm38.cdna.all.fa.gz'
FILES=['GSE60691_processed_data_aso_wild_type.txt.gz','GSE60691_processed_data_krkr_sumo_mut.txt.gz']
def getmeta(root):
    z=list(csv.DictReader((root/'cen.tsv').open(),delimiter='\t'))
    g=(root/'GSE60691.txt').read_text()
    out={}
    for m in g.split('^SAMPLE = ')[1:]:
        gsm=m.splitlines()[0]
        t=re.search(r'!Sample_title = (\w+)',m)[1]
        srx=re.search(r'!Sample_relation = SRA: .*term=(SRX[0-9]+)',m)[1]
        row,=[r for r in z if r['experiment_accession']==srx]
        assert row['sample_title']==t and gsm+': '+t in row['experiment_title']
        assert row['sample_accession']in m and row['library_layout']=='PAIRED'
        assert int(row['base_count'])==202*int(row['read_count'])
        out[t]=row['run_accession']
    assert len(out)==len(set(out.values()))==12
    return out
def md5less(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def send(root,meta,handle,results):
    idx=json.loads((Path(__file__).parent/'small.json').read_text())
    with handle:
        for t,run in meta.items():
            p=root/'csmall'/(run+'.1')
            assert md5less(p)==idx[run]
            headers=Counter()
            with gzip.open(p,'rb')as f:
                for n in range(1,N+1):
                    h,r,u,v=[f.readline().strip()for _ in range(4)]
                    assert h.startswith(('@'+run+'.'+str(n)+' ').encode()) and h.endswith(b'/1')
                    path=h.split()[1].split(b':')
                    assert len(path)==7 and len(r)==len(v)==101 and u.startswith(b'+')
                    headers[tuple(w.decode()for w in path[:4])]+=1
                    handle.write(('>'+t+'.'+str(n)+'\n').encode()+r+b'\n')
            assert len(headers)==1
            instrument,batch,cell,lane=next(iter(headers))
            results.append(dict(title=t,accession=run,batch=batch,flowcell=cell,lane=lane,examined=N))
def gettx(root):
    out={}
    with gzip.open(root/MM,'rt')as f:
        for l in f:
            if l.startswith('>'):
                m=re.search(r' gene_symbol:(\S+)',l)
                if m:out[l[1:].split()[0]]=m[1]
    return out
def align(root,out,prog):
    m=getmeta(root);tx=gettx(root);summary=[]
    args=[prog,'-t','2','-x','sr','-c','--secondary=no',str(root/MM),'-']
    allcounts,strict=Counter(),Counter()
    with sp.Popen(args,stdin=sp.PIPE,stdout=sp.PIPE)as job:
        th=threading.Thread(target=send,args=(root,m,job.stdin,summary),daemon=True)
        th.start()
        for l in job.stdout:
            s=l.rstrip().split(b'\t')
            if b'tp:A:P' not in s:continue
            gene=tx.get(s[5].decode())
            if not gene:continue
            k=(gene,s[0].split(b'.')[0].decode())
            allcounts[k]+=1
            if int(s[11])>=20:strict[k]+=1
        th.join()
        assert job.wait()==0 and len(summary)==len(m)
    pd.DataFrame(summary).to_csv(out/'headers.csv',index=False)
    for label,counts in [('all',allcounts),('q20',strict)]:
        y=pd.Series(dict(counts)).unstack().fillna(0).astype(int)
        y.to_csv(out/('local-'+label+'.csv.gz'))
def matrix(root):
    a=[]
    for filename in FILES:
        d=pd.read_csv(root/filename,sep='\t',index_col=0)
        x=d.filter(regex='^RawFrags_')
        x.columns=[s[9:]for s in x.columns]
        a.append(x[~x.index.duplicated(keep=False)].dropna())
    return pd.concat(a,axis=1,join='inner')
def compare(root,out):
    x=matrix(root)
    assert len(x)>14000 and x.shape[1]==12
    rec=[]
    for label in ['all','q20']:
        y=pd.read_csv(out/('local-'+label+'.csv.gz'),index_col=0).reindex(x.index).fillna(0)
        for top in [None,200,'highflag','OK']:
            use=np.ones(len(x),bool)
            if top==200:use=x.sum(axis=1)<x.sum(axis=1).nlargest(top).min()
            if top in ['highflag','OK']:
                for name in FILES:
                    f=pd.read_csv(root/name,sep='\t',index_col=0)
                    f=f[~f.index.duplicated(keep=False)]
                    keep=(f.status!='HIDATA')if top=='highflag'else (f.status=='OK')
                    use&=keep.reindex(x.index).to_numpy(dtype=bool)
            a=x.loc[use]+.5
            b=y.loc[use]
            # Maximize log predicted proportion for observed prefix counts.
            v=b.T @ np.log(a/a.sum())
            # Also fit only each gene's between-sample allocation at each tested column.
            ref=np.log(a/a.sum())
            ref=ref.sub(ref.mean(axis=1),axis=0)
            center=b/b.sum()
            center=center.sub(center.mean(axis=1),axis=0)
            z=center.T@ref
            def ranks(h):
                p=h.div(h.sum(),axis=1).rank(axis=1)
                return p.sub(p.mean(axis=1),axis=0)
            w_ranks=ranks(b/b.sum()).T@ranks(a/a.sum())
            for method,w in [('log',v),('center',z),('ranks',w_ranks)]:
                ii,jj=linear_sum_assignment(-w.to_numpy())
                for i,j in zip(ii,jj):
                    rec.append(dict(mode=label,remove=top or 0,method=method,run_title=w.index[i],column=w.columns[j],
                        individually_best=w.iloc[i].idxmax(),matched_rank=w.iloc[i].rank(ascending=False).iloc[j]))
    r=pd.DataFrame(rec)
    r['same_group']=r.run_title.str.split('_').str[0]==r.column.str.split('_').str[0]
    r.to_csv(out/'match.csv',index=False)
    print(r.groupby(['mode','remove','method']).same_group.sum())
    print(r[(r['mode']=='all')&(r.remove=='highflag')&(r.method=='center')].to_string(index=False))
if __name__=='__main__':
    root,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
    if len(sys.argv)>3:align(root,out,sys.argv[3])
    compare(root,out)
