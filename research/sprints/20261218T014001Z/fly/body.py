"""H09e. First mate alignment midpoints and per-transcript bias."""
from verify import *
from fetch import THORAX
import json
K=150000

def one(root,run,mm):
    manifest=json.loads((Path(__file__).parent/'thorax.json').read_text())
    path=root/(run+'.fly.1')
    integrity(path,manifest[run][0])
    done=[]
    def writer(sink):
        with sink,gzip.open(path,'rb')as f:
            for j in range(1,K+1):
                h,s,p,q=[f.readline().rstrip()for _ in range(4)]
                assert h.startswith(f'@{run}.{j} '.encode()) and h.endswith(b'/1')
                assert len(s)==len(q)==150 and p.startswith(b'+')
                sink.write(b'>'+str(j).encode()+b'\n'+s+b'\n')
            done.append(True)
    rows=[]
    with sp.Popen([mm,'-x','sr','-c','--secondary=no','-t','2',str(root/'fgseq.fa.gz'),'-'],stdout=sp.PIPE,stdin=sp.PIPE)as job:
        t=threading.Thread(target=writer,args=(job.stdin,),daemon=True);t.start()
        for l in job.stdout:
            z=l.rstrip().split(b'\t')
            if b'tp:A:P' not in z:continue
            mid=(int(z[7])+int(z[8]))/(2*int(z[6]))
            rows.append((int(z[0]),z[5].decode(),int(z[6]),mid,int(z[11])))
        t.join();assert job.wait()==0 and done
    a=pd.DataFrame(rows,columns=['fragment','tx','nt','mid','mapq'])
    a=a[~a.fragment.duplicated(False)]
    a['rep']=THORAX.index(run)+1
    print(run,len(a),flush=True)
    return a
def run(root,out,mm):
    root,out=Path(root),Path(out)
    tx=gene_lookup(root/'fgseq.fa.gz')
    a=pd.concat([one(root,r,mm)for r in THORAX])
    a['gene']='gene:'+a.tx.map(tx)
    assert not a.gene.isna().any()
    v=read(root)['Thorax'].iloc[:,10:15].copy()
    v.columns=range(1,6)
    records=[]
    for mapq in [0,20]:
        w=a[a.mapq>=mapq]
        v2=w.groupby(['gene','rep']).size().unstack().fillna(0).reindex(v.index).fillna(0)
        f=(v+.5).div((v+.5).sum(axis=0),axis=1)
        scores=v2.T.values @ np.log(f.values)
        scores-=scores.max(axis=1,keepdims=True)
        print('within-Q112 log score relative to best, rows are public prefixes, columns are candidate counts')
        print(scores.round().astype(int))
        for b in [0,2000,5000,10000]:
            sub=w[w.nt>=b]
            counts=sub.groupby(['tx','rep']).size().unstack().fillna(0)
            common=counts.index[counts.min(axis=1)>=3]
            f=sub[sub.tx.isin(common)]
            g=f.groupby(['tx','rep']).mid.mean().unstack()
            h=f.groupby('rep').mid
            for i in range(1,6):
                if g.empty:continue
                records.append(dict(mapq=mapq,min_length=b,n_transcripts=len(common),rep=i,n=h.size()[i],
                    pooled_mean=h.mean()[i],mean=g[i].mean(),median=g[i].median(),
                    fraction_above_other_median=(g[i]>g.drop(columns=i).median(axis=1)).mean(),
                    n_total=len(sub[sub.rep==i])))
    res=pd.DataFrame(records)
    res.to_csv(out/'position.csv',index=False)
    print(res.pivot(index=['mapq','min_length','n_transcripts'],columns='rep',values='mean').round(4).to_string())
if __name__=='__main__':run(*sys.argv[1:])
