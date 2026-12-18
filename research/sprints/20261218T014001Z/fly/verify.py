"""H09d. Verify fly RNA labels independently. Python 3 + minimap2 2.27, no raw read output."""
import sys,gzip,csv,hashlib,re,subprocess as sp,threading
from collections import Counter
from pathlib import Path
from geometry import read, np, pd
N=250000
RUNS={'SRR41339300':('GSM10147644','A104ARQ112-1'),
      'SRR41339295':('GSM10147649','A104SUMO-1')}
HASH={'SRR41339300':['dbf831ea31c2fe221e38b043125b4614b38dfb1ae67f3526f4c1b3b3c85cffb8','509aaf6f37fd4cdbb88678ed6b311210c0612d356eaff1995fea08a1f57b3ed0'],
      'SRR41339295':['f6bfdeb9d0ab47116cbb52dc9de0d652baeb036bdefc98b8a615cd9ab4f558e3','eb6eefb3252783650ae6f7f83ce59f478dc624a32bb75f172ab9b6270da33d05']}
def integrity(path,sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha,path
def gene_lookup(path):
    integrity(path,'9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4')
    with gzip.open(path,'rt')as f:
        return {l.split()[0][1:]:re.search(r' gene:(\S+)',l)[1]for l in f if l.startswith('>')}
def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def write_reads(root,run,sink,stats):
    # Match 12 exact bases on each side of each codon in the AR mRNA record M20132.1.
    # Coordinates were selected via translated alignment to P10275 (K388, K521).
    integrity(root/'arh.fa','84e548c6992f36dcccac78b28a68cc307d3524e5073239ba2e4bf5f91c0b505a')
    ref=''.join((root/'arh.fa').read_text().splitlines()[1:])
    sites=[1517,1919]
    assert [ref[i:i+3]for i in sites]==['AAG','AAA']
    keys=[(k,ref[i-12:i],ref[i+3:i+15]) for k,i in enumerate(sites)]
    f1,f2=[root/(run+'.fly.'+str(m+1))for m in [0,1]]
    for m,f in enumerate([f1,f2]):integrity(f,HASH[run][m])
    with sink,gzip.open(f1,'rb')as a,gzip.open(f2,'rb')as b:
        for j in range(1,N+1):
            obs=set()
            for m,f in enumerate([a,b]):
                h,s,p,q=[f.readline().rstrip()for z in range(4)]
                assert h.startswith(f'@{run}.{j} '.encode()) and h.endswith(f'/{m+1}'.encode()) and p.startswith(b'+')
                assert len(s)==len(q)==150
                if m==0:
                    prev=h[:-1]
                    sink.write(b'>'+str(j).encode()+b'\n'+s+b'\n')
                else:assert prev==h[:-1]
                seq=s.decode()
                for v,qual in [(seq,q),(rc(seq),q[::-1])]:
                    for k,l,r in keys:
                        st=v.find(l)
                        if st<0 or v[st+15:st+27]!=r:continue
                        cod=v[st+12:st+15]
                        aa='Lys' if cod in ('AAA','AAG')else 'Arg' if cod in ('CGA','CGG','CGC','CGT','AGA','AGG')else 'other'
                        obs.add((k+1,aa,'all'))
                        if min(qual[st:st+27])>=53:obs.add((k+1,aa,'Q20'))
            stats.update(obs)
            stats['pairs']+=1

def verify(root,run,program,tx):
    assert run in RUNS
    r,=[r for r in csv.DictReader((root/'flyena.tsv').open(),delimiter='\t')if r['run_accession']==run]
    assert r['library_name']==RUNS[run][0] and int(r['base_count'])==int(r['read_count'])*300
    assert r['library_layout']=='PAIRED'
    for m,url in enumerate(r['fastq_ftp'].split(';'),1):
        assert url.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+run+'_'+str(m)+'.fastq.gz')
    stats=Counter()
    cmd=[program,'-t','2','-a','-x','sr','--secondary=no',str(root/'fgseq.fa.gz'),'-']
    allmapped,top=Counter(),Counter()
    with sp.Popen(cmd,stdin=sp.PIPE,stdout=sp.PIPE)as job:
        t=threading.Thread(target=write_reads,args=(root,run,job.stdin,stats),daemon=True)
        t.start()
        for l in job.stdout:
            if l.startswith(b'@'):continue
            name,flag,trans,pos,qual,rest=l.split(b'\t',5)
            if int(flag)&(256+2048+4):continue
            gn='gene:'+tx[trans.decode()]
            allmapped[gn]+=1
            if int(qual)>=20:top[gn]+=1
        t.join()
        assert job.wait()==0 and stats['pairs']==N
    print(run,stats,flush=True)
    return allmapped,top,stats

def run(root,out,program):
    root,out=Path(root),Path(out)
    raw=read(root)['Head']
    tx=gene_lookup(root/'fgseq.fa.gz')
    res=[]
    obs=[]
    for label in RUNS:
        a,b,c=verify(root,label,program,tx)
        res.append((a,b))
        for k in [1,2]:
            for q in ['all','Q20']:
                obs.append(dict(run=label,site=k,filter=q,**{t:c[k,t,q]for t in ['Lys','Arg','other']}))
    pd.DataFrame(obs).to_csv(out/'site_check.csv',index=False)
    results=[]
    for m in [0,1]:
        counts=np.array([[z[m][g]for z in res]for g in raw.index])
        for cutoff in [0,10,50]:
            use=counts.sum(axis=1)>=cutoff
            # Symmetric selection by pooled read count. Compare the observed split
            # between runs with that predicted by the column pairs, omitting
            # constants that are the same for all candidate pairs.
            for i,j in [(i,j)for i in range(10,20)for j in range(10,20) if i!=j]:
                rates=(raw.iloc[:,[i,j]].values.astype(float)+.5)
                rates/=rates.sum(axis=0)
                weights=rates*counts.sum(axis=0)
                model=weights/weights.sum(axis=1,keepdims=True)
                score=np.sum(counts[use]*np.log(2*model[use]))
                results.append(dict(mapq=m*20,cutoff=cutoff,D=raw.columns[i],S=raw.columns[j],score=score,total=counts[use].sum()))
    df=pd.DataFrame(results)
    df['rank']=df.groupby(['mapq','cutoff']).score.rank(ascending=False)
    df.sort_values(['mapq','cutoff','rank']).to_csv(out/'column_match.csv',index=False)
    print(df[((df.D==RUNS['SRR41339300'][1])&(df.S==RUNS['SRR41339295'][1]))|(df['rank']<=1)].to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
