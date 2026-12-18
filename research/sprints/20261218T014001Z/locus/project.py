"""L06e/L07. Single-variant linkage projection. Public aggregate inputs.

Reads public 1000 Genomes reference data in memory only. Does not emit IDs
of participants, haplotypes, sample names or any per-person genotypes.
"""
import bisect,gzip,sys,hashlib,io
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.stats import spearmanr
import requests,openpyxl
from phase import PANEL,linindex,ranged,lines,SITES as REFS
from paired import load,subset,IDS,SITES

# MESA ST1 QTL groups. Omit 37 unassigned from reference weighting.
WEIGHTS={'AFR':433,'AMR':220,'EAS':267,'EUR':932}
# The following markers were named or were visible in a first top-four
# diagnostic at either platform, region or the historic core subwindow.
SEEN={int(k.split('_')[1]) for k in SITES.values()} | {
  66575024,66532797,66534693,66571797,67578269,67576245,67609218,67618909,
  67444424,67454051,67457109,67519774,66338287,66292493,66273879,66286318,
  67600595,67577165,67547160,67616907,67490099,67455273,67453998,67503496,
  48917663,48926218,48933294,54404242,66160140}


def shifts(path):
    """Use only the forward major X chain, one-based interval ends."""
    if not Path(path).exists():
        u='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz'
        r=requests.get(u,timeout=60)
        r.raise_for_status()
        Path(path).write_bytes(r.content)
    data=Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest()=='14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1'
    blocks=[]
    take=False
    for l in gzip.decompress(data).decode().splitlines():
        f=l.split()
        if not f:continue
        if f[0]=='chain':
            take=(f[2]=='chrX' and f[4]=='+' and f[7]=='chrX' and f[9]=='+' and f[12]=='8')
            if take:a,b=int(f[5]),int(f[10])
        elif take:
            m=int(f[0])
            blocks.append((a+1,a+m,b-a))
            if len(f)>1:a+=m+int(f[1]); b+=m+int(f[2])
            else:break
    starts=[a for a,_,_ in blocks]
    def lift(pos):
        i=bisect.bisect_right(starts,pos)-1
        if i<0 or pos>blocks[i][1]:return None
        return pos+blocks[i][2]
    for rs in set(SITES)&set(REFS):
        assert lift(int(SITES[rs].split('_')[1]))==REFS[rs][0]
    return lift


def prep(cache,book,chain):
    data=load(cache,'olink')
    x=subset(data,IDS[0])
    trans=subset(data,IDS[0],'trans')
    y=subset(load(cache,'soma'),IDS[1])
    assert x.keys()==y.keys() and x.keys().isdisjoint(trans)
    x.update(trans)
    seen=SEEN.copy()
    for r in openpyxl.load_workbook(book,read_only=True,data_only=True).worksheets[5].iter_rows(
            min_row=8629,max_row=8649,values_only=True):
        assert r[1]==IDS[0]
        seen.add(int(r[4].split(':')[1]))
    convert=shifts(chain)
    candidates={}
    counts=Counter()
    for k,v in x.items():
        counts[(v['kind'],'all')]+=1
        if v['chrom']!='X' or len(v['a'])!=1 or len(v['b'])!=1:continue
        counts[(v['kind'],'snv')]+=1
        p=convert(v['bp'])
        if p is None:continue
        key=p,v['b'],v['a']
        assert key not in candidates
        candidates[key]=k
        counts[(v['kind'],'mapped')]+=1
    print('candidates',counts,flush=True)
    return x,y,candidates,seen


def request_chunks(loc,idx):
    spans=[]
    for s in sorted({(p-1)>>14 for p,_,_ in loc}):
        a=idx[s];b=idx[s+1]+131071
        if spans and a<=spans[-1][1]+8192 and b-spans[-1][0]<5500000:
            spans[-1][1]=b
        else:
            spans.append([a,b])
    return spans


def download(candidates):
    with requests.Session() as sess:
        idx=linindex(sess)
        r=sess.get(PANEL,timeout=30)
        r.raise_for_status()
        p={k:(pop,grp,sex) for k,pop,grp,sex in
           (s.split()[:4] for s in r.content.splitlines()[1:] if s.strip())}
        header=next(x for x in lines(ranged(sess,0,131071)) if x.startswith(b'#CHROM\t'))
        ids=header.split(b'\t')[9:]
        assert set(ids)==set(p) and len(ids)==2504
        m=[p[k] for k in ids]
        panel,group,sex=[np.array([x.decode() for x in col]) for col in zip(*(z for z in m for _ in range(1+(z[2]==b'female'))))]
        assert len(panel)==3775
        # The predicted separator pattern guarantees expected ploidy across all calls.
        template=b'\t'.join(b'0|0' if z[2]==b'female' else b'0' for z in m)
        to0=bytes.maketrans(b'1',b'0')
        found={}
        spans=request_chunks(candidates,idx)
        print('ranges,bytes',len(spans),sum(b-a+1 for a,b in spans),flush=True)
        for a,b in spans:
            for trial in range(4):
                try:
                    buf=ranged(sess,a,b+(trial*4096))
                    break
                except Exception:
                    if trial==3:raise
            for l in lines(buf):
                if not l.startswith(b'X\t'):continue
                f=l.split(b'\t',9)
                key=(int(f[1]),f[3].decode(),f[4].decode())
                if key not in candidates or f[6]!=b'PASS' or f[8]!=b'GT':continue
                if f[9].translate(to0)!=template:continue
                tag=candidates[key]
                val=f[9].translate(None,b'|\t')
                if tag in found:assert found[tag]==val
                found[tag]=val
    tags=sorted(found,key=lambda k:int(k.split('_')[1]))
    g=np.frombuffer(b''.join(found[k] for k in tags),dtype='u1').reshape(len(tags),-1)-48
    assert g.shape[1]==len(panel) and g.max()==1
    return tags,g,panel,group,sex


def project(g,lead,panel,group,sex,pop,center,men=False):
    use=(sex=='male') if men else np.ones(len(sex),bool)
    if pop=='mix':
        weight=WEIGHTS
    elif pop=='EUR':
        weight={'EUR':1}
    else:
        weight={k:int(sum((group==k)&use)) for k in set(group)}
    # Each included region is weighted by its target sample count.
    w=np.zeros(len(group))
    for k,v in weight.items():
        take=(group==k)&use
        w[take]=v/take.sum()
    w/=w.sum()
    f=g @ w
    cov=g @ (w*g[lead])
    var=f.copy()
    if center=='none':
        cov-=f*f[lead]
        var-=f*f
    else:
        strata=panel if center=='panel' else group
        for k in sorted(set(strata)):
            wk=w*(strata==k)
            if wk.sum()==0:continue
            fk=g @ wk
            cov-=fk*fk[lead]/wk.sum()
            var-=fk*fk/wk.sum()
    return f,np.divide(cov,var,where=var>1e-8,out=np.full_like(var,np.nan))


def evaluate(tags,g,panel,group,sex,x,y,seen):
    anchor=SITES[1385699]
    lead=tags.index(anchor)
    effect=x[anchor]['beta']
    is_trans=np.array([x[k]['kind']=='trans' for k in tags])
    print('matching SNPs',len(tags),sum(~is_trans),sum(is_trans))
    eaf=np.array([x[k]['f'] for k in tags])
    obs=np.array([x[k]['beta'] for k in tags])
    obs_s=np.array([y[k]['beta'] if k in y else np.nan for k in tags])
    p=np.array([x[k]['p'] for k in tags])
    pos=np.array([x[k]['bp'] for k in tags])
    ar=(pos>=67543353)&(pos<=67730619)
    ac=g.sum(axis=1)
    elig=(ac>=10)&(ac<=g.shape[1]-10)
    keep=~np.isin(pos,list(seen))
    scenarios=[('mix','panel',False),('mix','group',False),('all','none',False),('all','panel',False),
               ('mix','panel',True),('EUR','panel',False)]
    base=None
    for pop,center,male in scenarios:
        f,r=project(g,lead,panel,group,sex,pop,center,male)
        pred=r*effect
        delta=np.abs(f-eaf)
        print('model',pop,center,'men' if male else 'both','median |AF gap|',round(float(np.median(delta)),4))
        if base is None:
            base=elig&(eaf>=.05)&(eaf<=.95)&(f>=.02)&(f<=.98)&keep
            print('all before exclusions / available / common uninspected')
            for label,mask in [('cis',~is_trans),('AR',ar),('trans',is_trans)]:
                print(label,sum(mask),sum(mask&elig),sum(mask&base),sum(mask&base&(p<5e-8)))
            print('diagnostics seen markers: id, MESA_EAF, mix_frequency, observed, projection')
            for k in [SITES[6152],SITES[5919162],SITES[2497935],SITES['AR_top'],'X_54404242_T_C']:
                if k in tags:
                    i=tags.index(k)
                    if elig[i]:print(k,*[round(float(v[i]),5) for v in (eaf,f,obs,pred)])
        def score(name,mask,actual=obs):
            q=mask&base&np.isfinite(pred)&np.isfinite(actual)
            if not q.sum():return
            t,z=actual[q],pred[q]
            print(name,len(t),int((t*z>0).sum()),
                  *[round(float(i),5) for i in [np.median(np.abs(t-z)),1-np.sum((t-z)**2)/np.sum(t**2),
                   np.corrcoef(t,z)[0,1],spearmanr(t,z).statistic,np.median(np.abs(t))]])
        print('slice N signs medianAE error_reduction r rho medianAbsObserved')
        score('AR_strong',ar&(p<5e-8))
        score('AR_all',ar)
        score('trans',is_trans)
        score('cis_strong',~is_trans&(p<5e-8))
        score('cis_all',~is_trans)
        score('Soma_cis_same_projection',~is_trans,obs_s)
        if (pop,center,male)==scenarios[0]:
            for w in sorted(set(pos[is_trans]//1000000)):
                mask=is_trans&(pos//1000000==w)
                if sum(mask&base)>=5:score('trans_'+str(w),mask)
            score('cis_AFgap_under_.03',(~is_trans)&(delta<.03))
            score('AR_AFgap_under_.03',ar&(delta<.03))
            score('trans_AFgap_under_.03',is_trans&(delta<.03))
            score('cis_excluding_central_500kb',(~is_trans)&(abs(pos-66605144)>250000))
            for k in ['X_54404242_T_C',SITES[6152]]:
                if k in tags:print('ratio observed/anchor',k,obs[tags.index(k)]/effect)


def run(cache,book,chain):
    x,y,c,seen=prep(cache,book,chain)
    evaluate(*download(c),x,y,seen)


if __name__=='__main__':run(*sys.argv[1:])
