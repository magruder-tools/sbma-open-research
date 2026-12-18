"""Aggregate checks for Nicholas et al. and MESA Zenodo 17642645."""
import gzip,csv,collections as C
import sys, math
from pathlib import Path
import numpy as np
from scipy import stats,optimize
import openpyxl

IDS=('OID21451','seq.3083.71')
SITES={6152:'X_67545785_G_A',1385699:'X_66605144_C_T',5919162:'X_66645803_T_G',
       5918598:'X_66292493_T_A',73221564:'X_66734453_C_T',2497935:'X_67444424_A_G',
       'AR_top':'X_67578269_C_T'}


def load(cache,platform):
    d={}
    with gzip.open(Path(cache)/(platform+'.subset.tsv.gz'),'rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            tag=r['phenotype_id'].split('_')[0]
            chrom,bp,other,effect=r['variant_id'].split('_')
            assert (chrom,bp,other,effect)==tuple(r[k] for k in ['chromosome','base_pair_location','other_allele','effect_allele'])
            key=(tag,r['variant_id'])
            assert key not in d
            d[key]=dict(chrom=chrom,bp=int(bp),a=effect,b=other,kind=r['cis_trans'],
                        beta=float(r['beta']),se=float(r['standard_error']),
                        f=float(r['effect_allele_frequency']),p=float(r['p_value']))
    return d


def subset(data,id,kind='cis'):
    return {var:v for (tag,var),v in data.items() if tag==id and v['kind']==kind}


def pair_summary(x,y):
    assert x.keys()==y.keys() and all(x[k]['f']==y[k]['f'] for k in x)
    print('marker,ALTfreq,Olink_beta,se,p,Soma_beta,se,p,min_abs_z,normal_P_max,Bonf_4869')
    for rs,k in SITES.items():
        if k not in x:
            print('absent',rs)
            continue
        a,b=x[k],y[k]
        z=abs(a['beta']-b['beta'])/(a['se']+b['se'])
        p=2*stats.norm.sf(z)
        print(rs,a['f'],*[v[q] for v in (a,b) for q in ('beta','se','p')],round(z,3),format(p,'.5g'),
              format(min(1,p*len(x)),'.5g'),sep=',')
    zz=np.array([abs(x[k]['beta']-y[k]['beta'])/(x[k]['se']+y[k]['se']) for k in x])
    for region,lo,hi in [('cis',0,10**9),('AR',67543353,67730619),('core',67444424,67557166)]:
        tags=[k for k,a in x.items() if lo<=a['bp']<=hi]
        ix=[i for i,k in enumerate(x) if lo<=x[k]['bp']<=hi]
        print(region,len(tags),min(x[k]['bp'] for k in tags),max(x[k]['bp'] for k in tags),
              'Bonf paired',sum(2*stats.norm.sf(zz[ix])<.05/len(x)))
        for platform,q in zip(('Olink','Soma'),(x,y)):
            best=min(tags,key=lambda k:q[k]['p'])
            print(platform,best,q[best]['p'],'N_P5e-8',sum(q[k]['p']<5e-8 for k in tags))


def freq(x):
    for name,is_X in [('X',True),('Auto',False)]:
        a=np.array([r['f'] for r in x.values() if r['kind']=='cis' and (r['chrom']=='X')==is_X])
        def good(d):
            return np.abs(a*d-np.round(a*d))<.00025
        def top(lo,hi):
            return max((int(good(d).sum()),d) for d in range(lo,hi+1))
        print('frequency',name,len(a),'min/max',a.min(),a.max(),'below_.01',sum(a<.01),
              'max within 1800-3778',top(1800,3778),'in physical 2858-2899',top(2858,2899),
              'any denominator 2*(1889-k) for k<=0/1/2/5/20',[int(np.any([good(3778-2*i) for i in range(n+1)],axis=0).sum()) for n in [0,1,2,5,20]])


def supplement(book,data):
    z={}
    for platform,idx,table in [('Olink',5,data[0]),('Soma',4,data[1])]:
        checks=C.Counter()
        sets=C.defaultdict(set)
        counts=C.defaultdict(set)
        fqs=[]
        ids=set()
        for i,row in enumerate(book.worksheets[idx].values,1):
            if i<=3 or not row[0] or not str(row[4]).startswith('chr'):continue
            tag=row[1]
            sets[tag].add(row[0])
            counts[tag].add(row[20])
            loc=row[4]
            is_X=loc.startswith('chrX:')
            checks['X' if is_X else 'A']+=1
            if is_X and row[18]=='NA':checks['X_PAV_NA']+=1
            if not is_X and row[18]=='NA':checks['A_PAV_NA']+=1
            if not isinstance(row[10],(float,int)):continue
            fqs.append(row[10])
            vid=loc.removeprefix('chr').replace(':','_')
            if (tag,vid) not in table:continue
            a=table[tag,vid]
            ids.add(tag)
            checks['matched']+=1
            checks['same_beta']+=int(abs(row[6]-a['beta'])<1e-6)
            checks['minor']+=int(abs(row[10]-min(a['f'],1-a['f']))<.000051)
            checks['effect']+=int(abs(row[10]-a['f'])<.000051)
            checks['complement']+=int(abs(row[10]-1+a['f'])<.000051)
            if tag==IDS[0]:
                checks['EDAmatched']+=1
                checks['EDAminor']+=int(abs(row[10]-min(a['f'],1-a['f']))<.000051)
                checks['EDAeffect']+=int(abs(row[10]-a['f'])<.000051)
                if row[5] or vid==SITES[1385699]:
                    print('ST5',i,row[0],vid,row[9:15],row[18],row[20],a['f'])
        dif=C.Counter()
        for tag in counts:
            assert len(counts[tag])==1
            a=next(iter(counts[tag]))
            dif[a-len(sets[tag]) if isinstance(a,int) else str(a)]+=1
        print(platform,checks,sorted(ids),'nonnull K, max, above .5',len(fqs),max(fqs),sum(f>.5 for f in fqs),'reported minus found',dif)
    for idx in [2,16,18]:
        for i,row in enumerate(book.worksheets[idx].values,1):
            if IDS[0] in row:
                z[idx]=row
                print('sheet',idx,i,'EDA2R')
    return z


def correlation(z,x,y):
    r=z[2][6]
    print('r, 95% Fisher assuming iid',r,np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(1930-3)))
    def tr(t,d):
        return t/np.sqrt(t*t+d)
    def implied_df(t,p):
        return optimize.brentq(lambda d:stats.t.logsf(abs(t),d)+np.log(2)-np.log(p),500,3000)
    part=[]
    for j in (7,11):
        t,p=z[18][j:j+2]
        d=implied_df(t,p)
        print('age t,df_if_OLS,r_partial',t,d,tr(t,d))
        part.append(tr(t,d))
    a,b=part
    print('Age if comparable, illustrative',(r-a*b)/np.sqrt((1-a*a)*(1-b*b)))
    cor=[]
    for v in (x,y):
        c=[]
        for rs in (5919162,5918598):
            w=v[SITES[rs]]
            t=w['beta']/w['se']
            d=implied_df(t,w['p'])
            c.append(tr(t,d))
            print('marker, t,df_if_OLS,r_partial',rs,t,d,c[-1])
        cor.append(np.array(c))
    def resid(u):
        A,B=cor
        inv=np.linalg.inv([[1,u],[u,1]])
        rx=1-A @ inv @ A
        ry=1-B @ inv @ B
        if min(rx,ry)<=0:return np.nan
        return (r-A @ inv @ B)/np.sqrt(rx*ry)
    for bound in [0,np.sqrt(.1),.5,.75,.9]:
        v=np.array([resid(u) for u in np.linspace(-bound,bound,1001)])
        v=v[abs(v)<=1]
        print('2 tags if comparable, absLD <=',round(bound,4),'min max',np.min(v),np.max(v))


def run(cache,xlsx):
    data=[load(cache,p) for p in ('olink','soma')]
    x,y=[subset(d,t) for d,t in zip(data,IDS)]
    pair_summary(x,y)
    tran=subset(data[0],IDS[0],'trans')
    print('trans',len(tran),len(subset(data[1],IDS[1],'trans')),C.Counter(r['bp']//1000000 for r in tran.values()))
    print(min(tran.items(),key=lambda kv:kv[1]['p']))
    freq(data[0])
    z=supplement(openpyxl.load_workbook(xlsx,read_only=True,data_only=True),data)
    correlation(z,x,y)


if __name__=='__main__':run(*sys.argv[1:])
