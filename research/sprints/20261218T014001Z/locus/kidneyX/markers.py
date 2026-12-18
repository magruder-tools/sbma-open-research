"""L10. Marginal scale and signed LD for pre-existing public signals."""
import csv,sys,hashlib,gzip,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from paired import load,subset,IDS
from project import shifts
import phase

# GRCh37. Check the reference even for palindromic allele pairs.
MARKERS={1385699:(65824986,'C','T'),189618857:(66156010,'T','A'),
         6624254:(66278249,'A','G'),6625094:(66301811,'G','T'),6152:(66765627,'G','A')}


def renal(path):
    out=[]
    hashes={}
    for file in sorted(Path(path).glob('*.csv')):
        tag=file.stem
        digest,subset_hash=file.with_suffix('.sha').read_text().split()
        assert hashlib.sha256(file.read_bytes()).hexdigest()==subset_hash
        hashes[tag]=digest
        d=pd.read_csv(file)
        assert len(d)==4546 and d.phenotype.eq(tag).all()
        for rs,(pos,ref,ea) in MARKERS.items():
            row=d[(d.position==pos)&d.rsID.eq(f'rs{rs}:{pos}:{ref}:{ea}')]
            assert len(row)==1
            x=row.iloc[0]
            assert {x.effect_allele,x.other_allele}=={ref,ea}
            posdir=x.effect_allele==ea
            b=x.beta if posdir else -x.beta
            out.append(dict(series=tag,rs=rs,ea=ea,position=pos,local_row=int(x.name+2),
                beta=b,se=x.SE,p=x.P,af=x.EAF if posdir else 1-x.EAF,
                n=x.N,i2=x.I2,excluded=x.invalid_assoc,reason=x.reason_for_exclusion))
    assert len(hashes)==21
    f=HERE/'original.sha256'
    expected=''.join(h+'  CKDGen_ChrX_'+k+'.csv.gz\n' for k,h in sorted(hashes.items()))
    if f.exists():assert f.read_text()==expected
    d=pd.DataFrame(out)
    print('series coverage',d.groupby('series').excluded.sum().to_dict())
    return d


def protein(cache,chain):
    convert=shifts(chain)
    out=[]
    for id,platform in zip(IDS,['olink','soma']):
        rows=subset(load(cache,platform),id)
        sites={pos:rs for rs,(pos,ref,ea)in MARKERS.items()}
        for key,x in rows.items():
            if x['chrom']!='X':continue
            pos=convert(x['bp'])
            if pos not in sites:continue
            rs=sites[pos]
            assert (pos,x['b'],x['a'])==MARKERS[rs]
            out.append(dict(rs=rs,platform=platform,key=key,freq=x['f'],beta=x['beta'],se=x['se'],p=x['p']))
    d=pd.DataFrame(out)
    a=d[d.platform=='olink'].set_index('rs')
    b=d[d.platform=='soma'].set_index('rs')
    assert set(a.index)==set(b.index) and (a.freq==b.loc[a.index,'freq']).all()
    q=(a.beta-b.beta)/(a.se+b.se)
    print('minimum absolute platform difference z',q.abs().round(4).to_dict())
    return d


def bound(d):
    # Male coding 0 vs 2. Clinical SD is a scenario. An exponent maps a
    # purely creatinine-mediated fixed-age shift below or above the knot.
    sub=d[d.series=='eGFR_MALE']
    assert not sub.excluded.any()
    rows=[]
    for x in sub.itertuples():
        for rule,b in [('central',abs(x.beta)),('outer',abs(x.beta)+1.96*x.se)]:
            for exponent in [.411,1.209]:
                contrast=2*b/exponent
                for sd in [.02,.05,.10,.20,.30]:
                    highest=.5*contrast
                    rows.append(dict(rs=x.rs,rule=rule,exponent=exponent,sd_log_cr=sd,
                         male_d_log_cr=contrast,percent=100*np.expm1(contrast),r_max=min(1,highest/sd),
                         r_at_frequency=min(1,contrast*np.sqrt(x.af*(1-x.af))/sd),
                         sd_718=highest/.718,sd_55=highest/.55))
    return pd.DataFrame(rows)


def linkage():
    from wider import covered
    tags,g,panel,group,sex=covered({v:'X_'+str(v[0])+'_'+v[1]+'_'+v[2] for v in MARKERS.values()})
    assert len(tags)==5
    ids={v[0]:rs for rs,v in MARKERS.items()}
    lookup=[ids[int(x.split('_')[1])] for x in tags]
    ref=[(group[i],panel[i],sex[i],dict(zip(lookup,map(int,g[:,i])))) for i in range(g.shape[1])]
    keep=MARKERS
    rows=[]
    for left,right in itertools.combinations(keep,2):
        for name in phase.GROUPS:
            for mode in ['all','male']:
                z=[q for q in ref if (name=='ALL' or q[0]==name)and(mode=='all' or q[2]==mode)]
                r,r2,slope=phase.stats(z,left,right,'panel')
                rows.append(dict(left=left,right=right,group=name,mode=mode,copies=len(z),r=r,r2=r2,slope=slope))
    return pd.DataFrame(rows)


def run(path,cache,chain,output):
    d=renal(path)
    keys=['series','rs','af','beta','se','p','n','i2','excluded']
    print(d[d.series.isin(['eGFR_MALE','eGFR_FEMALE','UA_MALE','BUN_MALE'])][keys].to_string(index=False))
    m=protein(cache,chain)
    print(m.to_string(index=False))
    g=bound(d)
    print(g[(g.sd_log_cr==.1)&(g.exponent==.411)].round(6).to_string(index=False))
    t=linkage()
    print(t[t.group.isin(['EUR','ALL'])&(t['mode']=='all')].round(4).to_string(index=False))
    out=Path(output)
    out.mkdir(exist_ok=True)
    for name,data in [('magnitude',g),('linkage',t)]:
        data.to_csv(out/(name+'.csv'),index=False,float_format='%.8g')


if __name__=='__main__':run(*sys.argv[1:])
