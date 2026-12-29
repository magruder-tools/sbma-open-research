"""Within-platform contrasts only. Requires arrays.py, probes.py results."""
from shared import *
import sys
from itertools import product
MAIN=['Sln']+DEN+['Eda2r','Ar','Pla2g4b','Gask1b','Gask1b-as1','Uts2']
def mean(x):
    return float(np.mean(x)) if len(x) else np.nan

def drop(x):
    return (x.sum()-x)/(len(x)-1) if len(x)>1 else np.array([np.nan])

def scores(out):
    g=pd.read_csv(out/'array_values.csv')
    refs=pd.read_csv(out/'probe_check.csv').set_index('probe')
    assert refs.index.is_unique
    for series,t in g.groupby('series'):
        index=t[['sample','arm']].drop_duplicates().set_index('sample').arm
        m={p:sub.set_index('sample').loc[index.index] for p,sub in t.groupby('probe')}
        sln,=[p for p,k in m.items() if k.gene.iat[0]=='Sln']
        for p,z in m.items():
            for ratio in [False,True] if z.gene.iat[0] in DEN else [False]:
                k=z.gene.iat[0]
                ids=[sln,p] if ratio else [p]
                props=dict(series=series,probe=p,measure='Sln/'+k if ratio else k,
                           unique=bool(refs.loc[ids,'unique_intended'].all()))
                strong=np.logical_and.reduce([m[i].above for i in ids])
                clean=strong & np.logical_and.reduce([m[i].unsaturated for i in ids])
                for scale in ['matrix','raw_net','raw_offset','raw_offset5','foreground','processed']:
                    if scale not in ['matrix','raw_net'] and k not in MAIN:continue
                    if z[scale].isna().all() and scale=='processed':continue
                    x=m[sln][scale]-z[scale] if ratio else z[scale]
                    yield props|dict(scale=scale),index,x,strong,clean

def compare(out):
    rows=[];support=[];changes=[]
    for a,arm,x,strong,clean in scores(out):
        diet=a['series']=='GSE68441'
        pairs=[('KIN','WTN'),('KIH','WTH'),('KIH','KIN'),('WTH','WTN')] if diet else [
                  ('Tg3','WT3'),('Tg7','WT7'),('WT3','WT0'),('WT7','WT0'),('Tg7','Tg3'),('WT7','WT3')]
        primary=a['scale']=='matrix'
        core=a['measure'].split('/')[-1] in MAIN
        vals={k:x[arm==k].dropna().to_numpy() for k in arm.unique()}
        if primary:
            for k,y in vals.items():
                f=arm.eq(k).to_numpy()
                support.append(a|dict(arm=k,n=f.sum(),n_above=strong[f].sum(),n_clean=clean[f].sum(),
                             n_matrix=len(y),n_distinct=len(set(y)),n_above_matrix=(strong[f]&x[f].notna()).sum(),
                             matrix_avg=mean(y)))
        use=[]
        for i,(case,base) in enumerate(pairs):
            if i>=2 and not (primary or core):continue
            gap=vals[case];wt=vals[base]
            passing=[int((strong & x.notna() & (arm==k)).sum())*2>(arm==k).sum() for k in (case,base)]
            clean_ok=[int((clean & x.notna() & (arm==k)).sum())*2>(arm==k).sum() for k in (case,base)]
            n,t,tot=ordering(gap,wt)
            d=mean(gap)-mean(wt)
            rng=np.subtract.outer(drop(gap),drop(wt))
            keep=bool(all(passing));sat=bool(all(clean_ok))
            use.append((d,rng,keep,sat))
            rows.append(a|dict(case=case,base=base,case_n=len(gap),base_n=len(wt),
                         supported=keep,clean=sat,case_mean=mean(gap),base_mean=mean(wt),
                         log2=d,fold=2.**d,greater=n,tied=t,total=tot,
                         omit_min=np.min(rng),omit_max=np.max(rng)))
        d0,r0,k0,s0=use[0];d1,r1,k1,s1=use[1]
        changes.append(a|dict(supported=k0 and k1,clean=s0 and s1,early=d0,late=d1,
                         difference=d1-d0,fold_ratio=2.**(d1-d0),lo=r1.min()-r0.max(),hi=r1.max()-r0.min()))
    for key,d in [('support',support),('contrasts',rows),('changes',changes)]:
        write(out,'array_'+key,d)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    compare(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'results')
