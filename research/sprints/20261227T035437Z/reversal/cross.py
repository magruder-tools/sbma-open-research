"""Compare relative changes within mouse muscle studies reusing the earlier matched reader.
python cross.py INPUT [OUTPUT] [EARLIER_MUSCLE_PATH]. Keep assertions enabled.
"""
from pathlib import Path
import sys
import hashlib
import numpy as np
import pandas as pd

path=Path(__file__).resolve()
sys.path.insert(0,str((Path(sys.argv[3]) if len(sys.argv)>3 else path.parents[2]/'20261218T014001Z'/'muscle').resolve()))
from state_inputs import all_cohorts
from state_axis import pairs
from acquire import manifest, get

INPUTS='''dn annot mddn ar26 ar5 ar52 GSE305395 dn21 GSE217928 sev136627 sev136627md GSE136627
GSE313229 sev313229 bac GSE296707 polyq GSE329198 gc GSE202787 GSE127929 sev127929 sev127929md
GSE272083 sev272083 GSE166655 ar45 GSE185977 bmp GSE221480 salmon vm25'''.split()
TARGETS=['Sln','Atp2a1','Atp2a2','Chrng','Chrne','Actn3','Myog','Eda2r']


def check(d):
    found=set()
    for r in manifest():
        key=r['key']
        if key in INPUTS:
            p=get(key,d)
            assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'],key
            found.add(key)
    assert found==set(INPUTS)


def scales(frame):
    yield 'CPM',frame
    a=frame.to_numpy()
    b=a[(a>0).all(axis=1)]
    assert len(b)>1000
    sf=np.median(b/np.exp(np.log(b).mean(axis=1,keepdims=True)),axis=0)
    yield 'MR',frame/sf


def quotient(x,y):
    # Four means all positive. Use no pseudocount, retain smaller means for the audit.
    if min(x[0],x[1],y[0],y[1])<=0:return np.nan
    return (x[0]*y[1])/(x[1]*y[0])


def group_means(a):
    return (a.sum(axis=1,keepdims=True)-a)/(a.shape[1]-1)


def run(folder,out):
    check(folder)
    rows=[]
    qc=[]
    for st in all_cohorts(folder,include_fpkm=False):
        missing=set(TARGETS)-set(st.x.index)
        if missing:print(st.key,'lacks',sorted(missing))
        names=pairs(st)
        if st.key=='ar52':names=names+[('ASO','WT')]
        if st.key in ('bmp','ar45'):names=names+[('treated','WT')]
        for scale,z in scales(st.x):
            frame=z.reindex(TARGETS)
            for label,g in frame.T.groupby(st.group):
                for gene in TARGETS:
                    v=g[gene].to_numpy()
                    qc.append(dict(cohort=st.key,study=st.study,scale=scale,condition=label,gene=gene,
                                   n=len(g),positive=int((v>0).sum()),mean=v.mean(),median=np.median(v)))
            for pos,neg in names:
                a=frame.loc[:,st.group==pos]
                b=frame.loc[:,st.group==neg]
                assert min(a.shape[1],b.shape[1])>=2
                for name in TARGETS[1:]:
                    if name in missing or 'Sln' in missing:continue
                    x,y=[v.loc[['Sln',name]].to_numpy(dtype=float) for v in (a,b)]
                    aa,bb=x.mean(axis=1),y.mean(axis=1)
                    val=quotient(aa,bb)
                    # Match opposite limbs with known suffixes, otherwise check all one-per-arm omissions.
                    paired=st.key in ('injury_ad','injury_if') or st.key.startswith('day')
                    X,Y=group_means(x).T,group_means(y).T
                    if paired:
                        if st.key.startswith('day'):
                            assert [i.split('-')[-1] for i in a.columns]==[i.split('-')[-1] for i in b.columns]
                        else:
                            assert [str(i)[7:] for i in a.columns]==[str(i)[6:] for i in b.columns]
                        omit=[quotient(i,j) for i,j in zip(X,Y)]
                    else:
                        omit=[quotient(i,j) for i in X for j in Y]
                    valid=[v for v in omit if np.isfinite(v)]
                    rows.append(dict(cohort=st.key,study=st.study,condition=pos,control=neg,n=x.shape[1],
                                     n_control=y.shape[1],scale=scale,divisor=name,fold=val,
                                     low=min(valid) if valid else np.nan,high=max(valid) if valid else np.nan,
                                     offset01=quotient(aa+.01,bb+.01) if scale=='CPM' else np.nan,
                                     offset10=quotient(aa+.10,bb+.10) if scale=='CPM' else np.nan,
                                     finite=len(valid),trials=len(omit),min_detect=min(np.mean(x>0,axis=1).min(),
                                                                                      np.mean(y>0,axis=1).min())))
        if st.key=='bmp':break # excludes the next study with unresolved library identities
    out.mkdir(exist_ok=True,parents=True)
    data=pd.DataFrame(rows)
    data.to_csv(out/'external.csv',index=False,float_format='%.9g')
    pd.DataFrame(qc).to_csv(out/'external_means.csv',index=False,float_format='%.9g')
    print(data.query("scale=='CPM' and divisor in ['Atp2a1','Atp2a2','Chrng']").pivot(
        index=['cohort','condition','control'],columns='divisor',values='fold').round(2).to_string())


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else path.with_name('results'))
