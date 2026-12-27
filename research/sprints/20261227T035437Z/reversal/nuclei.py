"""Within-mouse diagnostic in GSE305396. Reuse the earlier verified GEO reader.
Usage: python nuclei.py input_folder [output_folder] [path to earlier uchl1 code]
No treatment arm. No cell-by-cell files saved."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from functools import lru_cache

path=Path(__file__).resolve()
old=Path(sys.argv[3]) if len(sys.argv)>3 else path.parents[2]/'20261218T014001Z'/'aldehyde'/'uchl1'
sys.path.insert(0,str(old.resolve()))
from sn_input import matrices, qc

BASE='Ttn Neb Dmd Ryr1 Obscn Myom1'.split()
MYH='Myh4 Myh1 Myh2 Myh7'.split()
MARK='Chrng Eda2r Myog Runx1 Scn5a Ankrd1 Atp2a1 Atp2a2 Uchl1 Col22a1 Chrne Gapdh Acta1'.split()
TARGET='Sln'


@lru_cache(maxsize=8192)
def pmf(n,u,v):
    return hypergeom.pmf(np.arange(min(u,v)+1),n,u,v) if u*v>0 else np.ones(1)


def test(z,marker,adjust):
    a=z[TARGET].to_numpy()
    b=z[marker].to_numpy()
    # Positive detection, not number of molecules.
    q=(a>0).astype(int)
    r=(b>0).astype(int)
    h=z.umi.to_numpy()-a-b
    g=z.genes.to_numpy()-q-r
    levels=[np.zeros(len(h),int)]
    if adjust!='none':
        levels+=[np.floor(2*np.log2(h)).astype(int)]
    if adjust in ('myosin','fine'):
        levels+=[z.subtype.to_numpy()]
    if adjust=='fine':
        levels+=[np.floor(2*np.log2(g)).astype(int),
                 np.digitize(z.mito.to_numpy()/h,[.01,.03])]
    _,codes=np.unique(np.column_stack(levels),axis=0,return_inverse=True)
    n=np.bincount(codes)
    u,v=[np.bincount(codes,w).astype(int) for w in (q,r)]
    null=np.ones(1)
    for i,j,k in zip(n,u,v):
        if j*k: null=np.convolve(null,pmf(int(i),int(j),int(k)))
    mu=(u*v/n).sum()
    obs=q @ r
    assert np.isclose(null.sum(),1) and np.isclose(null @ np.arange(len(null)),mu)
    return dict(measure=marker,scheme=adjust,n=len(h),sln_detect=q.sum(),partner_detect=r.sum(),
                overlap=obs,sln_in_partner=int(a[r>0].sum()),sln_total=int(a.sum()),
                expected=mu,excess=obs-mu,ratio=obs/mu if mu else np.nan,
                p_upper=null[obs:].sum(),p_lower=null[:obs+1].sum())


def samples(folder):
    for i,genotype,x,ann in matrices(folder):
        y,genes,meta=qc(x,ann)
        code=genotype+str(i%3+1)
        index=pd.Series(np.arange(len(genes)),index=genes)
        labels=BASE+MYH+MARK+[TARGET]
        assert len(set(labels))==len(labels)
        counts={}
        for k in labels:
            assert (genes==k).sum()<=1
            counts[k]=y[index[k]].toarray().ravel() if k in index else np.zeros(len(meta))
        z=meta.join(pd.DataFrame(counts))
        passed=z.genes.between(300,4000)&(10*z.mito<=z.umi)
        struct=(z[BASE].gt(0).sum(axis=1)>=3)&(z[BASE].sum(axis=1)>=10)
        m=z[MYH].to_numpy()
        win=(m==m.max(axis=1)[:,None]).sum(axis=1)==1
        z['subtype']=np.where(win,m.argmax(axis=1),4)
        z['injury']=z[['Myog','Runx1','Scn5a']].sum(axis=1)
        yield code,z,passed,struct


def main(folder,out):
    tests,records=[],[]
    for code,z,passed,struct in samples(folder):
        for label,gate in [('retained',passed),('structural',passed&struct),
                           ('no_junction',passed&struct&z.Col22a1.eq(0)&z.Chrne.eq(0)),
                           ('all_structural',struct)]:
            subset=z.loc[gate]
            for k in [-1,0,1,2,3,4]:
                if k>=0 and label!='structural':continue
                q=subset if k<0 else subset[subset.subtype==k]
                if q.empty:continue
                records.append(dict(mouse=code,gate=label,fiber='all' if k<0 else (MYH+['ties_or_none'])[k],
                                    n=len(q),umi=int(q.umi.sum()),
                                    **{m:int(q[m].sum()) for m in [TARGET]+MARK}))
            for gene in (MARK+['injury'] if label=='structural' else ['Chrng']):
                for kind in ['none','depth','myosin','fine']:
                    tests.append(dict(mouse=code,gate=label,**test(subset,gene,kind)))
    out.mkdir(exist_ok=True,parents=True)
    a=pd.DataFrame(records)
    b=pd.DataFrame(tests)
    c=a.query("gate=='structural' and fiber=='all'").copy()
    assert a.query("gate=='retained'").n.sum()==26786
    wt=c[c.mouse.str.startswith('WT')]
    assert wt.Sln.sum()==259 and wt.Chrng.sum()==186
    for frame,name in [(a,'nuclear_sums'),(b,'nuclear_pairs')]:
        frame.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
    print(c[['mouse','n','Sln','Chrng','Atp2a1','Atp2a2']].to_string(index=False))
    print(b.query("scheme=='myosin' and measure=='Chrng' and gate=='structural'")[
        ['mouse','sln_detect','partner_detect','overlap','expected','ratio','p_upper']].round(4).to_string(index=False))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else path.with_name('results'))
