"""Magnitude questions for the two published 52-week contrasts. Input is
jci.insight.203215.sdt4.xlsx. Python 3.12 with numpy, scipy, pandas and openpyxl.
No new inference about functional rescue or human treatment effects."""
from pathlib import Path
import sys
import hashlib
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import norm

HASH='7d793a60bae37003b845b197c8b1d0c4135cef53e298c888a86fccc99bd2224e'
PANEL=['Eda2r','Ar','Eda','Nfkb2','Relb','Trim63','Fbxo32']


def table(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==HASH
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    assert w.sheetnames==['AR113Q vs. WT','ASO vs. vehicle']
    def one(sheet,tag):
        v=iter(sheet.values)
        header=next(v)
        assert header[1:9]==('gene','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj','diffexpressed')
        frame=pd.DataFrame([a[1:10] for a in v],columns=header[1:10]).set_index('gene')
        assert frame.index.is_unique and frame.shape[0]==15589
        z=frame.log2FoldChange/frame.lfcSE
        assert np.max(abs(z-frame.stat))<1e-5 and np.min(frame.lfcSE)>0
        frame['source_row']=np.arange(len(frame))+2
        return frame.rename(columns={'log2FoldChange':tag,'lfcSE':'se'+tag}).rename(
            columns=lambda x:x if x in (tag,'se'+tag) else x+'_'+tag)
    a=one(w.worksheets[0],'D').join(one(w.worksheets[1],'T'),how='inner')
    w.close()
    assert len(a)==15589 and (a.baseMean_D==a.baseMean_T).all()
    return a


def test(a,q,gap=0.):
    """Three claims about distance to WT. Bonferroni across two possible signs,
    three claims per gene, all genes and three q choices and two gap choices.
    Use largest possible SE. For negative estimates truncate one-sided P at
    a conservative 1, since a smaller SE can increase the upper-tail P."""
    d,t=a.D,a['T']
    def upper(beta,se):
        return np.where(beta>0,norm.sf(beta/se),1.)
    def side(s):
        dpos=upper(s*d-gap,a.seD)
        def bound(weight,sign):
            return upper(s*sign*(t+weight*d),a.seT+weight*a.seD)
        # Oriented residual R=s*(T+D), baseline B=s*D.
        # short: R>(1-q)B. near: -(1-q)B<R<(1-q)B. beyond: R<-(1-q)B.
        insufficient=np.maximum(dpos,bound(q,1))
        near=np.maximum.reduce([dpos,bound(q,-1),bound(2-q,1)]) if q<1 else np.ones(len(a))
        beyond=np.maximum(dpos,bound(2-q,-1))
        return np.array([insufficient,near,beyond])
    both=np.minimum(side(1),side(-1))
    return np.clip(2*both,0,1)


def main(p,out):
    a=table(p)
    out.mkdir(exist_ok=True,parents=True)
    def save(x,k):
        x.to_csv(out/(k+'.csv'),index=False,float_format='%.10g')
    totals=[]
    panel=[]
    for q in (.25,.5,1.):
        for gap in (0.,np.log2(1.5)):
            pval=test(a,q,gap)
            family=np.minimum(1.,pval*len(a)*3*3*2)
            assert ((family<.05).sum(axis=0)<=1).all()
            for label,values in zip(['short','near','beyond'],family):
                selected=a.loc[values<.05]
                totals.append(dict(q=q,min_log2_gap=gap,category=label,n=len(selected),
                                up=(selected.D>0).sum(),down=(selected.D<0).sum(),
                                rated_D=len(selected.query("diffexpressed_D!='not significant'")),
                                rated_T=len(selected.query("diffexpressed_T!='not significant'"))))
            if q in [.25,.5] and gap==0:
                winners=a.loc[np.any(family<.05,axis=0),['D','seD','T','seT','source_row_D','source_row_T']].copy()
                winners['category']=np.array(['short','near','beyond'])[family.argmin(axis=0)[np.any(family<.05,axis=0)]]
                winners['upper_adjusted_P']=family.min(axis=0)[np.any(family<.05,axis=0)]
                save(winners.reset_index(),'half' if q==.5 else 'quarter')
            if gap==0:
                for g in PANEL:
                    j=a.index.get_loc(g)
                    c=a.loc[g]
                    estimate=c.D*q+c['T']
                    worst=c.seT+q*c.seD
                    panel.append(dict(gene=g,q=q,D=c.D,seD=c.seD,T=c['T'],seT=c.seT,
                                      T_qD=estimate,se_max=worst,lower_pointwise=estimate-norm.ppf(.95)*worst,
                                      upper_pointwise=estimate+norm.ppf(.95)*worst,
                                      p_short_2sign=pval[0,j],FWER_short=family[0,j],FWER_near=family[1,j]))
    save(pd.DataFrame(totals),'summary')
    save(pd.DataFrame(panel),'panel')
    print(pd.DataFrame(totals).query('q==0.5').round(4).to_string(index=False))
    print(pd.DataFrame(panel).query('gene=="Eda2r"')[
          ['q','T_qD','se_max','lower_pointwise','p_short_2sign','FWER_short']].round(6).to_string(index=False))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    main(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
