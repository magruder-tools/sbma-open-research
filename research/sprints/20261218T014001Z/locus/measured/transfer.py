"""L11c + follow-ups. Cross-protein ranking in published aggregate comparisons."""
from pathlib import Path
import sys,hashlib
import numpy as np,pandas as pd
from scipy import stats
from openpyxl import load_workbook
from denominators import load,LABELS
from same import effects
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'profiles'))
from compare import setup


def form(path):
    p=Path(path)
    d=load(p/'jci-135-190850-s238.xlsx')
    t=d['mGFR'][['AptName','EntrezGeneSymbol','UniProt','Target','TargetFullName']].set_index('AptName')
    for key,f in list(d.items())+[('clamp',pd.read_excel(p/'insulin6.xlsx'))]:
        f=f.set_index('AptName')
        assert set(t.index)==set(f.index)
        t[key]=f.iloc[:,0].astype(float)
        t[key+'p']=f.iloc[:,1].astype(float)
    for tag,key in [(1,'fem'),(2,'masc')]:
        vals=effects(p,tag)
        assert set(t.index)==set(vals.index)
        t[key]=vals.logFC.astype(float)
        t[key+'q']=vals['adj.P.Val'].astype(float)
    t['DQ']=(t.femq<.05)|(t.mascq<.05)
    for a in ['mGFR','ERPF']:
        matched=t[t.DQ&(t[a+'p']<.05)]
        print(a,'union',len(matched),'fem',sum(matched.femq<.05),'masc',sum(matched.mascq<.05))
        print(matched[['EntrezGeneSymbol','UniProt','Target','TargetFullName']].nunique().to_dict())
        print('names',','.join(sorted(matched.Target)))
    return t


def join(t,sbma,sun,mesa):
    d=setup(sbma,sun)
    d=d[d.ncr.notna()].copy()
    d.index=d.name
    assert len(d)==40
    ref=t[t.EntrezGeneSymbol.isin(d.name)].copy()
    assert hashlib.sha256(Path(mesa).read_bytes()).hexdigest()=='78d7d2b2cc6e722b2a62d1af1bcd61e21ac68d13a30147067144dac514a4ba92'
    rows=load_workbook(mesa,read_only=True,data_only=True).worksheets[2]
    pair={(r[3],r[4]):(r[0],r[6],i) for i,r in enumerate(rows.values,1) if i>3}
    ref['oid']=ref.EntrezGeneSymbol.map(d.oid)
    cols=[]
    for apt,r in ref.iterrows():
        if (apt,r.oid)in pair:
            uni,val,i=pair[apt,r.oid]
            assert uni==r.UniProt
            cols.append((i,val))
        else:cols.append((None,None))
    ref['ST2'],ref['agreement']=zip(*cols)
    print('n exact',len(ref),ref.EntrezGeneSymbol.nunique(),'MESA pairs',ref.agreement.count())
    print('paired r median',ref.agreement.median())
    return ref,d


def analyze(ref,d,out):
    cv=pd.read_csv(HERE.parent/'renal'/'loci.csv').pivot(index='target',columns='group',values='estimate')
    cv.index=cv.index.str.upper()
    val=['mGFR','ERPF','estradiol','testosterone','fem','masc','clamp']
    def summarize(q):return q.groupby('EntrezGeneSymbol')[val].median()
    uid=ref.EntrezGeneSymbol
    p=ref[ref.agreement.notna()].sort_values('agreement',ascending=False)
    lead=p.drop_duplicates('EntrezGeneSymbol')
    focus=['EDA2R','ART3','RGMA']
    variants={'all':ref,'unique':ref[~uid.duplicated(False)],'paired':p,
        'largest_r':lead,'agreement_ge_50':p[p.agreement>=.5],
        'agreement_ge_70':p[p.agreement>=.7],'withoutThree':ref[~uid.isin(focus)]}
    profile=cv.loc[d.index].join(d[['ncr','ucr','ucp','nt','ut']])
    result=[]
    for label,q in variants.items():
        y=summarize(q)
        print('profile',label,len(q),len(y))
        if len(y)<5:continue
        scores=profile.loc[y.index]
        for col in scores:
            z=scores[col]
            a=z.rank().corr(y.mGFR.rank())
            skip=[z.drop(i).rank().corr(y.mGFR.drop(i).rank())for i in y.index]
            result.append(dict(subset=label,n=len(y),probes=len(q),predictor=col,
                 omit_min=min(skip),omit_max=max(skip),**{k:z.rank().corr(y[k].rank())for k in val}))
    sel=ref[uid.isin(focus+['FABP3','MSTN','TTN','CA3'])]
    print(sel[['EntrezGeneSymbol','ST2','agreement','mGFR','mGFRp','ERPF','testosterone','estradiol','clamp','fem','masc']].round(4).to_string())
    r=pd.DataFrame(result)
    print(r[(r.predictor=='dual')|(r.subset=='all')].round(3).to_string(index=False))
    r.to_csv(Path(out)/'transfer.csv',index=False,float_format='%.8g')


if __name__=='__main__':
    path,sbma,sun,mesa,out=sys.argv[1:]
    t=form(path)
    ref,d=join(t,sbma,sun,mesa)
    analyze(ref,d,out)
