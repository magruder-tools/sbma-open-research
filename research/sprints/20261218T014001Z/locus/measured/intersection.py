"""L11e/f, L12a. Audit units, labels, duplicates and thresholding."""
from pathlib import Path
import hashlib,sys
import numpy as np
import pandas as pd
from same import effects
from transfer import form


def check(path,out):
    p=Path(path)
    counts=[]
    for i in [1,2]:
        a=effects(p,i)
        b=pd.read_excel(p/('insulin'+str(i)+'.xlsx')).set_index('AptName').loc[a.index]
        for key in ['logFC','AveExpr','t','P.Value','adj.P.Val','B']:
            u,v=a[key].to_numpy(float),b[key].to_numpy(float)
            assert (u!=0).all() and (v!=0).all()
            ratio=v/u
            exp=np.rint(np.log10(abs(ratio))).astype(int)
            changed=abs(v-u)>1.e-12
            agrees=np.isclose(v/10.**exp,u,rtol=2e-12,atol=0)
            counts.append(dict(arm=i,column=key,differ=sum(changed),over1000=sum(abs(v)>1000),
                   same_sign=sum(ratio>0),power_matches=sum(agrees&changed),
                   unexpected=sum(~agrees&changed),
                   min_power=exp.min(),max_power=exp.max()))
            if key=='logFC' and any(changed):
                print('large differences',i,key,list(zip(np.flatnonzero(changed)[:5]+2,a.index[changed][:5],
                      u[changed][:5],v[changed][:5])))
    print(pd.DataFrame(counts).to_string(index=False),flush=True)
    pd.DataFrame(counts).to_csv(Path(out)/'decimals.csv',index=False)
    t=form(p)
    t['both']=(t.femq<.05)&(t.mascq<.05)
    rows=[]
    for tag in ['mGFR','ERPF']:
        for method in ['probe','UniProt','Target','TargetFullName','EntrezGeneSymbol']:
            ids=t.index.to_series() if method=='probe' else t[method]
            sets=[]
            for col in ['femq','mascq',tag+'p']:
                sets.append(set(ids[t[col]<.05].dropna()))
            a,b,c=sets
            rows.append(dict(endpoint=tag,identifier=method,fem=len(a),masc=len(b),joint=len(a&b),
                nominal=len(c),restricted=len((a|b)&c),all_three=len(a&b&c),fem_only_nominal=len((a-b)&c),
                masc_only_nominal=len((b-a)&c),nominal_only=len(c-(a|b))))
    print(pd.DataFrame(rows).to_string(index=False))
    pd.DataFrame(rows).to_csv(Path(out)/'intersections.csv',index=False)
    cols=['Target','EntrezGeneSymbol','mGFR','mGFRp','ERPF','ERPFp','femq','mascq']
    q=t[t.DQ&((t.mGFRp<.05)|(t.ERPFp<.05))].sort_values('Target')
    print(q[cols].round(4).to_string())
    keys=['ART3','MSTN','RGMA','EDA2R','PHOSPHO1','KLK3','SHBG','CST3']
    a=t[t.EntrezGeneSymbol.isin(keys)]
    print(a[['EntrezGeneSymbol','fem','femq','masc','mascq','testosterone','testosteronep']].round(6).to_string())
    return t


if __name__=='__main__':check(*sys.argv[1:])
