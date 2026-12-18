"""Direct expression check in a study containing the MN1 culture."""
from pathlib import Path
import numpy as np,pandas as pd
import sys,hashlib,csv
from urllib.request import urlopen
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root.parent/'comparator'))
from cells import rank_data,sets
from reference import fetch,make_map,core,extra
from reference import books

def add(v,data,meta,ann):
    for name,z in pd.read_csv(root/'results'/'mnsources.tsv',sep='\t').groupby('label'):
        ss=[]
        for r in z.itertuples():
            x=pd.read_csv(v/r.file,sep='\t',index_col=0,comment='#')
            assert x.index.is_unique and x.shape[1]==6
            x=x.iloc[:,-1].rename(r.gsm)
            ss.append(x.loc[x.index.isin(ann.index)])
        t=pd.concat(ss,axis=1,join='inner')
        assert (t>=0).all().all()
        data[name]=t
        meta.loc[name]=[111775,'neural','counts',t.shape[1],t.shape[0]]

def test(v,x,out,data,meta,ann):
    add(v,data,meta,ann)
    claims=books(x)
    rows=[];lp=[]
    for length in [False,True]:
        for mask in ['masked','no674','none']:
            q,each=rank_data(data,meta,ann,claims.index,mask,length)
            rho=q.corr()
            ref=[i for i in q if i not in ('W','T','D','MN1_secondary')]
            base=dict(units='length' if length else 'counts',mask=mask,genes=len(q))
            for name in ['W','T','D']:
                rr=rho[name].loc[ref].sort_values(ascending=False)
                for i,(k,r) in enumerate(rr.items()):
                    rows.append(dict(**base,query=name,reference=k,r=r,rank=i+1))
                for k in ['MN1','MN1_secondary','NSC34','N2a_vehicle','B6_neurons']:
                    for j,s in enumerate(each[name].columns):
                        for m,t in enumerate(each[k].columns):
                            lp.append(dict(**base,query=name,library=j+1,reference=k,reference_library=m+1,
                                        r=each[name][s].corr(each[k][t])))
            print(length,mask,len(q),rho['W'].loc[ref].sort_values(ascending=False).iloc[:7].round(4).to_dict(),
                  'primary neurons',rho.W['B6_neurons'].round(4),'other conditions',rho.W['MN1_secondary'].round(4))
    z=pd.DataFrame(rows)
    w=pd.DataFrame(lp)
    z.to_csv(out/'mn_expression.csv',index=False,float_format='%.9g')
    w.to_csv(out/'mn_individual.csv',index=False,float_format='%.9g')
    print(w[(w.units=='counts')&(w['mask']=='masked')&(w['query']=='W')].groupby('reference').r.agg(['min','max','mean']))

def run(v,x,out):
    for d in [v,x,out]:d.mkdir(exist_ok=True,parents=True)
    assert root!=out and root not in out.parents
    for row in csv.DictReader((root/'results'/'mnsources.tsv').open(),delimiter='\t'):
        fname=v/row['file']
        if not fname.exists():
            with urlopen(row['url'],timeout=120) as response:
                data=response.read()
            assert hashlib.sha256(data).hexdigest()==row['sha256']
            fname.write_bytes(data)
        assert hashlib.sha256(fname.read_bytes()).hexdigest()==row['sha256']
    fetch(x)
    fetch(x,'cell_inputs.csv')
    mp,ann=make_map(x)
    a,_=core(x,mp)
    test(v,x,out,*sets(x,a,extra(x),ann))
    for n in ['mn_expression.csv','mn_individual.csv']:
        pd.testing.assert_frame_equal(pd.read_csv(out/n),pd.read_csv(root/'results'/n),rtol=1e-7,atol=1e-9)
        print('matched',n)
if __name__=='__main__':
    run(*(Path(p).resolve() for p in sys.argv[1:]))
