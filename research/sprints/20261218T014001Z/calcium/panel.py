"""P61r. Contrast with other marker pairs, vary reference and assumed order."""
from ordering import *


def all_pairs(folder,out):
    inputs(folder)
    markers={m:(x,y) for m,x,y,*_ in workbook(folder)}
    plots={m:(x,y) for m,x,y,_ in graphical(folder)}
    cols='source first second overlap shared_ctrl shared_case multiplicative additive'
    rows=[]
    for method,values in [('workbook',markers),('figure',plots)]:
        for u,v in combinations(TESTS,2):
            a=values[u];b=values[v]
            # Maximum overlap. Also allow a union of up to 7 controls and 6 cases.
            for total in [None,(7,6)]:
                n,m=([min(len(c),len(d))for c,d in zip(a,b)] if total is None else
                     [len(c)+len(d)-t for c,d,t in zip(a,b,total)])
                if min(n,m)<=0:continue
                y=[method,u,v,'maximum' if total is None else 'pool_7_6',n,m]
                for how in ['log','linear']:
                    if how=='log' and (u=='casq' or v=='casq'):
                        y.append(np.nan)
                        continue
                    e,f=[cost(p,n,m,mode=how)for p in [a,b]]
                    best=np.maximum(e,f).min()
                    y.append(np.exp(best) if how=='log' else best)
                rows.append(y)
    x=pd.DataFrame(rows,columns=cols.split())
    out.mkdir(parents=True,exist_ok=True)
    x.to_csv(out/'panel.csv',index=False,float_format='%.10g')
    print(x[(x.overlap=='maximum')|((x['first']=='serca1')&(x['second']=='sln'))].round(4).to_string(index=False))
    # Allow monotonicity in opposite directions without assigning samples.
    s,a=analytes(folder)
    r=[]
    for n,m in [(1,3),(1,4),(3,3),(4,4)]:
        f=cost(s,n,m);v=cost(a,n,m)
        rev=cost([1/z for z in a],n,m)
        r.append([n,m,np.exp(np.maximum(f,v).min()),np.exp(np.maximum(f,rev).min())])
    v=pd.DataFrame(r,columns=['ctrl','case','same','opposite'])
    print(v.round(4))
    v.to_csv(out/'opposite.csv',index=False,float_format='%.10g')


if __name__=='__main__':all_pairs(*map(Path,sys.argv[1:3]))
