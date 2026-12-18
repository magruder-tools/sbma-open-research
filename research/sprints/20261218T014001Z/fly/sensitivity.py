"""H09. Check every deletion and the relative contribution of the unusual library."""
from geometry import *

def run(root,out):
    rows=[]
    for t,raw in read(root).items():
        y,_=transform(raw)
        k=kernel(y)
        for g,others in [(D,'Q112'),(S,'SUMO'),(Q,'Q20')]:
            d=y[:,g]
            radial=((d-d.mean(1,keepdims=True))**2).sum(axis=0)
            for j in g:
                arms=[[i for i in arm if i!=j]for arm in (Q,D,S)]
                delta=y[:,j]-np.median(y[:,[i for i in g if i!=j]],axis=1)
                r=measure(k,*arms)
                r.update(tissue=t,excluded=others,rep=g.index(j)+1,radial=radial[g.index(j)],groupSS=radial.sum(),
                    radial_fraction=radial[g.index(j)]/radial.sum(),median_abs_difference=np.median(abs(delta)))
                rows.append(r)
        # Keep Q112 training and validation sizes fixed at two each after dropping one Q112.
        # The comparison uses all three-of-five choices in Q20 and all 2+2 choices in Q112.
        for j in D:
            use=[i for i in D if i!=j]
            keys=[]
            for q in combinations(Q,3):
                for train in combinations(use,2):
                    a=y[:,train].mean(1)-y[:,q].mean(1)
                    b=y[:,[i for i in use if i not in train]].mean(1)-y[:,S].mean(1)
                    ix=np.argpartition(-abs(a),199)[:200]
                    keys.append((np.mean((a[ix]*b[ix])>0),a[ix]@b[ix]))
            item,=[r for r in rows if r['tissue']==t and r['excluded']=='Q112' and r['rep']==D.index(j)+1]
            item['heldout_reverse'],item['heldout_dot']=np.mean(keys,axis=0)
    df=pd.DataFrame(rows)
    df.to_csv(out/'sensitivity.csv',index=False)
    print(df.loc[df.excluded=='Q112',['tissue','rep','radial','groupSS','fraction','heldout_reverse','heldout_dot']].round(3).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
