"""P61e,f. What can still be learned without the underlying paired fibers?"""
from plotcheck import *

PAIR=[('B','D'),('C','E'),('G','I'),('H','J'),('L','N'),('M','O')]
SENS=[(25,0)]+[v for v in product([15,25,40],[-1,0,1]) if v!=(25,0)]


def proportions(im,letter,arm,c,h):
    y,p=estimate(im,letter,arm,c,h)
    assert 88<=sum(p)<=112
    a,b,n=GRID[letter][5:]
    levels=a+b*np.arange(n)
    return levels,p/sum(p)


def order(control,case):
    # Numerator: chance an independent draw from the model has higher values.
    lower=case @ (np.cumsum(control)-control)
    same=case @ control
    q=np.cumsum(control)-np.cumsum(case)
    assert np.allclose(lower,np.triu(np.outer(control,case),k=1).sum())
    return lower,lower+.5*same,lower+same,q.min(),q.max()


def joint(p,q):
    # P(small AND high) given margins p=small and q=high.
    return np.maximum(p+q-1,0.),np.minimum(p,q)


def delta(x,y,eta=0.):
    # With additional uncertainty of eta in each marginal probability.
    # For a lower bound, lower both model margins and raise both control margins.
    lower=joint(np.maximum(0,x[1]-eta),np.maximum(0,y[1]-eta))[0]
    upper=joint(np.minimum(1,x[0]+eta),np.minimum(1,y[0]+eta))[1]
    high=joint(np.minimum(1,x[1]+eta),np.minimum(1,y[1]+eta))[1]
    low=joint(np.maximum(0,x[0]-eta),np.maximum(0,y[0]-eta))[0]
    return lower-upper,high-low


def audit_margins(folder,output):
    files(folder)
    im=original(folder)
    rows=[];co=[];envelopes=[]
    for j,(n,a) in enumerate(PAIR):
        labels=[MUSCLES[j//2],MODELS[j%2]]
        for th,edge in SENS:
            prob=[]
            for panel in (n,a):
                levels,ctrl=proportions(im,panel,0,th,edge)
                _,case=proportions(im,panel,1,th,edge)
                rows.append([*labels,panel,th,edge,*order(ctrl,case)])
                prob.append((levels,np.array([ctrl,case])))
            (nl,pr),(al,pa)=prob
            # Never count a printed center as an exact individual intensity or area.
            # These are ordinal bin cuts. Restrict grids to non-endpoint splits.
            hi=np.flip(np.flip(pr,axis=1).cumsum(axis=1),axis=1)[:,1:]
            sm=pa.cumsum(axis=1)[:,:-1]
            iv=np.argmin(abs(nl[1:]-.012))
            ia=int(np.flatnonzero(al[1:]>=1600)[0])
            assert np.isclose(nl[1+iv],.012) and al[ia]<1600<=al[ia+1]
            lo,up=delta(sm[:,ia],hi[:,iv])
            co.append([*labels,n+a,th,edge,*sm[:,ia],*hi[:,iv],lo,up])
            if (th,edge)==SENS[0]:all_min=[]
            lower,upper=delta(sm[:,:,None],hi[:,None,:])
            all_min.append(lower)
        d=np.stack(all_min).min(axis=0)
        # Explore all cut pairs for the strongest positive lower bound over settings.
        i,k=np.unravel_index(d.argmax(),d.shape)
        for eta in [0,.01,.02,.03,.05]:
            primary=[];best=[]
            for th,edge in SENS:
                for h,g,container in [(iv,ia,primary),(k,i,best)]:
                    q=np.array([proportions(im,n,z,th,edge)[1][h+1:].sum()for z in range(2)])
                    p=np.array([proportions(im,a,z,th,edge)[1][:g+1].sum()for z in range(2)])
                    container.append(delta(p,q,eta)[0])
            if eta==0:assert np.isclose(min(best),d[i,k])
            envelopes.append([*labels,n+a,eta,min(primary),min(best),al[i+1],nl[k+1],d.size,(d>0).sum()])
    output.mkdir(parents=True,exist_ok=True)
    for name,items,cols in [
        ('order',rows,'muscle model panel threshold edge lower midpoint upper cdf_min cdf_max'),
        ('joint',co,'muscle model panels threshold edge small_ctrl small_model high_ctrl high_model lower upper'),
        ('stress',envelopes,'muscle model panels added_error lower best_at_fixed_cut below_area at_least_intensity tests positive')]:
        y=pd.DataFrame(items,columns=cols.split())
        y.to_csv(output/(name+'.csv'),index=False,float_format='%.9g')
        if name=='order':print(y.groupby('panel').agg({'lower':'min','midpoint':'mean','upper':'max','cdf_min':'max','cdf_max':'min'}).round(3))
        if name=='joint':print(y[(y.threshold==25)&(y.edge==0)].round(3).to_string(index=False))
        if name=='stress':print(y[y.added_error.isin([0,.03])].round(4).to_string(index=False))


if __name__=='__main__':audit_margins(*map(Path,sys.argv[1:3]))
