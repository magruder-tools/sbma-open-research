"""P61j. Exhibit small changes that can reconcile moments with grouped probabilities.
A feasibility witness for continuous mixtures. No reconstructed observations.
"""
from gaps import *


def reconcile(dims,row,z,adj):
    values,p=dims
    n=len(p)
    radius=(values[1]-values[0])/2
    mean=float(row['mean'+str(z)])
    sd=float(row['sd'+str(z)])*adj
    # Allow mass at nine positions within each closed bin.
    pts=((values[:,None]+radius*np.linspace(-1,1,9)-mean)/sd).ravel()
    w=np.repeat(np.eye(n),9,axis=1)
    # Variables are masses over possible values and auxiliary absolute errors by bin.
    a=np.block([[w,-np.eye(n)],[-w,-np.eye(n)]])
    b=np.r_[p,-p]
    eq=np.c_[np.array([pts**0,pts,pts**2]),np.zeros((3,n))]
    fit=linprog(np.r_[np.zeros(len(pts)),.5*np.ones(n)],A_ub=a,b_ub=b,A_eq=eq,
                b_eq=[1,0,1],method='highs',options={'primal_feasibility_tolerance':1e-9})
    assert fit.success
    assert np.max(abs(eq @ fit.x-[1,0,1]))<1e-7
    assert abs(np.sum(abs(w @ fit.x[:len(pts)]-p))/2-fit.fun)<1e-7
    return fit.fun


def test(folder,output):
    files(folder)
    im=original(folder)
    t=tables(folder)
    rows=[]
    for j,(n,a)in enumerate(PAIR):
        labels=[MUSCLES[j//2],MODELS[j%2],n+a]
        b=t[(t.muscle==labels[0])&(t.model==labels[1])&(t.table==2)]
        assert list(b.measure)==['NADH','CSA']
        for th,h in SENS:
            for z in range(2):
                for i,s in enumerate([n,a]):
                    d=proportions(im,s,z,th,h)
                    row=b.iloc[i]
                    vals=[reconcile(d,row,z,w)for w in [1,np.sqrt(573/574)]]
                    rows.append([s,z,th,h,*vals])
    r=pd.DataFrame(rows,columns='panel arm threshold edge tv_population tv_574'.split())
    output.mkdir(parents=True,exist_ok=True)
    r.to_csv(output/'witness.csv',index=False,float_format='%.10g')
    print(r[(r.threshold==25)&(r.edge==0)&(r.tv_population>1e-7)].to_string(index=False))
    print('All arms and settings, max',r.iloc[:,4:].max())


if __name__=='__main__':test(*map(Path,sys.argv[1:3]))
