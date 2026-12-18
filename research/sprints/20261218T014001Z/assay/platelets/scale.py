"""R17f. A conditional magnitude benchmark under an explicit transfer model."""
from variants import *
from scipy.stats import nct
from scipy.optimize import brentq


def lo(t,alpha):
    # Solve the fixed-marker, one-sided noncentral t inversion; clip at zero.
    f=lambda d:nct.cdf(t,28,d/np.sqrt(2/15))-(1-alpha)
    return 0.0 if f(0)<=0 else brentq(f,0,20)


def stress(t,p):
    t['d']=t.nt*np.sqrt(2/15)
    t['op']=t.sig&t.opposite
    t['AZ']=t.oid.isin(p.loc[p.rs.isin([A,Z]),'oid'])
    t['A']=t.oid.isin(p.loc[p.rs==A,'oid'])
    t['Z']=t.oid.isin(p.loc[p.rs==Z,'oid'])
    # Read increments on a variance fraction scale. Restrict to positive entries.
    a=t[(t.cells>0)&(t.base+t.cells<1)].copy()
    a['max_raw']=np.sqrt(a.cells)
    a['max_resid']=np.sqrt(a.cells/(1-a.base))
    a['max_other']=np.sqrt(a.cells/(1-a.base-a.cells))
    a['distance']=abs(a.d)/a.max_raw
    a['distance_resid']=abs(a.d)/a.max_resid
    a['distance_other']=abs(a.d)/a.max_other
    a['share_05']=.5/a.distance_other
    a['share_1']=1/a.distance_other
    y=a[a.op].copy()
    assert len(y)==8
    for key,alpha in [('unadjusted',.05),('simultaneous',.05/2925)]:
        y[key+'_lo']=np.array([lo(x,alpha)for x in y.nt])/y.max_other
    z=y[['name','nih','st25','rep','ndelta','nse','nt','d','base','cells','max_raw','max_resid','max_other',
         'distance','distance_resid','distance_other','share_05','share_1','unadjusted_lo','simultaneous_lo']]
    save('distance',z)
    rows=[]
    for g,v in [('positive',a),('A',a[a.A]),('Z',a[a.Z]),('AZ',a[a.AZ]),('not_AZ',a[~a.AZ]),
                ('high',a[a.cells>.1]),('six',a[a.op&a.rep]),('eight',a[a.op]),
                ('neither_AZ',a[a.AZ&~(a.sig|a.Nonly|a.Uonly)])]:
        rows.append(dict(group=g,n=len(v),positive=sum(v.d>0),d_median=v.d.median(),
             median_max_other=v.max_other.median(),median_signed=(v.d/v.max_other).median(),
             pos_half=sum(v.d>.5*v.max_other),pos_one=sum(v.d>v.max_other),pos_two=sum(v.d>2*v.max_other),
             neg_two=sum(v.d< -2*v.max_other)))
    save('scales',rows)
    print(z[['name','d','distance','distance_other','unadjusted_lo','simultaneous_lo']].round(2).to_string(index=False))


if __name__=='__main__':stress(*data(*sys.argv[1:3]))
