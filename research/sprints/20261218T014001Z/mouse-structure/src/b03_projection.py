"""B03. Check individual-vs-individual proximity and two-animal test groups.
Exploratory follow-up to b03_holdout, all feature ranking uses untreated training animals only.
"""
from b03_core import *
def axis(x,y,k=200,omit_top=0):
    u=x.mean(0)-y.mean(0)
    score=np.abs(u)
    if omit_top:
        abundance=x.sum(0)+y.sum(0)
        score[np.argsort(-abundance,kind="stable")[:omit_top]]=-1
    f=np.argsort(-score,kind="stable")[:k]
    return f,u[f]/np.linalg.norm(u[f])
def cross_norm(z):
    # Mean of distinct-animal cross products, allowing scalar or multigene profiles.
    a=z.reshape(len(z),-1);k=a @ a.T
    return (k.sum()-np.trace(k))/(len(a)*(len(a)-1))
def distance(a,b):
    return cross_norm(a)+cross_norm(b)-2*np.sum(a.mean(axis=0)*b.mean(axis=0))
def evaluate(m,w,t,drop):
    rows=[]
    for i,j in itertools.product(range(3),range(3)):
        ma=np.delete(m,i,axis=0);wa=np.delete(w,j,axis=0)
        features,u=axis(ma,wa,omit_top=drop)
        test_m=(m[i,features]-w[j,features])@u
        test_t=(t[:,features]-w[j,features])@u
        # Contrasting the treatment-group centroid against one untreated animal may favor the centroid.
        cell=dict(separation=test_m,displacement=test_m-test_t.mean(),
                centroid_gain=abs(test_m)-abs(test_t.mean()),
                mean_individual_gain=abs(test_m)-np.abs(test_t).mean(),
                pair_fraction_closer=float((np.abs(test_t)<abs(test_m)).mean()))
        # Reverse train/test roles, leaving two mice per untreated arm for off-diagonal products.
        f,q=axis(m[i:i+1],w[j:j+1],omit_top=drop)
        mt=ma[:,f];wt=wa[:,f];tt=t[:,f]
        cell.update(test_two_separation=(mt.mean(0)-wt.mean(0))@q,
                     test_two_displacement=(mt.mean(0)-tt.mean(0))@q,
                     test_two_axis_gain=distance(mt@q,wt@q)-distance(tt@q,wt@q),
                     test_two_panel_gain=(distance(mt,wt)-distance(tt,wt))/len(f))
        rows.append(cell)
    d=pd.DataFrame(rows)
    return {**d.mean().to_dict(),**{k+'_positive_folds':int((d[k]>0).sum()) for k in d if k!='pair_fraction_closer'}}
def main(a):
    p=a.inputs/'b03';d,genes=readmeta(a)
    rows=[]
    for typ in sorted(d.type.unique()):
        f=p/(typ+'.npz')
        if not f.exists():continue
        q=np.load(f);g=q['groups'];depth=np.load(p/'per'/f.name)
        for tr,z in [('log_CPM',np.log2(1+normalize(q['counts']))),('sqrt_cell',q['cell'].astype(float)),
                         ('detection500',depth['detection'])]:
            for drop in [0,20]:
                r=evaluate(z[g=='52_M'],z[g=='52_W'],z[g=='52_ASO'],drop)
                rows.append(dict(cell=typ,transform=tr,drop=drop,**r))
    d=pd.DataFrame(rows)
    write(a,'B03_projection_checks',d)
    results=[]
    for (tr,drop),q in d.groupby(['transform','drop']):
        v={'transform':tr,'drop':drop,'n_types':len(q)}
        for name in ['separation','displacement','centroid_gain','mean_individual_gain',
                     'test_two_separation','test_two_displacement','test_two_axis_gain','test_two_panel_gain']:
            v['positive_'+name]=int((q[name]>0).sum())
        results.append(v)
    write(a,'B03_projection_summary',results)
if __name__=='__main__':main(args())
