"""H03g. A mechanical exposure-scale scenario, not an assay correction."""
from replicate import *
def scale_rows(path):
    a=pd.read_csv(root/'shifts.csv')
    def ratio(restriction,definition):
        return a[(a.sex=='F') & (a.comparison=='later_earlier') & (a.restriction==restriction)&
                 (a.measure==definition)].ratio.item()
    for z in 'HI':
        d=panel(z,path)
        for label,cond in [('main',d.male),('BMI',d.male&d.bmi.notna()),('fast8',d.male&d.PHDSESN.eq(0)&d.fast.ge(8))]:
            q=d[cond&d.Tnm.notna()&d.S.notna()]
            lw=np.log(q.w.to_numpy())
            for tag,c in [('unchanged',1),('older_female',ratio('all','arithmetic')),
                          ('fasting_female',ratio('fast8','arithmetic')),('geometric_female',ratio('all','geometric'))]:
                X=matrix(q,mu=60.28/c,sd=21.1/c)
                if label=='BMI':X=np.vstack([X,moment(q.bmi.to_numpy(),28,5).T])
                p=solve(X,lw)
                f=free(q.Tnm,c*q.S)
                yield dict(period=z,domain=label,scenario=tag,scale=c,n=len(p),eff=1/(p @ p),
                     largest=max(p),mean_T=p @ q.Tnm,mean_fixed=p @ f,high=p @ q.T_high,
                     scaled_mean_S=p @ (c*q.S))
if __name__=='__main__':
    a=pd.DataFrame(list(scale_rows(sys.argv[1] if len(sys.argv)>1 else None)))
    a.to_csv(root/'scale.csv',index=False,float_format='%.9g')
    print(a[a.scenario.isin(['unchanged','older_female'])].round(4).to_string(index=False))
