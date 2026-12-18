"""P62e. Test transport of within-fast relationships to whole muscle.
Bulk analysis was added after observing univariate patterns in these data.
"""
from inputs import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import fibers_human as fh
from scipy.stats import rankdata


def partial(y,z,x):
    design=np.c_[np.ones(len(y)),rankdata(x,axis=0)]
    a=np.array([rankdata(y),rankdata(z)]).T
    resid=a-design @ np.linalg.lstsq(design,a,rcond=None)[0]
    return np.corrcoef(resid.T)[0,1]


def run(d,c,out):
    fh.check(d,fh.FILES)
    fh.acquire.check([r for r in fh.acquire.manifest() if r['key']=='hum'],c)
    z,m=fh.data(d,200398)
    a=fh.names(c)
    results=[]
    for k,pc,x in fh.measures(fh.normalized(z,a)):
        if k not in ('CPM','median') or pc not in (0.,.5):continue
        for nuisance in [['fast'],['fast','age']]:
            q=m[nuisance].values
            for exposure in ['MYH1','MYH2','MYH1/MYH2']:
                predictor=(x.loc['MYH1']-x.loc['MYH2'] if '/'in exposure else x.loc[exposure]).values
                for gene in ['SLN','ATP2A1','ATP2A2','SLN/ATP2A1','SLN/sum','PLN','CANX','ATP2A1/CANX']:
                    target=x.loc[gene].values
                    if not np.isfinite(target+predictor).all():continue
                    rho=partial(target,predictor,q)
                    drop=[]
                    for i in range(len(q)):
                        keep=np.arange(len(q))!=i
                        drop.append(partial(target[keep],predictor[keep],q[keep]))
                    raw=np.corrcoef(rankdata(target),rankdata(predictor))[0,1]
                    results.append([k,pc,'+'.join(nuisance),exposure,gene,raw,rho,min(drop),max(drop)])
    keys='method offset adjust predictor gene raw partial minDrop maxDrop'.split()
    pd.DataFrame(results,columns=keys).to_csv(out/'whole.csv',index=False,float_format='%.10g')


if __name__=='__main__':run(*map(Path,sys.argv[1:]))
