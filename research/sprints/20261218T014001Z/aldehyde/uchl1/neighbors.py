"""P59j. Does a third classifier based on other genes recover similar cells?
Use unlabeled target-free features for the neighborhood graph. The reference
labels still come from this study. This is a robustness check only.
"""
from cells import *
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.preprocessing import normalize


def components(folder,z,banned):
    xx=[]
    for i,group,y,ann in matrices(folder):
        ok=~ann.gene.isin(banned)&~ann.gene.duplicated(False)&~ann.gene.str.match(r'^(mt-|Rp[ls][0-9])')
        use=eligible(z[z.i==i])
        x=y[:,use][ok.to_numpy()].T.tocsr().astype(np.float32)
        xx.append(x)
    wide=sp.vstack(xx,format='csr')
    del xx
    ix=eligible(z)
    assert wide.shape[0]==ix.sum()
    ok=np.asarray((wide>0).sum(axis=0)).ravel()>=ix.sum()*.01
    x=wide[:,ok]
    del wide
    scale=1e4/z.umi.values[ix]
    x.data=np.log1p(x.data*np.repeat(scale.astype('float32'),np.diff(x.indptr)))
    m=np.asarray(x.mean(axis=0)).ravel()
    v=np.asarray(x.multiply(x).mean(axis=0)).ravel()-m*m
    freq=pd.qcut(m,20,labels=False)
    disp=pd.Series(np.log(v/m))
    s=(disp-disp.groupby(freq).transform('mean'))/disp.groupby(freq).transform('std')
    top=s.nlargest(2000).index.to_numpy()
    print('remaining genes, expressed >=1%, selected',len(ok),len(m),len(top),flush=True)
    a=x[:,top].multiply(1/np.maximum(np.sqrt(v[top]),.2)).tocsr()
    a.data=np.minimum(a.data,10)
    model=PCA(n_components=35,svd_solver='arpack',random_state=20261218)
    reduction=model.fit_transform(a)
    print('variance fraction',model.explained_variance_ratio_.sum(),flush=True)
    return reduction


def projection(pcs,z,tag,actual,k=25):
    # Every query excludes all nuclei from the same animal.
    x=normalize(pcs)
    ix=eligible(z)
    index=pd.Index(actual.index)
    ref=index.get_indexer(np.asarray(tag)[ix])
    assert min(ref)>=0 and len(ref)==len(x)
    mouse=z.i.values[ix]
    yy=np.zeros((len(x),len(index)))
    for j in range(0,len(x),256):
        sim=x[j:j+256] @ x.T
        sim[mouse[j:j+256,None]==mouse]=-2.
        nn=np.argpartition(-sim,k-1,axis=1)[:,:k]
        assert (mouse[nn]!=mouse[j:j+256,None]).all()
        block=yy[j:j+256,:]
        np.add.at(block,(np.arange(len(nn))[:,None],ref[nn]),1/k)
    assert np.allclose(yy.sum(axis=1),1)
    result=pd.DataFrame(index=z.index)
    result.loc[ix,'graph']=index[yy.argmax(axis=1)]
    result.loc[ix,'strength']=yy.max(axis=1)
    result.loc[ix,'MTJ_neighbor']=yy[:,index.get_loc('MTJ')]
    return result


def graph_summary(pcs,z,main,actual,out):
    ids=eligible(z)
    report=[]
    for keep,k in [(35,25),(20,15),(35,50)]:
        g=projection(pcs[:,:keep],z,main,actual,k=k)
        method='g'+str(keep)+'_'+str(k)
        report.append(evaluate(z,method,actual,g.graph,ids))
        print('agreement',np.mean(g.graph[ids]==main[ids]),flush=True)
        if (keep,k)==(35,25):primary=g
    pd.concat(report,ignore_index=True).to_csv(out/'graph_frequency.csv',index=False,float_format='%.9g')
    by_type(z,'graph',primary.graph,ids).to_csv(out/'graph_source.csv',index=False,float_format='%.9g')
    return primary
