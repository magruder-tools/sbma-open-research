"""Pre-model checks on 24 culture libraries. Individual plots stay local."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.spatial.distance import pdist,squareform
from source import matrix,normalizations,publish


def run(cache,scratch,out):
    x,m,names=matrix(cache)
    mode,z=next(normalizations(x))
    keep=x.sum(axis=1)>=24
    log=np.log2(.5+z.loc[keep])
    centered=log.sub(log.mean(axis=1),axis=0).to_numpy()
    v,s,h=np.linalg.svd(centered,full_matrices=False)
    scores=h.T*s
    share=s*s/(s*s).sum()
    dist=squareform(pdist(centered.T))
    np.fill_diagonal(dist,np.inf)
    near=np.argmin(dist,axis=1)
    line=m.line.to_numpy()
    drug=m.drug.to_numpy()
    isline=line==line[near]
    same=(line[:,None]==line)&(drug[:,None]==drug)
    def within(i):return dist[i][same[i]&np.isfinite(dist[i])].mean()
    ratio=np.array([within(i)/dist[i,line!=line[i]].min() for i in range(len(line))])
    row=dict(raw_genes=len(x),columns=len(m),lines=m.line.nunique(),library_min=x.sum().min(),
             library_max=x.sum().max(),detected_min=x.gt(0).sum().min(),detected_max=x.gt(0).sum().max(),
             pca_genes=keep.sum(),pc1=share[0],pc2=share[1],nearest_same_line=isline.sum(),
             nearest_same_line_and_arm=(isline & (drug==drug[near])).sum(),
             median_within_over_other=np.median(ratio),max_within_over_other=ratio.max())
    print(row)
    publish(pd.DataFrame([row]),out,'quality')
    scratch.mkdir(parents=True,exist_ok=True)
    fig,axes=plt.subplots(2,3,figsize=(11,6.2),layout='constrained')
    A,B,C,D,E,F=axes.flat
    color={k:v for k,v in zip(sorted(m.line.unique()),['#2f5685','#368790','#b46320','#902b34'])}
    shades=[color[k] for k in line]
    A.bar(range(24),x.sum()/1e6,color=shades)
    A.set_title('Library total (millions)')
    B.bar(range(24),x.gt(0).sum()/1e3,color=shades)
    B.set_title('Positive rows (thousands)')
    for i,(k,c) in enumerate(color.items()):
        for arm,point in [(False,'o'),(True,'^')]:
            sel=(line==k)&(drug==arm)
            C.scatter(*scores[sel,:2].T,c=c,s=33,marker=point,label=(f'Line {i+1}' if arm else None))
    C.set_title('PC1 and PC2, triangle = exposed')
    C.legend(fontsize=7)
    D.imshow(np.where(np.isfinite(dist),dist,0),cmap='cividis')
    D.set_title('Euclidean distance')
    E.hexbin(log.mean(axis=1),log.std(axis=1),gridsize=60,bins='log',mincnt=1,cmap='viridis')
    E.set_title('Mean versus SD of log abundance')
    F.bar(range(24),ratio,color=shades)
    F.axhline(1,c='#555555',ls='--',lw=1)
    F.set_ylim(0,max(1.05,ratio.max()*1.13))
    F.set_title('Within group / closest other line')
    fig.savefig(scratch/'quality.png',dpi=105)
    plt.close(fig)


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]) if len(sys.argv)>3 else Path(__file__).with_name('results'))
