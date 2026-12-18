"""P63n. Compare aggregate strain differences and disease-side changes by gene."""
from tracks import init,data,Path,sys,pd,np,spearmanr


def compare(d,out):
    init(d,False,False)
    tab,_=data(d)
    x=np.log2(tab.iloc[:,8:]+.5)
    mean=pd.DataFrame({arm:x.iloc[:,j:j+3].mean(axis=1)
                       for j,arm in zip(range(0,12,3),['CL','CR','BL','BR'])})
    v=pd.read_csv(out/'readcounts.csv')
    rows=[];stats=[]
    for (k,rule),q in v.groupby(['k','rule']):
        genes=sorted(set(q.gene)&set(mean.index))
        print(k,rule,len(genes),'unmapped',sorted(set(q.gene)-set(genes)))
        qs=q.set_index(['gene','side'])
        raw=pd.DataFrame({g+s:qs[g].xs(s,level=1) for g in 'CB' for s in 'LR'}).loc[genes]
        for lhs,rhs in [('CR','BR'),('CL','BL'),('CR','CL'),('BR','BL')]:
            a=np.log2((raw[lhs]+.5)/(raw[rhs]+.5))
            b=(mean[lhs]-mean[rhs]).loc[genes]
            for g in genes:
                rows.append([k,rule,lhs,rhs,g,raw.at[g,lhs],raw.at[g,rhs],a[g],b[g]])
            for cutoff in [0,20,100]:
                ix=(raw[lhs]+raw[rhs])>=cutoff
                y=a[ix];z=b[ix]
                stats.append([k,rule,lhs,rhs,cutoff,len(y),(y*z>0).sum(),(y*z==0).sum(),
                              (y*z<0).sum(),spearmanr(y,z).statistic,
                              y.rank(ascending=False).get('Uchl1',np.nan),z.rank(ascending=False).get('Uchl1',np.nan)])
    for name,values,cols in [('agreement',stats,'cutoff n concordant tied opposite rho Uchl1_raw Uchl1_table'),
                             ('contrasts',rows,'gene nLeftTerm nRightTerm logRaw logTable')]:
        pd.DataFrame(values,columns=('k rule lhs rhs '+cols).split()).to_csv(out/(name+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':compare(*map(Path,sys.argv[1:3]))
