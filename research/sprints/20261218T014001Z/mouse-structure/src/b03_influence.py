"""Post hoc sensitivity of the MN_Chat 200-gene projection to individual transcripts."""
from b03_projection import *
def evaluate_influence(z,g,genes,drop):
    use=~np.isin(genes,drop)
    m,w,t=[z[g==s][:,use] for s in ['52_M','52_W','52_ASO']]
    x=genes[use]
    contributions=np.zeros((9,2,len(x)))
    freq=np.zeros(len(x),int)
    gains=[]
    for h,(i,j) in enumerate(itertools.product(range(3),range(3))):
        a=np.delete(m,i,axis=0);b=np.delete(w,j,axis=0)
        f,q=axis(a,b);freq[f]+=1
        contributions[h,0,f]=(m[i,f]-w[j,f])*q
        contributions[h,1,f]=(m[i,f]-t[:,f].mean(0))*q
        gains.append(abs((m[i,f]-w[j,f])@q)-abs((t[:,f].mean(0)-w[j,f])@q))
    per_gene=contributions.mean(0);s=contributions.sum(2)
    row=dict(omitted=','.join(drop) or 'none',separation=s[:,0].mean(),positive_separation_folds=int((s[:,0]>0).sum()),
             displacement=s[:,1].mean(),positive_displacement_folds=int((s[:,1]>0).sum()),
             centroid_gain=np.mean(gains),positive_gain_folds=int((np.asarray(gains)>0).sum()))
    leaders=[]
    for j in np.argsort(-np.abs(per_gene[0]),kind='stable')[:12]:
        leaders.append(dict(gene=x[j],selected_in_folds=int(freq[j]),separation_contribution=per_gene[0,j],displacement_contribution=per_gene[1,j],
                     share_of_absolute_separation=float(abs(per_gene[0,j])/np.abs(per_gene[0]).sum())))
    return row,leaders
def main(a):
    d,genes=readmeta(a);p=a.inputs/'b03';q=np.load(p/'MN_Chat.npz')
    g=q['groups'];z=q['cell'].astype(float)
    top,leaders=evaluate_influence(z,g,genes,[])
    drops=[[],['Malat1'],['Meg3'],['Malat1','Meg3'],[v['gene'] for v in leaders[:3]],[v['gene'] for v in leaders[:5]]]
    for name in [v['gene'] for v in leaders[:4]]:
        if [name] not in drops:drops.append([name])
    rows=[evaluate_influence(z,g,genes,d)[0] for d in drops]
    write(a,'B03_motor_influence',leaders)
    write(a,'B03_motor_omission',rows)
    summary=[]
    for j,mouse in enumerate(q['ids']):
        c=q['counts'][j]
        out=dict(mouse=mouse,group=g[j],nuclei=int(q['sizes'][j]),UMI=int(c.sum()))
        for name in sorted({v['gene'] for v in leaders[:3]}|{'Malat1','Meg3'}):
            i=np.flatnonzero(genes==name)[0]
            out[name+'_fraction']=c[i]/c.sum()
            out[name+'_mean_sqrt_CPM']=z[j,i]
        summary.append(out)
    write(a,'B03_motor_abundance',summary)
if __name__=='__main__':main(args())
