"""Post hoc scale comparison for high-abundance gene influence. Libraries within a mouse are paired."""
from b03_axes import *
def main(a):
    d,genes=readmeta(a);p=a.inputs/'b03';rows=[];summ=[]
    names=['Malat1','Meg3']
    idx=np.array([np.flatnonzero(genes==v)[0] for v in names])
    for typ in sorted(d.type.unique()):
        f=p/(typ+'.npz')
        if not f.exists():continue
        q=np.load(f);g=q['groups'];ids=q['ids'];n=q['sizes'];cell=q['cell'][:,idx].astype(float)
        v,x=readtype(a,d,typ)
        frac=np.sqrt(x[:,idx].toarray()*1.e6/v.corrected_umi.values[:,None])
        del x
        for j,name in enumerate(names):
            z=cell[:,j]
            m,w,t,y,r=[z[g==arm] for arm in ['52_M','52_W','52_ASO','26_M','26_W']]
            old_diff=m.mean()-w.mean();t_diff=m.mean()-t.mean()
            prefix=dict(cell=typ,complete5=bool(len(ids)==18 and n.min()>=5),gene=name,
                 mutant_WT=old_diff,mutant_treated=t_diff,WT_age=w.mean()-r.mean(),mutant_age=m.mean()-y.mean(),
                 mutant_mean=m.mean(),WT_mean=w.mean(),treated_mean=t.mean(),treated_sd=t.std(ddof=1),
                 n_treated=len(t),treated_above_mutant=int((t>m.mean()).sum()),treated_closer_WT=int((abs(t-w.mean())<abs(old_diff)).sum()))
            diffs=[]
            for first,second in pairmap.items():
                a1=frac[v.batch==first,j];a2=frac[v.batch==second,j]
                if not min(len(a1),len(a2)):continue
                delta=a1.mean()-a2.mean()
                diffs.append(delta)
                rows.append({**prefix,'mouse':first,'n1':len(a1),'n2':len(a2),
                             'first':a1.mean(),'second':a2.mean(),'first_minus_second':delta,
                             'larger_than_disease':abs(delta)>abs(old_diff)})
            absd=np.abs(diffs)
            summ.append({**prefix,'paired_libraries':len(diffs),'larger_than_disease':int((absd>abs(old_diff)).sum()),
                         'larger_than_treatment':int((absd>abs(t_diff)).sum()),
                         'same_sign_WT_age':int((np.array(diffs)*prefix['WT_age']>0).sum())})
    write(a,'B03_gene_scale_pairs',rows)
    write(a,'B03_gene_scale',summ)
if __name__=='__main__':main(args())
