"""P65c. Exact intron counts on both sides of a developmental mouse Atp2a1 event."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'ligand'/'segments'))
from segments import prior,sources,SEP,gzip,pd,np,threadpool_limits,mmread,groups
from itertools import product

A=(126446127,126446544) # minus-strand exon 22 to 23
B=(126446587,126446870) # minus-strand exon 21 to 22
K=(126446127,126446870) # minus-strand exon 21 to 23


def extract(d,c,s):
    md,gs=prior(c,s)
    pre='sra.junctions.'+s+'.ALL.'
    rr=pd.read_csv(d/(pre+'RR.gz'),sep='\t',usecols=range(8),low_memory=False)
    ids=pd.read_table(d/(pre+'ID.gz')).rail_id
    index=pd.Series(md.index,index=md.rail_id).loc[ids].values
    assert set(ids)==set(md.rail_id) and len(ids)==len(md)
    with threadpool_limits(limits=1),gzip.open(d/(pre+'MM.gz'),'rb') as f:
        v=mmread(f).tocsr()
    assert v.shape==(len(rr),len(ids))
    sel=(rr.chromosome=='chr7')&rr.strand.eq('-')
    terms={};loc=[]
    for label,(a,b) in zip(['j23','j21','skip'],[A,B,K]):
        close=sel&((rr.start-a).abs()<=10)&((rr.end-b).abs()<=10)
        hits=close&(rr.start==a)&(rr.end==b)
        j,=rr.index[hits]
        terms[label]=v[j].toarray().ravel()
        assert terms[label].max()>0
        terms[label+'Local']=np.asarray(v[close.values].sum(axis=0)).ravel()
        for k in rr.index[close]:
            z=rr.loc[k]
            loc.append([s,label,k+1,int(k==j),z.start,z.end,z.strand,z.annotated,int(v[k].sum())])
    mat=pd.DataFrame(terms,index=index).loc[md.index]
    return md,mat,loc


def summaries(s,md,x):
    tab=[];tests=[]
    for tag in ['', 'Local']:
        j,k,y=[x[v+tag] for v in ['j23','j21','skip']]
        for label,den in [('mean',(j+k)/2),('j23',j),('j21',k)]:
            p=y/(y+den).replace(0,np.nan)*100
            for group,ix in groups(md):
                if group=='all':continue
                u=p.loc[ix]
                tab.append([s,tag or 'exact',label,group,len(u),u.count(),int(y.loc[ix].sum()),int(j.loc[ix].sum()),
                            int(k.loc[ix].sum()),100*y.loc[ix].sum()/(y+den).loc[ix].sum(),
                            u.mean(),u.median(),u.min(),u.max()])
            cases=([('DN_'+str(t),'CTL_'+str(t),True)for t in [0,1,3,7,14,30,90]] if s==SEP[0] else
                   [('WT_VEH_DEN','WT_VEH_CON',False),('WT_NVS-HD1_DEN','WT_VEH_DEN',False),
                    ('iRKO_VEH_DEN','WT_VEH_DEN',False)])
            for a,b,paired in cases:
                def arr(arm):
                    q=md.loc[md.arm==arm]
                    if paired:
                        q=q.sort_values('pair')
                        assert list(q.pair)==['1','2','3','4']
                    return p.loc[q.index].values
                u,w=arr(a),arr(b)
                if not np.isfinite(np.r_[u,w]).all():continue
                if paired:
                    r=u-w
                    drop=(r.sum()-r)/(len(r)-1)
                    omitBoth=drop
                else:
                    r=(u[:,None]-w).ravel()
                    omitU=(u.sum()-u)/(len(u)-1)
                    omitW=(w.sum()-w)/(len(w)-1)
                    drop=np.r_[omitU-w.mean(),u.mean()-omitW]
                    omitBoth=(omitU[:,None]-omitW).ravel()
                tests.append([s,tag or 'exact',label,a,b,int(paired),u.mean()-w.mean(),r.min(),r.max(),sum(r>0),
                              len(r),drop.min(),drop.max(),omitBoth.min(),omitBoth.max()])
    return tab,tests


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=True,parents=True)
    sources(d,False)
    tabs=[];cases=[];regions=[]
    for s in SEP:
        md,x,z=extract(d,c,s)
        a,b=summaries(s,md,x)
        tabs.extend(a);cases.extend(b);regions.extend(z)
    for name,rows,fields in [
        ('injury',tabs,'study window inclusion group n defined skip j23 j21 pooled mean median min max'),
        ('effects',cases,'study window inclusion numerator denominator paired points min max positive comparisons dropMin dropMax bothMin bothMax'),
        ('edges',regions,'study junction dataRow exact start end strand annotated total')]:
        pd.DataFrame(rows,columns=fields.split()).to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
