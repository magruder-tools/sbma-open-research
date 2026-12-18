"""P65k. Test exact coverage transitions at annotated Clcn1 exon boundaries.
Net depth changes need not equal spliced reads and cannot identify a partner locus.
"""
from neighbor import *
from scipy.stats import spearmanr
import warnings


def jump(d,c,p,out):
    rows=[];relation=[];contrast=[];ranks=[]
    for s in SEP:
        md,gs=prior(c,s)
        pre='sra.junctions.'+s+'.ALL.'
        rr=pd.read_table(d/(pre+'RR.gz'),usecols=[0,1,2,4])
        k,=rr.index[(rr.chromosome=='chr6')&(rr.start==42293019)&(rr.end==42293443)&(rr.strand=='+')]
        ids=pd.read_table(d/(pre+'ID.gz')).rail_id
        ix=pd.Series(md.index,index=md.rail_id).loc[ids].values
        with threadpool_limits(limits=1),gzip.open(d/(pre+'MM.gz'),'rb') as f:
            v=mmread(f).tocsr()
        inc=pd.Series(v[k].toarray().ravel(),index=ix).loc[md.index]
        run={}
        for rid in md.index:
            with np.load(p/(rid+'.npz')) as f:run[rid]=f['coverage']
        x=np.array(list(run.values()),dtype=int)
        a=42293444-1-LO
        b=42293522-1-LO
        assert b-a+1==79
        # Same-width events slid across intron. Keep zero and offsets -340 to +340.
        shifts=np.arange(-340,341)
        left=x[:,a+shifts]-x[:,a-1+shifts]
        right=x[:,b+shifts]-x[:,b+1+shifts]
        scale=(x[:,42292941-1-LO:42293018-LO].sum(axis=1)+x[:,42294078-1-LO:42294156-LO].sum(axis=1))/157
        assert (scale>0).all()
        by=pd.DataFrame({'left':left[:,340],'right':right[:,340],'incoming':inc.values},index=md.index)
        by['relLeft']=100*by.left/scale
        by['relRight']=100*by.right/scale
        by['relBoth']=100*(by.left+by.right)/2/scale
        for g,ix in groups(md):
            idx=md.index.get_indexer(ix)
            vals=by.loc[ix]
            for key,y in vals.items():
                rows.append([s,g,key,len(y),y.sum(),y.mean(),y.median(),y.min(),y.max(),sum(y>0)])
            for key,arr in [('left',left),('right',right),('pooled',left+right),('minimum',np.minimum(left,right))]:
                for ref,n in [('net',np.ones(len(scale))),('scaled',scale/100)]:
                    m=(arr[idx]/n[idx,None]).mean(axis=0)
                    ranks.append([s,g,key,ref,m[340],sum(m>=m[340]),len(m),shifts[np.argmax(m)],max(m),
                                  np.quantile(m,.95),np.quantile(m,.05)])
            if g=='all':
                for f1,f2 in [('incoming','left'),('incoming','right'),('left','right')]:
                    u=vals[f1];w=vals[f2]
                    relation.append([s,f1,f2,len(vals),int(sum(u==w)),int(sum(abs(u-w)<=1)),u.sum(),w.sum(),
                                     abs(u-w).median(),u.corr(w),spearmanr(u,w).statistic])
        pairs=([(f'DN_{k}',f'CTL_{k}') for k in (0,1,3,7,14,30,90)] if s==SEP[0] else
               [('WT_VEH_DEN','WT_VEH_CON'),('WT_NVS-HD1_DEN','WT_VEH_DEN'),('iRKO_VEH_DEN','WT_VEH_DEN')])
        for a,b in pairs:
            def sub(t):
                ix=md.loc[md.arm==t]
                if 'pair' in md:ix=ix.sort_values('pair')
                return by.loc[ix.index,g].to_numpy()
            for g in by:
                u,y=sub(a),sub(b)
                l=(u.sum()-u)/(len(u)-1)
                h=(y.sum()-y)/(len(y)-1)
                if 'pair' in md:o=l-h;e=u-y
                else:o=np.r_[l-y.mean(),u.mean()-h];e=(u[:,None]-y).ravel()
                contrast.append([s,g,a,b,u.mean()-y.mean(),int((e>0).sum()),len(e),o.min(),o.max()])
    for fn,w,col in [
           ('transition',rows,'study group measure n total mean median min max positive'),
           ('windows',ranks,'study group measure scale observed atLeast positions peakShift max upper lower'),
           ('agreement',relation,'study left right n equal withinOne sumLeft sumRight mad r rho'),
           ('effects',contrast,'study measure arm reference effect positive comparisons low high')]:
        pd.DataFrame(w,columns=col.split()).to_csv(out/('jump_'+fn+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':
    d,c,p,out=map(Path,sys.argv[1:5])
    sources(d,False)
    jump(d,c,p,out)
