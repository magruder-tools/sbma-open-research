"""Count-scale bridge. Descriptive summaries of archived matrices. No new fitted DEG tests."""
import re,sys
from itertools import product,combinations
from scipy.stats import rankdata
from shared import *
def read(folder):
    fs=source(folder,{'GSE216372','GSE305395'})
    p,=[p for k,p in fs.items() if k.endswith('xlsx')]
    x=pd.read_excel(p,sheet_name='all_genes_all_samples_final_add')
    ko=x.iloc[:,1:9].to_numpy(float)
    assert all(c.startswith('WT_') for c in x.columns[1:5]) and all(c.startswith('ARKO_') for c in x.columns[5:9])
    # Same reconstruction as the earlier reversal/counts.py.
    titles={}
    with gzip.open(fs['GSE305395_family.soft.gz'],'rt') as f:
        for entry in f.read().split('^SAMPLE = ')[1:]:
            k=re.search(r'!Sample_title = 52w-(\w+)',entry)
            if k:
                name=k.group(1)
                assert name not in titles and 'tissue: Tibialis anterior' in entry
                titles[name]=re.search(r'Library name: (\S+)',entry).group(1)
    cols=[titles[g+str(i)] for g in ['WT','AR113Q','ASO'] for i in range(1,5)]
    a=pd.read_csv(fs['GSE305395_07587-ZY_gene_expected_count.csv.gz'],keep_default_na=False,low_memory=False)
    assert set(cols)==set(a.columns[4:]) and len(set(cols))==len(titles)==12
    aso=a[cols].to_numpy(float)
    l=x.GeneID.astype(str).str.split('.').str[0]
    r=a.gene_id.astype(str).str.split('.').str[0]
    assert l.is_unique and r.is_unique
    kp=pd.DataFrame({'i':np.arange(len(l)),'ko_name':x.Genename.to_numpy()},index=l)
    ap=pd.DataFrame({'j':np.arange(len(r)),'aso_name':a.external_gene_name.to_numpy()},index=r)
    link=kp.join(ap,how='inner',validate='one_to_one')
    assert np.isfinite(ko).all() and np.isfinite(aso).all() and min(ko.min(),aso.min())>=0
    return ko,aso,link
def factors(x):
    v=x[np.all(x>0,axis=1)]
    y=np.median(v/np.exp(np.mean(np.log(v),axis=1,keepdims=True)),axis=0)
    return dict(MR=y,CPM=x.sum(0)/1.e6,raw=np.ones(x.shape[1]))
def focus(a,b,link,out):
    rows=[];qc=[];sp=[]
    wanted=list(dict.fromkeys(TARGETS+['Myl3','Csrp3','Ttn','Mybpc1','Art3','Hspb6','Ca3','Chchd10','Rgma']))
    j=link[link.ko_name.isin(wanted)|link.aso_name.isin(wanted)]
    write(out,'matched_genes',j.rename_axis('stable_id').reset_index().drop(columns=['i','j']))
    j=j[j.ko_name==j.aso_name]
    assert j.ko_name.is_unique
    n=j.ko_name.tolist()
    def yield_rows(z,h):
        k=range(z.shape[1]); kept=[i for i in k if i not in h]
        return z[:,kept],kept
    for side,x,ix,dirs in [('KO',a,j.i,[(0,4,'KO_WT')]),('SBMA',b,j.j,[(0,8,'ASO_WT'),(0,4,'disease_WT'),(4,8,'ASO_disease')])]:
        for label,f in factors(x).items():
            qc+= [dict(study=side,sample=i+1,scale=label,factor=w) for i,w in enumerate(f)]
        for left,right,contrast in dirs:
            hold={}
            # Keep the third arm in the normalization if present. Recompute on retained samples.
            for h in [()]+list(product(range(left,left+4),range(right,right+4))):
                y,kept=yield_rows(x,h)
                for label,f in factors(y).items():
                    z=y[ix,:]/f
                    for pos,defn in [(False,'ratio_means'),(True,'geometric')]:
                        def avg(m):
                            v=z[:,[i for i,k in enumerate(kept) if m<=k<m+4]]
                            if pos:
                                with np.errstate(divide='ignore'):return np.exp(np.mean(np.log(v),axis=1))
                            return v.mean(1)
                        den,num=avg(left),avg(right)
                        with np.errstate(divide='ignore',invalid='ignore'):u=num/den
                        u[(den<=0)|(num<=0)]=np.nan
                        for i,g in enumerate(n):
                            extras={'Sln':DEN,'Ar':['Atp2a1','Atp2a2']}.get(g,[])
                            for d in ['none']+extras:
                                v=1.0 if d=='none' else u[n.index(d)]
                                key=(label,defn,g,d)
                                hold.setdefault(key,[]).append(u[i]/v)
                        if not pos and not h and label=='MR':
                            for i,g in enumerate(n):
                                vv=y[ix.to_numpy()[i],:]
                                sp.append(dict(contrast=contrast,gene=g,baseline_mean=den[i],other_mean=num[i],
                                        min_baseline_count=vv[left:left+4].min(),min_other_count=vv[right:right+4].min()))
            for (label,defn,g,d),val in hold.items():
                lo,hi,nok=bounds(val[1:])
                rows.append(dict(contrast=contrast,scale=label,definition=defn,gene=g,divisor=d,fold=val[0],omit_low=lo,omit_high=hi,omit_valid=nok))
    write(out,'matched',rows);write(out,'factors',qc);write(out,'matched_support',sp)
def ranks(a,b,link,out):
    # Label-invariant support. No pseudocount required. Log2 rank contrasts
    # are invariant to a per-library scalar on the common set.
    stats=[];tails=[];outliers=[]
    x=a[link.i];y=b[link.j]
    for floor in [1,10,50]:
        use=(x.min(1)>=floor)&(y.min(1)>=floor)
        u=np.log2(x[use]);v=np.log2(y[use])
        z=link[use];n=use.sum()
        for by,c in [('ASO_WT',[0,1,2,3,8,9,10,11]),('disease_WT',list(range(8))),('ASO_disease',list(range(4,12)))]:
            wt=list(range(4));case=list(range(4,8))
            def delta(a0,xs,ys):return a0[:,ys].mean(1)-a0[:,xs].mean(1)
            def matrix(a0,discard):
                d=[]
                if discard:
                    for i,k in product(wt,case):d.append(delta(a0,[s for s in wt if s!=i],[s for s in case if s!=k]))
                else:
                    for p in combinations(range(8),4):
                        d.append(delta(a0,list(p),[i for i in range(8) if i not in p]))
                q=rankdata(np.array(d),axis=1);q-=q.mean(1,keepdims=True)
                return q/np.linalg.norm(q,axis=1,keepdims=True)
            za=v[:,c]
            k=matrix(u,False);m=matrix(za,False)
            ref=k @ m.T
            obs=ref[0,0]
            drop=matrix(u,True) @ matrix(za,True).T
            stats.append(dict(min_all=floor,contrast=by,n=n,same_name=(z.ko_name==z.aso_name).sum(),rho=obs,
                   null_abs_ge_all=(abs(ref)>=abs(obs)-1.e-12).sum(),grid=ref.size,
                   null_abs_ge_ko=(abs(ref[:,0])>=abs(obs)-1.e-12).sum(),null_abs_ge_aso=(abs(ref[0])>=abs(obs)-1.e-12).sum(),
                   omit_min=drop.min(),omit_max=drop.max(),omit_median=np.median(drop),omit_pairs=drop.size))
            if floor!=10:continue
            # MR center shifts, direction and extreme ranks. Same four mice in each group.
            df=delta(u,wt,case)-delta(np.log2(factors(a)['MR'])[None,:],wt,case)[0]
            ef=delta(za,wt,case)-delta(np.log2(factors(b)['MR'][c])[None,:],wt,case)[0]
            for tag,sel in [('all',np.ones(n,bool)),('twofoldKO',abs(df)>=1),('twofold_other',abs(ef)>=1),('twofold_both',(abs(df)>=1)&(abs(ef)>=1))]:
                tails.append(dict(contrast=by,set=tag,total=sel.sum(),plus_plus=((df>0)&(ef>0)&sel).sum(),minus_minus=((df<0)&(ef<0)&sel).sum(),
                    plus_minus=((df>0)&(ef<0)&sel).sum(),minus_plus=((df<0)&(ef>0)&sel).sum()))
            # Descriptive difference of two within-study contrasts, never a treatment estimate.
            diff=ef-df
            for name in ['Sln','Ar','Atp2a1','Atp2a2','Chrng','Eda2r','Pla2g4b','Ca3','Csrp3','Myl3','Ttn','Mybpc1','Hspb6']:
                wh=np.where(z.ko_name.eq(name)&z.aso_name.eq(name))[0]
                if len(wh)!=1:continue
                i=wh.item()
                neighbourhood=(abs(u[:,wt].mean(1)-u[i,wt].mean())<=1)&(abs(za[:,wt].mean(1)-za[i,wt].mean())<=1)
                outliers.append(dict(contrast=by,symbol=name,n=n,KO_log2=df[i],other_log2=ef[i],difference=diff[i],
                     larger_or_equal=(diff>=diff[i]).sum(),at_least_abs=(abs(diff)>=abs(diff[i])).sum(),
                     near_baseline=neighbourhood.sum(),near_ge=((diff>=diff[i])&neighbourhood).sum(),
                     near_abs=((abs(diff)>=abs(diff[i]))&neighbourhood).sum()))
    write(out,'rank_correlations',stats);write(out,'tails',tails);write(out,'outliers',outliers)
if __name__=='__main__':
    folder=Path(sys.argv[1]);out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    a,b,L=read(folder)
    print('rows KO, ASO, joined, symbols identical',len(a),len(b),len(L),(L.ko_name==L.aso_name).sum(),flush=True)
    focus(a,b,L,out);ranks(a,b,L,out)
