from cross import *
def signed_diff(st,hi,lo):
    x=np.log2(st.x+.5)
    return x.loc[:,st.group==hi].mean(1)-x.loc[:,st.group==lo].mean(1)
def decorate(u,peak,cohorts):
    f=u.join(peak[['LSD1','GR']])
    for st in cohorts:
        if st.key not in ['injury_ad','injury_if','day14','surgery14','day90','injury_stage','gc','cachexia','ar45','bmp']: continue
        for hi,lo in pairs(st):
            name=st.key+'_'+hi+('_vs_fasted' if lo=='fasted' else '')
            assert name not in f
            f[name]=f.symbol.map(signed_diff(st,hi,lo))
    return f
def summary(f,tr,st,n,zname):
    left=f[f.stat>0].nlargest(n,'stat').index
    right=f[f.stat<0].nsmallest(n,'stat').index
    assert len(left)==len(right)==n
    def bal(a): return a.loc[left].mean()-a.loc[right].mean()
    k=dict(analysis=zname,n=n,universe=len(f),
        rank=spearmanr(f.treatment,f.KO).statistic,
        expected_positive_moved_up=(f.treatment.loc[left]>0).sum(),
        expected_negative_moved_down=(f.treatment.loc[right]<0).sum(),
        mean_up=f.treatment.loc[left].mean(),mean_down=f.treatment.loc[right].mean(),
        **exact(log_panel(tr,left,right),3),
        stage_filtered=bal(f.stage),KO_in_sample=bal(f.KO))
    assert np.isclose(k['mean_log2_difference'],bal(f.treatment))
    for col in f:
        if col.startswith(('injury_','day','surgery','gc_','cachexia_','ar45_','bmp_')):
            k[col]=bal(f[col])
    return k
def masks(f):
    yes=f.stage.notna()
    early=f.stage.abs()<np.log2(1.3)
    clean=(f[['injury_ad_injured','injury_if_injured','day14_DN']].abs()<np.log2(1.5)).all(1)
    for name,fl in [('all',yes),('stage',early),('stage_quiet',early&clean)]:
        l=f.LSD1<=2000
        r=f.GR<=2000
        for lab,flag in [('all',yes),('LSD1',l),('GR',r),('both',l&r),('LSD1_only',l&~r),('GR_only',~l&r),('neither',~l&~r)]:
            yield name+'_'+lab,fl&flag
def tests(f,tr,st,out):
    ans=[]
    for k,flags in masks(f):
        for n in [100,25,50,200]:
            fr=f[flags]
            if min((fr.stat>0).sum(),(fr.stat<0).sum())>=n:
                ans.append(summary(fr,tr,st,n,k))
    r=pd.DataFrame(ans)
    print(r[r.n.eq(100)][['analysis','universe','rank','mean_up','mean_down','mean_log2_difference','either_assignments','injury_stage_PX','surgery14_denervation','gc_Male_CORT','gc_Female_CORT']].round(3).to_string(index=False))
    r.to_csv(out/'strata.csv',index=False,float_format='%.9g')
