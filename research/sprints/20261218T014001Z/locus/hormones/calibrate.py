"""L12b/e/f/g. Multiplicity, denominator and measured sex-context checks."""
from trial import *


def hormone(a,out):
    rows=[]
    for nm in ['Testosterone','Estradiol','Prolactin']:
        d=a[3][[k+'_'+nm for k in ['estimate','se','adj.p.value','n']]].dropna()
        x,y,q,n=d.to_numpy(dtype=float).T
        assert set(n)=={40}
        fits=[]
        for df in range(5,81):
            p=2*stats.t.sf(abs(x/y),df)
            z=stats.false_discovery_control(p)
            fits.append((max(abs(z-q)),df,sum(z<.05)))
        gap,df,total=min(fits)
        assert gap<2e-14
        print(nm,df,total,gap)
        rows.append(dict(hormone=nm,assays=len(d),stated_n=40,implied_df=df,
            maximum_discrepancy=gap,next_best=sorted(fits)[1][0],discoveries=total))
    pd.DataFrame(rows).to_csv(Path(out)/'dfs.csv',index=False,float_format='%.8g')
    d=a[2]
    pred=(d.estimate_SPIRO_REACH*9+d.estimate_SPIRO_DONT*11)/20
    diff=a[1].estimate_SPIRO-pred
    print('SPIRO different',sum(abs(diff)>1e-6),'median',abs(diff).median())
    print(diff.loc[KEY[:4]])


def controls(a,sbma,sun,out):
    t,checks=select(a,sbma,sun)
    rows=[]
    v=setup(sbma,sun).set_index('name')
    s=openpyxl.load_workbook(sun,read_only=True,data_only=True)
    u={r[0].split(':')[2]:(i,r[5],r[7])for i,r in enumerate(s['ST5'].values,1)
        if isinstance(r[0],str) and ':OID' in r[0]}
    v['beta']=[u.get(x,(0,np.nan,0))[1]for x in v.oid]
    v['logP']=[u.get(x,(0,np.nan,0))[2]for x in v.oid]
    for lab,m in [('40',v.ncr.notna()),('others',v.ncr.isna()),
                  ('positive_37',(v.ncr.notna())&(v.nt>0)),('opposite',(v.nq<.05)&(v.uq<.05)&(v.nt*v.ut<0))]:
        z=v[m]
        rows.append(dict(group=lab,n=len(z),covered=z.beta.count(),male_pos=sum(z.beta>0),
            positive_p5=sum((z.beta>0)&(z.logP>5)),positive_p23=sum((z.beta>0)&(z.logP>23)),
            negative_p5=sum((z.beta<0)&(z.logP>5)),median=z.beta.median()))
    print(rows)
    pd.DataFrame(rows).to_csv(Path(out)/'sex.csv',index=False,float_format='%.8g')
    rows=[]
    bg=t[~t.panel40]
    for key in TRIO+['EDA2R','PHOSPHO1','SPINT3','INSL3']:
        p=t.loc[key]
        for how in ['male','male_age_bmi','male_age_bmi_panel']:
            keys=['male'] if how=='male' else ['male','age','bmi']
            for count in [30,100]:
                oth=bg[bg.index!=key]
                if how.endswith('panel'):oth=oth[oth.panel==p.panel]
                score=(((oth[keys]-p[keys].astype(float))/bg[keys].std())**2).sum(axis=1)
                neigh=oth.loc[score.nsmallest(count).index]
                for arm in ['CPA','SPIRO']:
                    est=neigh['estimate_'+arm]
                    y=p['estimate_'+arm]
                    rows.append(dict(name=key,arm=arm,metric=how,k=len(est),positive=sum(est>0),
                         as_low=sum(est<=y),as_high=sum(est>=y),median=est.median(),
                         sex_beta_min=neigh.male.min(),sex_beta_max=neigh.male.max()))
    pd.DataFrame(rows).to_csv(Path(out)/'neighbors.csv',index=False,float_format='%.7g')


if __name__=='__main__':
    path,sbma,sun,out=sys.argv[1:]
    a=readtrial(path)
    hormone(a,out)
    controls(a,sbma,sun,out)
