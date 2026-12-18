"""R15e–f/R16a. Compare patterns in external data. Descriptive, no inferred exposures."""
from blood import *
from scipy.linalg import lstsq
BASE=['base','add_cells','add_season','add_bmi','add_fast']
Y=['ndelta','udelta','diffd','diffz']


def prep(sbma,sun,hem,d):
    t=gather(sbma,sun,hem,d)
    u=list(load(sun)['ST25'].values)[3:]
    j=[]
    for i,r in enumerate(u,4):
        if not r[0]:continue
        for k in range(2,9,2):
            if r[k]!=None:
                assert abs(r[k]-r[1]-r[k+1])<1.01e-7
        j.append(dict(oid=r[0].split(':')[2],st25=i,**dict(zip(BASE,[r[k]for k in [1,3,5,7,9]]))))
    a=pd.DataFrame(j)
    assert a.oid.is_unique
    g=t.merge(a,how='left',on='oid')
    assert len(g)==len(t)
    for k in ['platelet','cyto','mem','room24','thaw11','vortex']:
        g[k+'_list']=g[k].notna().astype(int)
    return g


def corr(g,label,f,controls=[],use_panel=True):
    v=g.dropna(subset=Y+[f]+controls)
    d=dict(group=label,var=f,conditioning=' '.join((['panel','dilution']if use_panel else [])+controls),n=len(v))
    if len(v)<10 or v[f].nunique()<2:return d
    x=v[[f]+Y+controls].to_numpy(dtype=float)
    a=rankdata(x,axis=0)
    z=np.c_[np.ones(len(a)),a[:,len(Y)+1:]]
    if use_panel:
        z=np.c_[z,pd.get_dummies(v[['panel','dilution']],drop_first=True,dtype=float).to_numpy()]
    e=a[:,:len(Y)+1]
    resid=e-z @ lstsq(z,e)[0]
    if np.linalg.norm(resid[:,0])<1e-6:return d
    return dict(**d,**dict(zip(Y,np.corrcoef(resid.T)[0,1:])))


def partial(t):
    rows=[]
    full=['soma','soma_ft','room24_list','platelet_list','mem_list','cyto_list']+BASE+['K','cv_pct']
    for group,v in [('all',t),('new',t[t.new]),('orig',t[~t.new])]:
        exo=full+(['hem','freeze'] if group=='orig' else [])
        direct=exo+['room24','cyto','platelet','mem']
        for k in direct:
            rows += [corr(v,group,k,[],False),corr(v,group,k)]
            if group=='orig' and k!='hem':
                rows.append(corr(v,group,k,['hem']))
            if k in exo:
                rows.append(corr(v,group,k,[y for y in exo if y!=k]))
        for k in ['room24','cold24','cold72']:
            controls=[x for x in exo if x!='room24_list']
            rows.append(corr(v,group,k,controls))
        for k in ['cyto','platelet','mem']:
            controls=[x for x in exo if x!=k+'_list']
            rows.append(corr(v,group,k,controls))
        panels=['hem','freeze'] if group=='orig' else []
        for f in panels+['soma','soma_ft','add_cells','room24_list']:
            for p,w in v.groupby('panel'):
                rows.append(corr(w,p,f,[],False))
    save('partial',rows)
    return pd.DataFrame(rows)


def ranks(t):
    rows=[]
    for label,v in [('all',t),('orig',t[~t.new]),('new',t[t.new])]:
        for col in (['hem','freeze'] if label=='orig'else [])+['soma','soma_ft']+BASE:
            a=v.dropna(subset=[col])
            for key,A in [('reference',a),('high',a.nlargest(100,col)),('low',a.nsmallest(100,col)),
                          ('zero',a.loc[a[col].abs().sort_values().head(100).index])]:
                r=summary(A,label+'_'+col+'_'+key)
                rows.append(dict(var=col,subset=label,k=key,median=A[col].median(),
                             **{x:r[x]for x in ['n','n_plus','u_minus','both','reverse','larger',
                             'n_median','u_median','gap','joint_opposite','joint_same']}))
    save('extremes',rows)
    return pd.DataFrame(rows)


def overlaps(t):
    # Evaluate co-selection with independent cell profiles and both on and off S5.
    a=t[~t.new].copy()
    a['h_bin']=pd.qcut(a.hem,5,labels=False)
    rows=[]
    def add(v,g):
        for x,w in v.groupby(['room24_list','cyto_list','platelet_list']):
            s=summary(w,g)
            rows.append(dict(listed=x[0],cyto=x[1],platelets=x[2],
                 **{k:s[k] for k in ['group','n','n_plus','u_minus','both','reverse','larger',
                                     'n_median','u_median','gap']}))
    add(a,'orig')
    add(t[t.new],'new')
    for i,v in a.groupby('h_bin'):
        add(v,'H'+str(i+1))
    save('intersections',rows)
    rows=[]
    for g,v in [('orig',a),('new',t[t.new])]+[('H'+str(i+1),v)for i,v in a.groupby('h_bin')]:
        for c in ['room24_list','cyto_list','mem_list','platelet_list']:
            for y,w in v.groupby(c):
                s=summary(w,g)
                rows.append(dict(profile=c,present=y,**{k:s[k]for k in
                 ['group','n','n_plus','u_minus','both','reverse','larger','n_median','u_median','gap']}))
    save('within',rows)
    return pd.DataFrame(rows)


def markers(t):
    u=t.copy()
    for k in BASE+['soma_ft','hem','freeze']:
        u[k+'_rank']=u[k].rank(ascending=False)
    v=u[u.rep|u.discord]
    save('sources_of_variation',v[['name','oid','st25','new','rep','discord']+BASE+[k+'_rank'for k in BASE+['soma_ft','hem','freeze']]])


if __name__=='__main__':
    t=prep(*sys.argv[1:5])
    print('ST25 data',len(t),t[BASE].count().to_list())
    markers(t)
    x=ranks(t)
    print(x[(x['var'].isin(['freeze','soma_ft','add_cells']))&(x.k.isin(['high','zero']))].round(3).to_string(index=False))
    y=partial(t)
    z=overlaps(t)
    print(y[(y.group=='orig')&(y.conditioning.str.len()>40)][['var','n','ndelta','udelta','diffd']].round(3).to_string(index=False))
