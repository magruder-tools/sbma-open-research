"""R15. Match the aggregate external experiments to the two SBMA summary columns."""
from pathlib import Path
import hashlib,sys,re,warnings
from collections import Counter
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import spearmanr
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'diagnostics'))
from offsets import build
from handling import stress
HASH={
 'candia5':'915974de74e4cad6963ddcfb483ae0eb9fdea6a11e9fef53b2c87b0cdde5499f',
 '13383461_18':'56cded2b599b8a2ab1b5e922b5178a1a918e6917eb4cf6a33f25b9793abb7721',
 '13383461_20':'ff534e9d5626b9a16674036a974121089c1e339f9e1b42ef90094279d1eae8b5',
 '13383461_24':'553f56475eca8ddd6f758543b125fb8058c074e4e5bd4fc7bdd69ed6b1ab4059',
 '12992542_2':'493ff83fe67f8b85cf78afcd7bfe8a700984a5b6b906df8f29aa539b5d40aba8',
 '8196183_2':'4f0b7f16389acdf94b08daaa101852a90cabb0aa11fedfa8d8008bff17f46ed9',
 '6835559_3':'aa0594e09d87aa71c08816bc33f748d1a33cc0f8fe56303122c092eee8ac1d12'}


def book(d,name):
    path=Path(d)/(name+'.xlsx')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH[name]
    return openpyxl.load_workbook(path,read_only=True,data_only=True)


def load(x):
    return openpyxl.load_workbook(x,read_only=True,data_only=True)


def save(name,rows):
    pd.DataFrame(rows).to_csv(HERE/(name+'.csv'),index=False,float_format='%.10g')


def baseline(sbma,sun,hem,d):
    a=build(sbma,sun)
    T=list(load(sun)['ST3'].values)
    a['gene']=[T[i-1][4]for i in a.st3]
    a['protein']=[T[i-1][5]for i in a.st3]
    a['eligible']=a.protein.str.fullmatch('[A-Z0-9]{6}|[A-Z0-9]{10}',na=False)&~a.protein.duplicated(False)
    a=a.merge(stress(hem),how='left',on='oid')
    H=[r for r in list(load(hem).worksheets[0].values)[2:]if r[1]]
    names={r[3]for r in H}
    proteins={x for r in H for x in re.findall('[A-Z0-9]{6,10}',str(r[2]))}
    a['ii']=a.panel.str.endswith('_II')
    a['new']=a.ii&a.hem.isna()&~a.name.isin(names)&~a.gene.isin(names)&~a.protein.isin(proteins)
    V=list(book(d,'candia5').worksheets[0].values)
    z=pd.DataFrame([dict(protein=r[5],seq=r[1],soma=r[11],soma_ft=r[13],alias=r[7],red=r[9]=='Y',i=i)
                    for i,r in enumerate(V[2:],3) if r[1]])
    z['alias_seen']=z.alias.isin(names)
    z=z.groupby('protein').agg(soma=('soma','median'),soma_ft=('soma_ft','median'),aps=('seq','size'),
                                red=('red','max'),ix=('i','min'),alias_seen=('alias_seen','max')).reset_index()
    a=a.merge(z,how='left',on='protein')
    assert len(a)==2914
    a['new']=a.new&~a.alias_seen.eq(True)
    a['single']=a.aps==1
    a['rep']=(a.nq<.05)&(a.uq<.05)&(a.N>.5)&(a.U>.5)
    a['discord']=(a.nq<.05)&(a.uq<.05)&(a.sign_n!=a.sign_u)
    return a


def summary(a,g):
    row=dict(group=g,n=len(a))
    if len(a):
        row.update(n_plus=sum(a.ndelta>0),u_minus=sum(a.udelta<0),
                both=sum((a.ndelta>0)&(a.udelta<0)),reverse=sum((a.ndelta<0)&(a.udelta>0)),
                larger=sum(a.diffd>0),n_median=a.ndelta.median(),u_median=a.udelta.median(),
                gap=a.diffd.median(),both_prop=np.mean((a.ndelta>0)&(a.udelta<0)),
                larger_prop=np.mean(a.diffd>0),joint_opposite=sum(a.discord&a.rep),
                joint_same=sum(a.rep&~a.discord))
    for key in ['hem','soma','soma_ft','cyto','mem','platelet','room24']:
        if key not in a:continue
        x=a.dropna(subset=[key])
        row[key+'_n']=len(x)
        if not len(x):continue
        row[key+'_med']=x[key].median()
        if len(x)<10 or x[key].nunique()<=1:continue
        for c in ['ndelta','udelta','diffd']:
            row[key+'_'+c]=spearmanr(x[key],x[c]).statistic
    return row


def ordered(a,g):
    rows=[summary(a,g)]
    for label,ordered in [('high',a.sort_values('soma',ascending=False)),
                          ('zero',a.sort_values('soma',key=lambda s:s.abs())),
                          ('low',a.sort_values('soma'))]:
        for k in [25,100,200]:
            if len(a)>k:
                assert abs(ordered.iloc[k-1].soma)!=abs(ordered.iloc[k].soma)
                rows.append(summary(ordered.head(k),g+'_'+label+'_'+str(k)))
    return rows


def candia(a):
    t=a[a.eligible&a.soma.notna()]
    g=t[t.new]
    rows=ordered(g,'new')+ordered(g[g.single],'single')+ordered(t[~t.new],'seen')+ordered(t,'all')
    for k,h in g.groupby('panel'):rows+=ordered(h,k)
    save('holdout',rows)
    u=pd.DataFrame(rows)
    print(u.iloc[:11][['group','n','both','reverse','larger','gap','soma_diffd']].round(4).to_string(index=False))
    print('total II, excluded names, eligible, soma',a.ii.sum(),(a.ii&~a.new).sum(),(a.new&a.eligible).sum(),len(g))
    print('discordant names')
    print(a[a.discord][['name','protein','eligible','new','soma','ix','red','aps']].to_string(index=False))


if __name__=='__main__':
    candia(baseline(*sys.argv[1:5]))
