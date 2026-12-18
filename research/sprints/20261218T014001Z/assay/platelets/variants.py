"""R17. Compare published pQTL summaries, conditional on discovery inclusion."""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import spearmanr,rankdata
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'diagnostics'))
from offsets import build
A='rs1354034'
Z='rs6993770'
CUT=-np.log10(1.7e-11)


def save(name,x):
    pd.DataFrame(x).to_csv(HERE/(name+'.csv'),index=False,float_format='%.9g')


def data(d,s):
    t=build(d,s)
    t['new']=t.panel.str.endswith('_II')
    t['opposite']=(t.ndelta*t.udelta<0)
    t['both']=(t.ndelta>0)&(t.udelta<0)
    t['sig']=(t.nq<.05)&(t.uq<.05)
    t['rep']=t.sig&(t.N>.5)&(t.U>.5)
    t['Nonly']=(t.nq<.05)&(t.uq>=.05)
    t['Uonly']=(t.nq>=.05)&(t.uq<.05)
    wb=openpyxl.load_workbook(s,data_only=True,read_only=True)
    c=pd.DataFrame([dict(oid=r[0].split(':')[2],cells=r[3],base=r[1],st25=j)
                   for j,r in enumerate(list(wb['ST25'].values)[3:],4)if r[0]])
    t=t.merge(c,on='oid',how='left',validate='1:1')
    disc=pd.DataFrame([dict(st9=i,id=r[0],oid=r[7].split(':')[2],rs=r[10],dis=r[12],p=r[14],
                       rep_b=r[16],rep_p=r[18],ct=r[19],gene=r[21],chr=r[1])
        for i,r in enumerate(list(wb['ST9'].values)[5:],6)if r[0]])
    adj=pd.DataFrame([dict(st24=i,id=r[2],oid=r[0].split(':')[2],ds=r[9],p2=r[11],
                      after=r[12],ase=r[13],pa=r[14],bmi=r[15],season=r[18])
        for i,r in enumerate(list(wb['ST24'].values)[5:],6)if r[0] and r[2]])
    print('discovery, adjusted files',len(disc),len(adj))
    p=disc.merge(adj,on=['id','oid'],how='outer',validate='1:1',indicator=True)
    print(p._merge.value_counts().to_dict(),'max diff',abs(p.dis-p.ds).max(),abs(p.p-p.p2).max())
    p['ea']=p.id.str.split(':').str[3]
    print(p[p.rs.isin([A,Z])].groupby(['rs','ea','ct']).size().to_dict())
    print('matched source',len(t),t.cells.count())
    return t,p


def measure(t,tag):
    r=dict(group=tag,n=len(t))
    if len(t)==0:return r
    r.update(npos=sum(t.ndelta>0),uneg=sum(t.udelta<0),both=sum(t.both),rev=sum(t.opposite&~t.both),
             gap_pos=sum(t.diffd>0),med_n=t.ndelta.median(),med_u=t.udelta.median(),gap=t.diffd.median(),
             med_cells=t.cells.median(),over10=sum(t.cells>.10),same40=sum(t.rep&~t.opposite),
             disc6=sum(t.rep&t.opposite),same43=sum(t.sig&~t.opposite),disc8=sum(t.sig&t.opposite),
             Nonly=sum(t.Nonly),Uonly=sum(t.Uonly),no_hit=sum(~(t.Nonly|t.Uonly|t.sig)))
    if 'dis'in t:
        r.update(ea=t.ea.iloc[0],median_beta=t.dis.median(),pos_beta=sum(t.dis>0),
                 median_after=t.after.median(),retained=sum(t.pa>CUT),nom_loss=sum(t.pa< -np.log10(.05)))
        for k in ['dis','after','rep_b','atten','bmi','season','cells']:
            v=t.dropna(subset=[k])
            if len(v)>=10 and v[k].nunique()>2:
                for y in ['diffd','ndelta','udelta','diffz']:
                    r[k+'_'+y]=spearmanr(v[k],v[y]).statistic
    return r


def results(t,p):
    rslist=[rs for rs,n in Counter(p.rs.dropna()).most_common()if rs.startswith('rs')and n>=50]
    rows=[]
    shr=[]
    for rs in rslist:
        u=p[p.rs==rs]
        assert not u.oid.duplicated().any() and u.ea.nunique()==1
        v=t.merge(u,on='oid',how='inner',validate='1:1')
        v['atten']=v.dis-v.after
        a=measure(v,rs)
        a.update(total=len(u),cis=sum(u.ct=='cis'),on_adjust=sum(u.pa>CUT),
                 nonsig=sum(u.pa< -np.log10(.05)),variant=u.id.iloc[0],
                 annotation=' '.join(sorted(set(u.gene.dropna().astype(str))))[:100])
        rows.append(a)
        if rs in [A,Z]:
            for g,ix in [('all',np.ones(len(v),dtype=bool)),('trans',v.ct=='trans'),
                     ('lost',v.pa<=CUT),('remain',v.pa>CUT),('nom_loss',v.pa< -np.log10(.05)),
                     ('up',v.dis>0),('down',v.dis<0),('new',v.new),('orig',~v.new),
                     ('no_hit',~(v.Nonly|v.Uonly|v.sig)),('cell_high',v.cells>.10),('cell_low',v.cells<=.10)]:
                shr.append(measure(v[ix],rs+'_'+g))
    save('sentinels',rows)
    save('subsets',shr)
    for k in [A,Z]:t[k]=t.oid.isin(p.loc[p.rs==k,'oid'])
    joint=[]
    for label,v in [('all',t),('new',t[t.new]),('original',t[~t.new]),('cell10',t[t.cells>.10]),
                    ('no_hit',t[~(t.Nonly|t.Uonly|t.sig)])]:
        for (a,z),y in v.groupby([A,Z]):
            joint.append(measure(y,label+'_A'+str(int(a))+'_Z'+str(int(z))))
    save('joint',joint)
    foc=t[t.sig][['name','oid','nih','ucl','rep','opposite','cells','st25']]
    for rs in [A,Z]:
        w=p[p.rs==rs][['oid','st9','st24','ea','dis','rep_b','after','pa']]
        foc=foc.merge(w.rename(columns={k:rs+'_'+k for k in w if k!='oid'}),how='left',on='oid')
    save('joint_hits',foc)
    print(pd.DataFrame(rows)[['group','total','n','annotation','on_adjust','both','gap','disc6','same40','dis_diffd']].head(8).round(3).to_string(index=False))
    print(pd.DataFrame(shr)[['group','n','both','gap_pos','gap','dis_diffd','rep_b_diffd']].round(3).head(7).to_string(index=False))


if __name__=='__main__':
    results(*data(*sys.argv[1:3]))
