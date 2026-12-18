"""H03. Conditional survey contrasts and SHBG calibration, no individual output."""
import sys,io,hashlib,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from community import dataset,cycle,calibrate,cluster_design,influence,se
link='https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BIOPRO_L.xpt'
def free(total,shbg,alb=43,mass=69000.,ka=36000.,ks=1.0):
    # All testosterone and SHBG in nmol/L. Albumin in g/L. ks in (nmol/L)^-1.
    N=1+ka*alb/mass
    B=N+ks*(shbg-total)
    F=2*total/(B+np.sqrt(B*B+4*N*ks*total))
    err=N*F+ks*shbg*F/(1+ks*F)-total
    assert np.nanmax(abs(err))<1e-9
    return F
def data(folder):
    d=dataset(folder)
    v=cycle('L',folder,keep_index=True)
    name=link.split('/')[-1]
    if folder:b=(Path(folder)/name).read_bytes()
    else:
        with urllib.request.urlopen(link,timeout=90) as f:b=f.read()
    assert hashlib.sha256(b).hexdigest()=='912b345aad6b71d53a3bc299a7f3bb0d5530e9fa5b6e76d2d00103979861a476'
    comp=pd.read_sas(io.BytesIO(b),format='xport').set_index('SEQN',verify_integrity=True)
    assert comp.LBDSALSI.count()==6366 and (comp.LBDSALSI-10*comp.LBXSAL).abs().max()<1e-8
    assert v.index.is_unique and d.index.equals(v.reset_index(drop=True).index)
    assert np.allclose(v.LBXTST,d.LBXTST,equal_nan=True)
    d['albumin']=v.join(comp[['LBDSALSI']],validate='1:1').LBDSALSI.to_numpy()
    d['S']=d.LBXSHBG
    d['FT']=free(d.Tnm,d.S,d.albumin)
    d['fixed']=free(d.Tnm,d.S)
    d['altmass']=free(d.Tnm,d.S,d.albumin,66500.)
    d['FAI']=100*d.Tnm/d.S
    d['free_product']=d.FT*d.LH
    d['fixed_product']=d.fixed*d.LH
    d['rate138']=d.ASI.gt(138)
    d['both_high']=d.Tnm.gt(29)&d.LH.gt(8)
    d['s_high']=d.S.gt(76.7)
    d['highLH']=d.LH.gt(8.6)
    d['highT']=d.Tnm.gt(7.40*3.47)
    d['complete']=d.paired&d.S.notna()&d.albumin.notna()
    return d
def settings(d):
    group=d.M&d.complete
    yield 'all',group
    yield 'age32_79',d.complete&d.age.between(32,79)&d.RIAGENDR.eq(1)
    yield 'age32_top80',d.complete&d.age.ge(32)&d.RIAGENDR.eq(1)
    yield 'no_rx',group&d.RXQ033.eq(2)
    yield 'fast8',group&d.fast.ge(8)&d.PHDSESN.eq(0)
    yield 'no_cancer_diabetes',group&d.MCQ220.eq(2)&d.DIQ010.eq(2)
    yield 'reported_S_range',group&d.S.between(23.32,97.4)
    yield 'reported_T_range',group&d.Tnm.between(2.41*3.47,10.5*3.47)
    yield 'BMI',group&d.bmi.notna()
def measures():
    return ['age','bmi','S','Tnm','LH','ASI','rate138','FT','fixed','altmass',
            'free_product','fixed_product','FAI','s_high','highLH','highT','both_high','albumin']
def moment(x,u,v):
    e=(x-u)/v
    return np.column_stack([e,e*e-1])
def run(d):
    ids,G=cluster_design(d)
    k=sum(map(len,G))
    for tag,ok in settings(d):
        q=d.loc[ok]
        selected=ids[ok.to_numpy()]
        df=sum(max(np.isin(g,selected).sum()-1,0) for g in G)
        h=t.ppf(.975,df)
        w=q.w.to_numpy()
        x=moment(q.age.to_numpy(),55.7,11.9)
        if tag=='BMI':x=np.column_stack([x,moment(q.bmi.to_numpy(),28.,5.)])
        s=moment(q.S.to_numpy(),60.28,21.1)
        base={}
        for model,M in [('age',x),('age_S',np.column_stack([x,s]))]:
            with np.errstate(divide='raise',over='raise',invalid='raise'):
                p=calibrate(w,M,tol=1e-8)
            assert max(abs(p @ M))<1e-7
            ne=1/(p @ p);largest=max(p)
            for name in measures():
                v=q[name].to_numpy().astype(float)
                if not np.isfinite(v).all():continue
                if name in ['both_high','s_high','highT'] and (v>0).sum()<10:continue
                m=v @ p
                sd=np.sqrt(p @ (v-m)**2)
                V=np.bincount(selected,weights=influence(v,p,M),minlength=k)
                e=se(V,G)
                row=dict(group=tag,model=model,measure=name,n=len(q),n_eff=ne,max_weight=largest,
                         df=df,mean=m,sd=sd,se=e,lo=m-h*e,hi=m+h*e)
                if model=='age':
                    base[name]=m,V
                else:
                    u,R=base[name]
                    j=se(V-R,G)
                    row.update(change=m-u,change_se=j,change_lo=m-u-h*j,change_hi=m-u+h*j)
                    if name=='Tnm':row.update(share_of_point_gap=(m-u)/(5.59*3.47-u))
                yield row
def elasticities(d):
    ids,G=cluster_design(d)
    for tag,use in [('main',d.M&d.complete),('no_rx',d.M&d.complete&d.RXQ033.eq(2))]:
        for model in ('crude','age','age_bmi_session'):
            ok=use.copy()
            if model=='age_bmi_session':ok&=d.bmi.notna()&d.PHDSESN.notna()
            q=d[ok];w=q.w.to_numpy();psu=ids[ok.to_numpy()]
            df=sum(max(np.isin(g,psu).sum()-1,0) for g in G)
            h=t.ppf(.975,df)
            z=[np.ones(len(q)),np.log2(q.S)]
            if model!='crude':z.extend([(q.age-55.7)/12,((q.age-55.7)/12)**2])
            if model=='age_bmi_session':z.extend([(q.bmi-28)/5,((q.bmi-28)/5)**2,q.PHDSESN])
            X=np.column_stack(z)
            A=np.linalg.inv((X.T*w) @ X)
            out={}
            for name in ['Tnm','LH','ASI','FT','free_product','fixed','fixed_product','FAI','LBXFSH']:
                y=np.log(q[name].to_numpy())
                assert np.isfinite(y).all()
                b=A @ (X.T @ (w*y))
                V=((A[1] @ X.T)*w)*(y-X @ b)
                v=np.bincount(psu,weights=V,minlength=sum(map(len,G)))
                assert abs(v.sum())<1e-8
                out[name]=(b[1],v)
            for name,T in [('ASI','Tnm'),('free_product','FT'),('fixed_product','fixed')]:
                assert abs(out[name][0]-out[T][0]-out['LH'][0])<1e-8
            out['total_vs_free']=(out['ASI'][0]-out['free_product'][0],out['ASI'][1]-out['free_product'][1])
            for name,(b,v) in out.items():
                s=se(v,G)
                yield dict(group=tag,model=model,n=len(q),measure=name,df=df,
                     beta=b,se=s,per_doubling=np.exp(b),low=np.exp(b-h*s),high=np.exp(b+h*s))
def main(folder=None):
    d=data(folder)
    for name,fn in [('profiles',run),('association',elasticities)]:
        frame=pd.DataFrame(list(fn(d)))
        frame.to_csv(root/(name+'.csv'),index=False,float_format='%.9g')
        if name=='profiles':
            print(frame.loc[frame.group.eq('all')&frame.model.eq('age_S'),['measure','n','n_eff','max_weight','mean','se','change','change_lo','change_hi']].round(4).to_string(index=False))
        else:print(frame.loc[frame.group.eq('main')&frame.model.eq('age_bmi_session'),['measure','per_doubling','low','high']].round(4))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else None)
