"""R12. Protein labels, detection and between-site differences in the contrast."""
import sys,hashlib
from pathlib import Path
import openpyxl
import pandas as pd
import numpy as np
from scipy.special import ndtri
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'context'))
from panels import save,getdata,FOCUS


def build(sbma,sun):
    L=list(openpyxl.load_workbook(sbma,data_only=True,read_only=True)['Fig2 B.D+Fig3'].values)
    rows=getdata(sbma,sun)
    for r in rows:
        for s,key in [('n','nih'),('u','ucl')]:
            a=L[r[key]-1]
            assert a[0]==r['name']
            for ix,tag in enumerate(['delta','se','t','p','q'],2):
                r[s+tag]=a[ix]
    t=pd.DataFrame(rows)
    t['K']=1-t.below_pct/100
    t['U']=t.detected_U/63
    t['N']=t.detected_N/30
    t['diffd']=t.ndelta-t.udelta
    t['difft']=t.nt-t.ut
    t['diffz']=t.diffd/np.sqrt(t.nse**2+t.use**2)
    t['total']=t.nt+t.ut
    t['delta_detection']=t.N-t.U
    t['npz']=ndtri((t.detected_N+.5)/31)
    t['upz']=ndtri((t.detected_U+.5)/64)
    t['kpz']=ndtri(t.K)
    t['npu']=t.npz-t.upz
    t['npk']=t.npz-t.kpz
    for s in 'nu':
        for z in ['delta','t']:t[s+z+'a']=t[s+z].abs()
    return t


def here(name):
    return Path(__file__).resolve().with_name(name)


def scan(a):
    result=[]
    for order in ['name','st3','oid','nih','ucl',['panel','dilution','name'],['panel','dilution','oid']]:
        b=a.sort_values(order)
        for col in ['U','K']:
            # Include narrow search first, then check every other offset.
            x,y=[(q.to_numpy()-q.mean())/q.std(ddof=0) for q in (b.N,b[col])]
            cc=np.fft.ifft(np.fft.fft(x)*np.conjugate(np.fft.fft(y))).real/len(b)
            assert max(abs(np.corrcoef(x,np.roll(y,i))[0,1]-cc[i]) for i in range(-80,81))<1e-12
            for width in [80,len(x)//2]:
                lags=range(-width,min(width+1,(len(x)+1)//2))
                best=max((cc[i],i)for i in lags if i!=0)
                result.append(dict(order=order if type(order)==str else '-'.join(order),other=col,
                    radius=width,aligned=cc[0],best_r=best[0],lag=best[1],n_ge=sum(cc[i]>=cc[0] for i in lags)))
    return result


def review(a):
    sets=[('all',a),('K_gt_999',a[a.K>.999]),('K_le_50',a[a.K<=.5]),('U_full',a[a.U==1])]
    metrics='U K nt ut ndelta udelta diffd difft diffz total nse use nta uta ndeltaa udeltaa cv_pct qc_fail_pct'.split()
    out=[]
    for name,t in sets:
        for pn,d in [('pooled',t)]+list(t.groupby('panel')):
            for m in ['pearson','spearman']:
                corr=d[['N','npu','npk','delta_detection']+metrics].corr(method=m)
                out.append(dict(subset=name,panel=pn,n=len(d),method=m,
                      **{'N_'+k:corr.at['N',k] for k in metrics},UK=corr.at['U','K'],
                      nse_use=corr.at['nse','use'],npu_diffz=corr.at['npu','diffz'],
                      npk_diffz=corr.at['npk','diffz'],delta_det_diffz=corr.at['delta_detection','diffz']))
    return out


if __name__=='__main__':
    a=build(*sys.argv[1:3])
    save(here('shifts.csv'),scan(a))
    save(here('relationships.csv'),review(a))
    zeros=a[(a.N==0)&(a.U==1)]
    assert len(zeros)==26 and sum((a.N==0)&(a.K>.999))==19
    print(zeros.groupby('panel').size(),sum(zeros.diffz>0),sum(zeros.diffz<=0))
