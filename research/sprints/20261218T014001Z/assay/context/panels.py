"""R10. Match by Olink target, use aggregate data only."""
from collections import Counter
from pathlib import Path
import hashlib,sys
import numpy as np
import openpyxl
from test import save

FOCUS='RGMA ART3 MSTN EDA2R HSPB6'.split()
EXPECTED=('d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703',
          'e174964b81e0d16f84e485593d4b349e9c24790f60983724d4f9f37681938cc7')


def getdata(jci,sun):
    for f,sha in zip((jci,sun),EXPECTED):
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==sha
    a=list(openpyxl.load_workbook(sun,read_only=True,data_only=True)['ST3'].values)[3:]
    t=list(openpyxl.load_workbook(jci,read_only=True,data_only=True)['Fig2 B.D+Fig3'].values)[2:]
    us={s:{r[0]:(i,r) for i,r in enumerate(t,3) if r[1]==s} for s in ['NIH','UCL']}
    names=set(us['NIH'])&set(us['UCL'])
    assert len(names)==2923
    assert [sum(r[10]<k for r in a) for k in [.05,.10,.30]]==[1894,1981,2154]
    assert round(np.median([r[11] for r in a]),3)==6.673
    count=Counter(r[2] for r in a)
    assert names-set(count)=={'TNFSF9','TOM1L2'} and set(count)-names=={'ARHGAP25','SMAD1'}
    assert sorted(k for k in count if count[k]>1)=='CXCL8 IDO1 IL6 LMOD1 SCRIB TNF'.split()
    out=[]
    for idx,r in enumerate(a,4):
        target=r[2]
        if count[target]!=1 or target not in names or target=='GLIPR1':continue
        i,n=us['NIH'][target]
        j,u=us['UCL'][target]
        x=int(round(30*n[7]/100))
        y=int(round(63*u[7]/100))
        assert abs(n[7]-x*100/30)<1e-9 and abs(u[7]-y*100/63)<1e-9
        out.append(dict(name=target,st3=idx,oid=r[1],panel=r[3],dilution=r[9],
                        below_pct=r[10]*100,cv_pct=r[11],qc_fail_pct=r[12]*100,
                        nih=i,ucl=j,detected_N=x,detected_U=y,
                        d=10*y-21*x,weak=abs(u[4])<1 and abs(n[4])<1,
                        sign_n=np.sign(n[2]),sign_u=np.sign(u[2])))
    assert len(out)==2914
    return out


def stat(rows,label):
    d=np.array([r['d']for r in rows])
    n=np.array([r['detected_N']for r in rows])
    u=np.array([r['detected_U']for r in rows])
    z=np.array([r['below_pct']for r in rows])
    return dict(group=label,targets=len(rows),mean_nih_pct=n.mean()*100/30,
                mean_ucl_pct=u.mean()*100/63,mean_ukb_pct=100-z.mean(),
                mean_u_minus_n_pp=d.mean()/6.3,median_pp=np.median(d)/6.3,
                abs_mean_pp=np.mean(abs(d))/6.3,
                pos30=sum(d>=189),neg30=sum(d<=-189),pos40=sum(d>=252),neg40=sum(d<=-252),
                pos_full=sum((u==63)&(n<=16)),neg_full=sum((n==30)&(u<=33)),
                nih_closer=sum(abs(n*100/30+z-100)+1e-9<abs(u*100/63+z-100)),
                ucl_closer=sum(abs(u*100/63+z-100)+1e-9<abs(n*100/30+z-100)))


def calc(rows):
    focal=sorted([r for r in rows if r['name']in FOCUS],key=lambda r:FOCUS.index(r['name']))
    assert len(focal)==5
    save('focal.csv',focal)
    def cut(what,f):return stat([r for r in rows if f(r)],what)
    results=[stat(rows,'all'),cut('weak',lambda r:r['weak']),
             cut('UKB_below_lt_1pct',lambda r:r['below_pct']<1),
             cut('UKB_below_lt_1pct_weak',lambda r:r['below_pct']<1 and r['weak'])]
    for key in ['panel','dilution']:
        for val in sorted({r[key]for r in rows}):
            results.append(cut(val,lambda r:r[key]==val))
    for s in [-1,1]:
        results.append(cut('both_'+str(s),lambda r:r['sign_n']==s and r['sign_u']==s))
    save('panels.csv',results)
    blocks=[]
    for panel,dilution in sorted({(r['panel'],r['dilution'])for r in rows}):
        blocks.append(cut(panel+' '+dilution,lambda r:r['panel']==panel and r['dilution']==dilution))
    save('blocks.csv',blocks)
    for z in results:print(*(round(x,3) if isinstance(x,float) else x for x in z.values()))
    for name,subset in [('u_full',lambda r:r['detected_U']==63 and r['detected_N']<=16),
                        ('n_full',lambda r:r['detected_N']==30 and r['detected_U']<=33)]:
        ls=[r for r in rows if subset(r)]
        print(name,len(ls),Counter(r['panel']for r in ls),[r['name']for r in ls][:40])


if __name__=='__main__':calc(getdata(*sys.argv[1:3]))
