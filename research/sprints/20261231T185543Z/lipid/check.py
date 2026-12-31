"""Aggregate only. python check.py <folder containing source PDFs> [output directory]"""
from pathlib import Path
import sys,csv
from itertools import product
import numpy as np
from scipy.stats import rankdata
from read_panels import extract,HERE
from align import both,layouts

def table(dest,name,rows):
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:f'{v:.7g}' if isinstance(v,(float,np.floating)) else v for k,v in row.items()})

def residual(z,adjust):
    design=np.column_stack((np.ones(len(z)),*adjust))
    return z-design @ np.linalg.lstsq(design,z,rcond=None)[0]

def r(u,v,*adjust):
    z=residual(np.column_stack((u,v)),adjust)
    return (z[:,0] @ z[:,1])/np.prod(np.linalg.norm(z,axis=0))

def describe(label,u,v,*adj):
    value=r(u,v,*adj)
    without=[r(*(np.delete(x,i) for x in (u,v,*adj))) for i in range(len(u))]
    ranked=r(*(rankdata(x) for x in (u,v,*adj)))
    # Conventional Fisher illustration only. Does not include selection or image error.
    lo,hi=np.tanh(np.arctanh(value)+np.array([-1.,1.])*1.96/np.sqrt(len(u)-len(adj)-3))
    return dict(contrast=label,n=len(u),controls=len(adj),pearson=value,rank=ranked,
                omit_one_low=min(without),omit_one_high=max(without),fisher_low=lo,fisher_high=hi)

def outer(u,v,err):
    # Perturb any measured u coordinate by up to err, hold y fixed.
    # |<x+e,y> - <x,y>| <= err * ||center(y)||_1
    # the centered norm of x can change by at most sqrt(n) * err
    x=u-u.mean(); y=v-v.mean()
    z=err*np.linalg.norm(y,ord=1)
    t=np.sqrt(len(u))*err
    assert np.linalg.norm(x)>t
    extremes=[(x @ y+i*z)/((np.linalg.norm(x)+j*t)*np.linalg.norm(y)) for i,j in product([-1,1],repeat=2)]
    return max(-1.,min(extremes)),min(1.,max(extremes))

def check(folder,out):
    panels=extract(folder)
    rows=[]
    for label,published,p in zip(['S3C_left','S3C_right','5C_left','5C_right'],[-.098,.055,.347,.572],panels):
        slow=p[p[:,2]<0,1]; fast=p[p[:,2]>0,1]
        est=r(*p[:,:2].T)
        assert abs(est-published)<.004
        rows.append(dict(panel=label,n=len(p),printed_r=published,figure_r=est,sd_x=p[:,0].std(ddof=1),
                        slow_n=len(slow),slow_mean=slow.mean(),slow_sd=slow.std(ddof=1),
                        fast_n=len(fast),fast_mean=fast.mean(),fast_sd=fast.std(ddof=1)))
    table(out,'panels',rows)
    z,=both(panels,5)
    a,b,c,d,x,y,g=z.T
    assert len(x)==19 and (g>0).sum()==7
    v=y-x
    # For one layout, check whether covariance algebra and the direct calculation agree.
    ca,cb,cc,cd=[np.cov(u,t)[0,1] for u,t in [(a,x),(b,x),(c,y),(d,y)]]
    rows=[]
    for key,u,num in [('starting_S1P',a,cc-cd-ca),('S1P_change',d,cd-cb+ca)]:
        approx=num/(u.std(ddof=1)*v.std(ddof=1))
        assert abs(approx-r(u,v))<.005
        rows.append(dict(predictor=key,n=len(x),FVC_mean_change=v.mean(),FVC_sd_change=v.std(ddof=1),A=ca,B=cb,C=cc,D=cd,
                         algebra_cov=num,direct_cov=np.cov(u,v)[0,1],algebra_r=approx,direct_r=r(u,v)))
    table(out,'covariance',rows)
    rows=[describe('dS_F1_ALL_AVAILABLE',*panels[3][:,:2].T),
          describe('dS_F1',d,y),describe('dS_F0',d,x),
          describe('dS_dF',d,v),describe('S0_dF',a,v),
          describe('S0_F1_given_F0',a,y,x),describe('dS_F1_given_F0',d,y,x),
          describe('dS_F1_given_F0_S0',d,y,x,a),
          describe('S1_F1_given_F0_S0',c,y,x,a),
          describe('dS_dF_given_group',d,v,g),
          describe('dS_F1_given_F0_S0_group',d,y,x,a,g),
          describe('percent_dS_dF',100*d/a,v),
          describe('log_ratio_dS_dF',np.log1p(d/a),v)]
    for label,sub in [('slow',g<0),('fast',g>0)]:
        rows.append(describe('dS_dF_'+label,d[sub],v[sub]))
    table(out,'associations',rows)
    rows=[]
    for e in [.5,1,2,3,5,8,10,15,20]:
        p=list(both(panels,e))
        for k,j in [('dS_dF',3),('S0_dF',0)]:
            vals=[r(w[:,j],w[:,5]-w[:,4]) for w in p]
            bounds=[outer(w[:,j],w[:,5]-w[:,4],e) for w in p]
            rows.append(dict(tolerance=e,contrast=k,layouts=len(p),paired_sizes='|'.join(map(str,sorted(set(map(len,p))))),
                             center_min=min(vals,default=''),center_max=max(vals,default=''),
                             outer_min=min((l for l,h in bounds),default=''),outer_max=max((h for l,h in bounds),default='')))
    table(out,'sensitivity',rows)
    rows=[]
    for t in [35,40,45,50,55,60]:
        try:
            q=extract(folder,t)
        except AssertionError as ex:
            if not ex.args or not isinstance(ex.args[0],tuple) or len(ex.args[0])!=4:raise
            rows.append(dict(threshold=t,status='marker_count_failed',layouts='',n='',dS_dF='',S0_dF=''))
            continue
        z,=both(q,5)
        a,b,c,d,x,y,g=z.T
        rows.append(dict(threshold=t,status='ok',layouts=1,n=len(d),dS_dF=r(d,y-x),S0_dF=r(a,y-x)))
    table(out,'chroma',rows)
    print('Replayed panel, layout, correlation, covariance and sensitivity checks.')

if __name__=="__main__":
    assert __debug__
    check(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
