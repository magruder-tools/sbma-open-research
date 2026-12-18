"""Table 2 and 5 aggregate checks. The subset search never prints membership."""
from itertools import combinations
import numpy as np
from common import (line,summary,part,timesummary,assoc,change,visit_fit,
                    interaction_fit)


def t13(v):
    met=[('turn velocity',v.velocity),('wheel',v.wheel),('cadence',v.cad),
         ('stance',v.stance),('DS',v.ds),('SV95C',v.sv95),('stride length',v.stride)]
    target=np.array([.4685,.7857,.6467,-.7665,-.7665,.6587,.6707])
    def ranks(frs):
        return np.array([assoc(part(x,2),part(frs,2))[2] for name,x in met])
    found=np.zeros(4,dtype=int)
    chosen=None
    for discarded in combinations(range(10),2):
        test=v.frs.copy()
        test[(v.visit==2)&np.isin(v.group,discarded)]=np.nan
        n,m,se=timesummary(part(test,2))
        assert n==8
        same_mean=abs(m-38.5)<.05
        same_se=abs(se-3.37)<.005
        same_ranks=np.all(abs(ranks(test)-target)<.00005)
        found+=[same_mean,same_mean and same_se,same_ranks,same_mean and same_se and same_ranks]
        if same_mean and same_se and same_ranks:
            chosen=test
    line('T13. Number of 45 size-eight choices matching mean, mean and SE, ranks, all')
    line(*found)
    assert found[-1]==1 and chosen is not None
    line('For each total series, final n, mean, SE, F, df2, p, unpaired mean change')
    for tag,f in [('all numeric',v.frs),('compatible',chosen)]:
        line(tag,*timesummary(part(f,2)),*visit_fit(f,v),np.nanmean(part(f,2))-np.nanmean(part(f,0)))
        line('Paired n, mean, SD, t interval',*summary(change(f)))
        line('Rank association at month 12 in Table 5 order',*ranks(f))
        line('Paired stance change vs FRS change, n, r, rank, slope',*assoc(change(v.stance),change(f)))
    line('Each visit n, mean, SE. Then visit F, denominator df, p and three ranks vs compatible total.')
    others=[('average speed',v.speed),('length / average cycle',v.stride/v.cycle),
            ('TUG total',v.tug),('TUG turn',v.turn)]
    for tag,x in met+others:
        stats=[k for t in range(3) for k in timesummary(part(x,t))]
        rs=[assoc(part(x,j),part(chosen,j))[2] for j in range(3)]
        line(tag,*stats,*visit_fit(x,v),*rs)
    line('Table 4 checks. Range of baseline coefficients over rounding settings.')
    for tag,x in [('cadence',v.cad),('stance',v.stance),('stride',v.stride),
                  ('SV95C',v.sv95),('average speed',v.speed)]:
        coefficients=[]
        for places in [1,2,3]:
            p=10**places
            for z in [np.round(x,places),np.floor(p*x+.50000001)/p]:
                coefficients.append(interaction_fit(z,v).b[1])
        line(tag,min(coefficients),max(coefficients))
