#!/usr/bin/env python3
"""W05 | First vs end of swallowing sequence. Python 3.10+, stdlib.
Inputs and rounding notes in timing.md. All values from aggregate tables.
"""
from math import sqrt

def mix(rows, weights):
    # Baseline strata. Each row gives active and placebo n, change, SD.
    n=sum(weights)
    est=var=0.
    for (na,ma,sa,np,mp,sp),count in zip(rows,weights):
        w=count/n
        est+=w*(ma-mp)
        var+=w*w*(sa*sa/na+sp*sp/np)
    se=sqrt(var)
    return tuple(round(x,4) for x in (est,se,est-1.96*se,est+1.96*se))

def baseline():
    # K100 2.7.3.3-9. 06DB. Allow missing values anywhere from 0 to 100.
    for arm,n,nf,mf,ns,ms in [('A',100,98,20.30,97,10.58),('P',99,97,18.56,97,6.72)]:
        lo=(nf*(mf-.005)-ns*(ms+.005)-100*(n-ns))/n
        hi=(nf*(mf+.005)-ns*(ms-.005)+100*(n-nf))/n
        print('06DB',arm,'completing all baselines',round(lo,3),round(hi,3))
    # K106 2.7.6.2-4. 11DB. No missing baseline measurements in these rows.
    for label,vals in [('small',[(12.20,9.13),(11.73,9.21),(11.96,9.17)]),
                       ('three',[(11.87,8.56),(12.,9.38),(11.94,8.97)]),
                       ('10 mL',[(7.81,5.02),(7.30,4.98),(7.55,5.)])]:
        print('11DB',label,'A P both',*(round(f-s,3) for f,s in vals))
    # K107 2.7.6.3-4. G100 p26, K106 pp61,66.
    m=(83*10.05+82*8.18)/165
    x=(84*11.955-75.05-4*65.05)/79
    y=(84*11.965-74.95-64.95-3*50)/79
    print('first below 50%, means 06/11 and 06 minus 11, allowing rounding',
          *(round(v,4) for v in [m-.005,m+.005,x,y,m-.005-y,m+.005-x]))
    print('sensitivity if all five allowed up to 75.05',round((84*11.955-5*75.05)/79,4))

def standardize():
    # K101 Table 2.7.3.3-17. Unfiltered first, full treatment endpoint.
    trials={'06':[(27,2.44,3.194,33,3.06,8.456),
                  (41,1.35,9.187,38,6.03,13.278),
                  (30,-20.63,31.342,25,-12.50,26.536)],
            '11':[(13,3.42,7.365,13,.65,1.713),
                  (22,-1.18,10.164,22,-.25,7.406),
                  (6,-22.75,19.580,7,-8.93,32.655)]}
    for label,rows in trials.items():
        means=[sum(r[i]*r[i+1] for r in rows)/sum(r[i] for r in rows) for i in [0,3]]
        print(label,'raw contrast from rounded rows',round(means[0]-means[1],4))
        for target,weights in [('06',[60,79,55]),('11',[26,44,13]),('both',[86,123,68])]:
            print(' first standardized to',target,'change, SE, rough interval',mix(rows,weights))
    # Later-trial sequence forecast from pooled means and earlier trial.
    a=(138*(-1.48)-97*(-1.55))/41
    p=(138*.88-96*1.66)/42
    print('11 sequence implied by pooled data, A P A-P',*(round(v,4) for v in (a,p,a-p)))

def sd_se(s,n):
    return ((s-.0005)/sqrt(n),(s+.0005)/sqrt(n))

def ci_se(h,crit_lo=1.977,crit_hi=1.978):
    # Printed 95% CI halfwidth, conservative t critical brackets.
    return ((h-.005)/crit_hi,(h+.005)/crit_lo)

def contrasts():
    # F=first swallow, S=end of sequence.
    # Four SE pairs each, in order F active, F placebo, S active, S placebo.
    inputs=[
        ('06',-5.26,-3.21,sd_se(20.959,98),sd_se(18.152,96),
              sd_se(12.938,97),sd_se(9.321,96),(96,.18,1.66)),
        ('11',-1.46,-.41,sd_se(13.862,41),sd_se(14.026,42),
              ci_se(2.935,2.019,2.022),ci_se(2.925,2.019,2.022),None),
        ('both',-4.12,-2.36,ci_se(3.205),ci_se(2.855),ci_se(2.01),ci_se(1.58),
              (138,-.30,.88))]
    mins=[]
    for label,F,S,a,b,c,d,ext in inputs:
        assert a[0]>c[1] and b[0]>d[1]
        best=(a[0]-c[1])**2+(b[0]-d[1])**2
        gap=0.
        if ext:
            # K105 pp15-16, 06 placebo F min=-85 max=48, S min=-20 max=45.
            # Mean reported to .01 and extremum to .1. Use .06 combined slack.
            n,mf,ms=ext
            low=(85+mf-.06)/(b[1]*sqrt(n))-(20+ms+.06)/(d[0]*sqrt(n))
            up=(45-ms-.06)/(d[1]*sqrt(n))-(48-mf+.06)/(b[0]*sqrt(n))
            gap=max(low,0)**2+max(up,0)**2
            print(label,'standardized gaps, placebo rho upper',
                  *(round(x,6) for x in (low,up,1-gap/(2*(n-1)))))
            gap*=b[0]*d[0]/(n-1)
        mins.append((abs(F-S)+.01,sqrt(best+gap)))
        print(label,'F-S, SE floor, with extrema, 1.96 x latter, largest nominal |z|',
              *(round(x,5) for x in (F-S,sqrt(best),sqrt(best+gap),
                                     1.96*sqrt(best+gap),mins[-1][0]/mins[-1][1])))
    w=194/277
    alt=w*(-2.05)+(1-w)*(-1.05)
    floor=sqrt((w*mins[0][1])**2+((1-w)*mins[1][1])**2)
    print('trial-weighted difference, SE floor, upper |z| if independent trials',
          *(round(v,5) for v in (alt,floor,(abs(alt)+.01)/floor)))

if __name__=='__main__':
    baseline()
    standardize()
    contrasts()
