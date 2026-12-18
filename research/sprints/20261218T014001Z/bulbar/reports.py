#!/usr/bin/env python3
"""W06 | Are patient score drops detectable by the imaging cutoffs?
Public PMDA summaries only. Python 3.10+, standard library.
"""
from math import sqrt

def same_arm():
    # Dosed full analysis set of previously untreated participants. n=42 per arm.
    # K101 p61: n with imaging, first worsening >=2.5, sequence worsening >=2.5.
    # K106 p71: all SWAL-QOL change medians here are negative.
    rows=[
        ('end','active',41,8,8,41,-2),
        ('end','placebo',42,10,11,42,-1),
        ('week48','active',40,8,7,40,-2.5),
        ('week48','placebo',42,10,11,42,-1),
        ('week24','active',41,10,12,41,-1),
        ('week24','placebo',42,9,11,42,-1)]
    for visit,arm,n,f,s,q,median in rows:
        assert median<0
        drop=(q+1)//2
        x,y=n-f,n-s
        mins=[max(0,drop+x-42),max(0,drop+y-42),max(0,drop+x+y-84)]
        print(visit,arm,'min drops, without F flag, without S flag, without both flags',
              drop,*mins)
    for arm,n,img_min,sdq_min in [('active',41,14,10),('placebo',42,21,21)]:
        # K106 pp66/69 and K101 p61. Active F median zero, SDQ Q3 positive.
        print('end',arm,'minimum from signs F improves + Q drops or F improves + SDQ rises:',
              max(0,img_min+(n+1)//2-42),max(0,img_min+sdq_min-42))
    print('active end if Q at or below lower quartile −7, min without F flag',
          max(0,41//4+(41-8)-42))

def prior():
    # K106 p71. Changes active minus placebo. Point estimate and half-width
    # of 90% interval among untreated, then among previously treated.
    for visit,a,ha,b,hb in [('end',-1.17,2.44,-5.11,3.96),
                            ('week48',-1.43,2.43,-4.21,3.76)]:
        for q1,q2 in [(1.645,1.645),(1.664,1.734),(1.663,1.860)]:
            u,v=(ha/q1)**2,(hb/q2)**2
            z=(b-a)/sqrt(u+v)
            print(visit,'critical values',q1,q2,'interaction z',round(z,4))
            for target,w in [('FAS mix',20/104),('precision',u/(u+v))]:
                est=(1-w)*a+w*b
                se=sqrt(u*(1-w)**2+v*w*w)
                print(' ',target,'w, change, SE, illustrative normal 95% range',
                      *(round(x,4) for x in [w,est,se,est-1.96*se,est+1.96*se]))
if __name__=='__main__':
    same_arm()
    prior()
