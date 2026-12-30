"""Estimand and internal consistency checks for a balanced two-sequence crossover."""
from tables import *
from scipy.stats import t
from itertools import product

def pool(groups):
    n=sum(z[0] for z in groups)
    mean=sum(k*a for k,(a,b) in groups)/n
    sd=math.sqrt(sum((k-1)*s*s+k*(m-mean)**2 for k,(m,s) in groups)/(n-1))
    return np.array([mean,sd])

def ci(est,se,df):
    e=se*t.ppf(.975,df)
    return est-e,est+e,2*t.sf(abs(est/se),df)
def independent(a,b,n=10):
    v=(a[1]**2+b[1]**2)/n
    df=(n-1)*(a[1]**2+b[1]**2)**2/(a[1]**4+b[1]**4)
    return (a[0]-b[0],)+ci(a[0]-b[0],math.sqrt(v),df)

def residualsd(sd,diff):
    return math.sqrt((19*sd**2-5*diff**2)/18)

def method(cache,out):
    rows=[];audit=[];inference=[]
    r=read(cache)
    for label,unit in zip(keys,units):
        p,printed,q,main,coef,cp=r[label]
        mismatch=np.abs(p[:,:,1,0]-p[:,:,0,0]-p[:,:,2,0])
        sign=bool(mismatch.max()>.016)
        assert sign==(label=='CMAP_gap')
        change=p[:,:,2,:].copy()
        if sign:
            assert mismatch[1,0]>1.51 and abs(change[1,0,0]-.76)<1e-8
            change[1,0,0]*=-1
        assert np.max(abs(printed[:,2]-(change[1,:,0]-change[0,:,0])))<.0151
        errs=[]
        for j in [0,1]:
            for k in [0,1]:
                v=pool([(10,p[j,i,k]) for i in [0,1]])
                errs.append(v-main[j,k])
            v=pool([(10,change[j,i]) for i in [0,1]])
            errs.append(v-q[j,2])
        for j in [0,1,2]:
            v=pool([(5,q[j,0]),(15,q[j,1])])
            errs.append(v-q[j,2])
        errs=np.abs(errs)
        # Conditional on Table S6 giving changes by exposure and paired differences.
        pm=change[1,1,0]-change[0,0,0]
        mp=change[1,0,0]-change[0,1,0]
        one=independent(change[1,0],change[0,0])
        two=independent(change[1,1],change[0,1])
        x,s=q[2,2]
        assert abs(x-(mp+pm)/2)<=.0151
        assert abs(x-q[1,2,0]+q[0,2,0])<=.0151
        l,h,pp=ci(x,s/math.sqrt(20),19)
        # The variance of the sum can be recovered from the variance of the paired difference.
        sumsd=math.sqrt(2*(q[0,2,1]**2+q[1,2,1]**2)-s*s)
        sumgap=change[1,0,0]+change[0,1,0]-change[0,0,0]-change[1,1,0]
        carry=ci(sumgap,residualsd(sumsd,sumgap)*math.sqrt(.2),18)[-1]
        sdwithin=residualsd(s,mp-pm)
        seq=ci(x,sdwithin/math.sqrt(20),18)
        # Signed elapsed-period contrast from the change differences.
        time=(pm-mp)/2
        simpleperiod=ci(time,sdwithin/math.sqrt(20),18)[-1]
        audit.append(dict(endpoint=label,max_abs_change_error_printed=mismatch.max(),
                  sign_scenario=sign,max_abs_pooled_mean_error=errs[:,0].max(),max_abs_pooled_sd_error=errs[:,1].max(),
                  carry_p_s5=cp[0],carry_p_recalculated=carry,period_p_s5=cp[1],
                  p_elapsed_from_changes=simpleperiod,raw_change_imbalance_between_sequences=mp-pm))
        rows.append(dict(endpoint=label,unit=unit,mixed_estimate=coef[0],mixed_L=coef[1],mixed_H=coef[2],
            mixed_p=coef[3],raw_start_diff=main[1,0,0]-main[0,0,0],raw_end_diff=main[1,1,0]-main[0,1,0],
            raw_M_change=q[1,2,0],raw_P_change=q[0,2,0],raw_change_diff=x,
            raw_approx_L=l,raw_approx_H=h,raw_p=pp,
            M_first_sequence=mp,P_first_sequence=pm,period1=one[0],period1_L=one[1],period1_H=one[2],
            period1_p=one[3],period2=two[0],period2_L=two[1],period2_H=two[2],period2_p=two[3],
            raw_sequence_adjusted_L=seq[0],raw_sequence_adjusted_H=seq[1],raw_sequence_adjusted_p=seq[2]))
    sup=fitz.open('pdf',source(cache,'ACN3-9-1702-s001.pdf'))
    pro=[float(z.strip()) for page in range(7,10) for z in sup[page].get_text().splitlines()
           if re.fullmatch('0[.]\\d{3}',z.strip())]
    assert min(pro)==.031
    for desc,values in [('T4_secondary',[a['mixed_p'] for a in rows[1:]]),('T4_secondary_and_S3',[a['mixed_p'] for a in rows[1:]]+pro)]:
        raw=np.array(values);order=raw.argsort()
        holm=np.minimum(1,np.maximum.accumulate(raw[order]*np.arange(len(order),0,-1)))[order.argsort()]
        for j in [6,8,11,12]:
            inference.append(dict(family=desc,tests=len(raw),endpoint=keys[j],reported=raw[j-1],holm=holm[j-1]))
    save(out,'contrasts',rows);save(out,'arithmetic',audit);save(out,'multiplicity',inference)
    cold=r['cycles_cold'][2][2,2]
    room=r['cycles_room'][2][2,2]
    inter=[]
    for rho in [-1,-.5,0,.5,.9,1]:
        sd=math.sqrt(cold[1]**2+room[1]**2-2*rho*cold[1]*room[1])
        diff=cold[0]-room[0]
        a,b,p=ci(diff,sd/math.sqrt(20),19)
        inter.append(dict(correlation=rho,contrast_cold_minus_room=diff,sd=sd,L=a,H=b,p=p))
    save(out,'temperature',inter)
    print('Supplement PRO p-values',len(pro))
if __name__=='__main__':method(*inputs())
