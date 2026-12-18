"""U01b/c. Sufficient conditions from group summaries, no individual data."""
from fractions import Fraction as F
from math import ceil, floor, log, exp
from pathlib import Path
import csv,sys
import numpy as np
from PIL import Image
from io import BytesIO
from hashlib import sha256
from subprocess import check_output
sys.dont_write_bytecode=True
from roc import KAKEN


def read(f):
    with open(f) as h:
        return list(csv.DictReader(h))


def write(f,rows):
    with open(f,'w') as h:
        w=csv.DictWriter(h,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def ranks(n,p,t):
    # Hyndman–Fan. The reported quantile is between these 1-based ranks.
    x=n*p
    if t==1: return ceil(x),ceil(x)
    if t==2: return ceil(x),floor(x)+1
    if t==3: return round(x),round(x)
    u=x+{4:0,5:F(1,2),6:p,7:1-p,8:(1+p)/3,9:F(3,8)+p/4}[t]
    return floor(u),ceil(u)


def quartiles(n,t):
    return [ranks(n,F(i,4),t) for i in [1,2,3]]


def check_ranks():
    # An arithmetic ladder makes the order-statistic indices observable.
    methods=['inverted_cdf','averaged_inverted_cdf','closest_observation',
       'interpolated_inverted_cdf','hazen','weibull','linear',
       'median_unbiased','normal_unbiased']
    for n in [50,69,70]:
        for t,method in enumerate(methods,1):
            qs=np.quantile(np.arange(1,n+1),[.25,.5,.75],method=method)
            for q,(a,b) in zip(qs,quartiles(n,t)):
                assert a-1e-8<=q<=b+1e-8 and q-a<1 and b-q<1
            yield dict(n=n,type=t,method=method,
                **{'q'+str(25*i)+'_ranks':str(a)+'-'+str(b)
                   for i,(a,b) in enumerate(quartiles(n,t),1)})


def centers(pdf):
    # The SBMA lower whisker and highest plotted ALS symbol in Fig. 2.
    assert sha256(Path(pdf).read_bytes()).hexdigest()==KAKEN
    raw=check_output(['pdftoppm','-f','4','-l','4','-r','330','-singlefile',
       '-x','418','-y','495','-W','1300','-H','560','-png',str(pdf)])
    im=np.asarray(Image.open(BytesIO(raw)).convert('L'))
    s=np.flatnonzero((im[470:516,1010:1160]<192).sum(1)>50)+470
    a=np.flatnonzero((im[424:444,505:631]<192).sum(1)>2)+424
    assert 496<=s.mean()<=498 and 435<=a.mean()<=438
    return s.mean(),a.mean()


def bins(values,n,case):
    # Worst-case ranks can mix conventions. This makes bounds conservative.
    q=list(zip(*(quartiles(n,t) for t in range(1,10))))
    if case:
        cuts=[1]+[max(b for a,b in g) for g in q]+[n+1]
    else:
        cuts=[0]+[min(a for a,b in g) for g in q]+[n]
    return [(j-i,v) for i,j,v in zip(cuts,cuts[1:],values)]


def count(x):
    return sum(i for i,y in x)


def remove(tab,k,top=False):
    # Most adverse exceptions remove the highest case ratios and lowest
    # comparator ratios. Unrestricted selection has the same logic.
    tmp=[]
    for n,v in (reversed(tab) if top else tab):
        if k<n: tmp.append((n-k,v))
        k=max(k-n,0)
    assert not k
    return tmp[::-1] if top else tmp


def gm(tab):
    assert min(v for n,v in tab)>0
    return exp(sum(n*log(v) for n,v in tab)/count(tab))


def cap(tab,k,value):
    # Additional upper bound on the first k observations.
    ans=[]
    for n,v in tab:
        h=min(k,n)
        if h: ans.append((h,min(value,v)))
        if h<n: ans.append((n-h,v))
        k-=h
    return ans


def moment_floor(l,mean,sd):
    # Quadratic Hermite interpolant to log(t) at l, b, b. The remainder has
    # sign (t-l)(t-b)^2 for t >= l. Here SD uses population normalization.
    v=sd**2
    b=mean+v/(mean-l)
    p=v/((mean-l)**2+v)
    return exp(p*log(l)+(1-p)*log(b))


def main(pdf,folder,out):
    out.mkdir(parents=True,exist_ok=True)
    write(out/'order_indices.csv',list(check_ranks()))
    boxes=read(folder/'boxes.csv')
    area=read(folder/'area.csv')
    n_below=int(area[-1]['x_width'])
    assert n_below==38 and int(area[-1]['y_deficit'])==0
    srow,arow=centers(pdf)
    mult=100/float(boxes[0]['calibration_pixels_per_100'])
    origins=sorted(set(float(x['origin_pixels']) for x in boxes))
    cols=['lower_edge','central_line','upper_edge']
    lo=[min(float(x[c]) for x in boxes if x['group']=='SBMA') for c in cols]
    hi=[max(float(x[c]) for x in boxes if x['group']=='ALS') for c in cols]
    logs=[]; med=[]; areas=[]; edges=[]
    for pixels in [0,1,2,3,4,5,8,10,15,20]:
        e=pixels*mult
        low=(origins[0]-srow)*mult-e
        high=(origins[1]-srow)*mult+e
        amax=(origins[1]-arow)*mult+e
        s=[low]+[v-e for v in lo]
        a=[v+e for v in hi]+[amax]
        assert abs(a[2]-high)<1e-7
        high=a[2]=max(a[2],high)
        assert min(s)>0
        edges.append(dict(extra_pixels=pixels,S_min_floor=low,S_min_ceiling=high,
             S_Q1_floor=s[1],S_med_floor=s[2],S_Q3_floor=s[3],
             A_Q1_ceiling=a[0],A_med_ceiling=a[1],A_Q3_ceiling=a[2],A_max_ceiling=amax))
        case=bins(s,69,True)
        assert count(case)==69 and sum(n for n,v in case if v>=s[1])==52
        for model,size,drop,roc in [
              ('box70',70,0,False),('box50',50,0,False),
              ('any50of70',70,20,False),('roc50of70',70,20,True),
              ('roc50box50',50,0,True)]:
            comp=remove(bins(a,size,False),drop)
            if roc: comp=cap(comp,n_below,high)
            n=size-drop
            assert count(comp)==n
            flags=dict(extra_pixels=pixels,comparison=model)
            for condition,max_r in [('q3',a[2])]+([('roc',high)] if roc else []):
                nA=sum(i for i,r in comp if r<=max_r)
                kA=nA-(n//2+1)
                med.append(dict(**flags,gate=condition,S_min_count=52,
                  A_min_count=nA,max_low_C_S=17,max_high_C_A=kA,
                  critical_C_ratio=s[1]/max_r,median_ratio_floor_at_two=s[1]/(2*max_r)))
            # The mean for all 70 bounds the average in any subset by
            # nonnegativity. Do not apply this mean to an unrelated 50.
            am=27.25*70/n if size==70 else None
            gmA=gm(comp)
            gmS=gm(case)
            conf=moment_floor(low,190.65,100.55)
            logs.append(dict(**flags,S_GM_floor=gmS,A_GM_ceiling=gmA,
                GMR_floor=gmS/gmA,
                GMR_plus_A_rounded_mean=gmS/min(am,gmA) if am else '',
                GMR_S_mean_SD_plus_A_mean=conf/am if am else '',
                S_GM_from_mean_SD_min=conf))
            for k in [1,1.25,1.5,2,2.5,3,4,5,8]:
                for loss in [0,.05,.1,.15,.20,.25]:
                    ns,na=floor(69*loss),floor(n*loss)
                    left=remove(case,ns,True)
                    right=remove(comp,na)
                    m=sum(i*j for i,x in left for j,y in right if x>k*y)
                    m2=sum(j*sum(i for i,x in left if x>k*y) for j,y in right)
                    assert m==m2
                    areas.append(dict(**flags,max_multiplier=k,adverse_fraction=loss,
                        adverse_cases=ns,adverse_comparators=na,strict_pairs_min=m,
                        all_pairs=69*n,AUC_floor=m/(69*n)))
    for label,rows in [('envelopes',edges),('median_conditions',med),
                      ('geometric',logs),('area_floors',areas)]:
        write(out/(label+'.csv'),rows)
    print('Whisker and symbol row centers',srow,arow)
    print('No model for individual values or within-group correlations.')


if __name__=='__main__':
    d=Path(__file__).with_name('results')
    main(sys.argv[1],d,Path(sys.argv[2]) if len(sys.argv)>2 else d)
