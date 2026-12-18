"""P42–P44. Audit an aggregate ROC from the public KAKEN final report.
Inputs are the published report and proceedings. No subject values are used.
Pass an output directory. Requires Python 3.12, NumPy, scipy, pandas, Pillow, poppler.
"""
from hashlib import sha256
from pathlib import Path
from io import BytesIO
from itertools import product
from math import sqrt
from statistics import NormalDist
from subprocess import check_output
import sys
import numpy as np
from PIL import Image
import pandas as pd
from scipy.stats import t

KAKEN="5abfc80313a9a5e235397d6fdc0dcdc9e266ccb28257a8d12db63dc68221f1a0"
JSN="aca23536b1f3205db277c1d608e73c8108b70be1278cb21a4f9122cd250e9fcf"
JSNT="08a42017970bd9f421acafe9d9ce65322a507e6cd5f004d0d2a3ba38282b174f"
Z=NormalDist().inv_cdf(.975)


def validate(pdf,jsn,jsnt):
    for path,expected in [(pdf,KAKEN),(jsn,JSN),(jsnt,JSNT)]:
        assert sha256(Path(path).read_bytes()).hexdigest()==expected
    # Check only the abstract's in-print aggregate facts.
    abstract=check_output(["pdftotext","-f","131","-l","131","-layout",str(jsn),"-"]).decode()
    assert all(s in abstract for s in ["Pe-29-9","76.0% of males","65.0% of females",
                    "n = 70","n = 43","27.2 pmol/mg/dL","5.8 pmol/mg/dL","-0.422"])
    other=check_output(["pdftotext","-f","1","-l","1","-layout",str(jsnt),"-"]).decode()
    assert all(s in other for s in ["AOD1","Titin","27.2","5.8","0.422"])


def render(pdf):
    # View the published ROC at 330 dpi using a crop of page 4.
    raw=check_output(["pdftoppm","-f","4","-l","4","-r","330","-singlefile",
       "-x","874","-y","1260","-W","890","-H","780","-png",str(pdf)])
    im=np.asarray(Image.open(BytesIO(raw)).convert("L"))
    assert im.shape==(780,890)
    return im


def measurements(im,level,minimum=10):
    black=im<level
    # Vertical turns of the black trace. The threshold masks the pale diagonal.
    cols=np.where(black[50:340,75:245].sum(axis=0)>=minimum)[0]+75
    runs=np.split(cols,np.flatnonzero(np.diff(cols)>1)+1)
    assert len(runs)==10
    centers=[(r[0]+r[-1])/2 for r in runs]
    # Bottom axis endpoint and center.
    axis_y=655+np.where(black[655:667,160:560].sum(axis=1)>385)[0]
    axis_x=np.where(black[axis_y,:].any(axis=0))[0][-1]
    x=np.r_[centers,axis_x]
    y=[]
    for a,b in zip(x,x[1:]):
        rows=np.where(black[40:303,int(round((a+b)/2))])[0]+40
        assert 3<=len(rows)<=10
        y.append((rows[0]+rows[-1])/2)
    y=np.r_[y[::-1],axis_y.mean()]
    assert (np.diff(x)>0).all() and (np.diff(y)>0).all()
    return x,y


def estimate(points,n):
    # Nominal indices on a denominator-n grid, then allow affine refitting.
    length=points[-1]-points[0]
    k=np.rint(n*(points-points[0])/length).astype(int)
    mismatch=np.abs(points-(points[0]+length*k/n))
    lo0=mismatch.max()/2
    if (np.diff(k)<=0).any():
        return k,mismatch.max(),lo0,np.nan
    # Smallest possible maximum point error e for intercept and positive
    # slope. Each pair constrains the slope to [(D-2e)/K,(D+2e)/K].
    i,j=np.triu_indices(len(points),1)
    D=points[j]-points[i]
    K=k[j]-k[i]
    hi=mismatch.max()
    lo=lo0
    for _ in range(35):
        mid=(hi+lo)/2
        if np.max((D-2*mid)/K)<=np.min((D+2*mid)/K):
            hi=mid
        else:
            lo=mid
    return k,mismatch.max(),lo0,hi


def axis_screens(im):
    rows=[]
    primary=[]
    for level,minimum in product([48,64,96,128,160,180],[10,11,12]):
        axes=measurements(im,level,minimum)
        if (level,minimum)==(128,10):
            primary=axes
        for name,p in zip(["horizontal","vertical"],axes):
            kw=dict(gray_threshold=level,vertical_minimum=minimum,axis=name)
            for n in range(10,101):
                k,err,low,fit=estimate(p,n)
                # If a true fit within e of each measured position exists,
                # the largest nominal mismatch from the measured endpoints is
                # <=2e. For 2e < L/(2n), no alternate integer rounding can fit.
                e=1.2
                assert 2*e<(p[-1]-p[0])/(2*n)
                rows.append(dict(**kw,n=n,nominal_max_pixels=err,
                             lower_bound_any_assignment=low,refit_nominal_max_pixels=fit,
                             within_1p2=np.isfinite(fit) and fit<=e,
                             within_0p8=np.isfinite(fit) and fit<=.8))
    return primary,pd.DataFrame(rows)


def roc_path(x,y,n,m):
    # Increments and vertical deficits above successive horizontal runs.
    xp=estimate(x,n)[0]
    yp=estimate(y,m)[0]
    widths=np.diff(xp)
    errors=yp[-2::-1]
    assert len(widths)==len(errors) and min(widths)>0
    assert (np.diff(errors)<0).all()
    # Integrate in two directions as an independent area check.
    rise=-np.diff(np.r_[m,errors])
    left=np.r_[0,np.cumsum(widths)[:-1]]
    assert int(widths@errors)==int(rise@left)
    return widths,errors,rise,left


def add_ci(records,name,n,m,auc,se,center=None,critical=Z):
    c=auc if center is None else center
    l,h=c-critical*se,c+critical*se
    records.append(dict(method=name,horizontal=n,vertical=m,AUC=auc,center=c,SE=se,
                        critical=critical,low=l,high=h,
                        area_printed=round(auc,3)==.976,
                        interval_printed=round(l,3)==.955 and round(h,3)==.997))


def variance(x,y,n,m):
    widths,e,rise,left=roc_path(x,y,n,m)
    L=int(widths@e)
    auc=1-L/(n*m)
    x2=widths@(e**2)
    y2=rise@(left**2)
    dx=x2/(m*m)-n*(1-auc)**2
    dy=y2/(n*n)-m*(1-auc)**2
    vx=dx/(n*(n-1))
    vy=dy/(m*(m-1))
    d=sqrt(vx+vy)
    out=[]
    add_ci(out,"DeLong_normal",n,m,auc,d)
    add_ci(out,"DeLong_rounded_center",n,m,auc,d,round(auc,3))
    add_ci(out,"DeLong_t_total_minus_2",n,m,auc,d,critical=t.ppf(.975,n+m-2))
    welch=(vx+vy)**2/(vx**2/(n-1)+vy**2/(m-1))
    add_ci(out,"DeLong_Welch_t",n,m,auc,d,critical=t.ppf(.975,welch))
    # Disjoint pairs give an unbiased estimate of the squared population loss.
    # This no-tie identity follows by inclusion-exclusion on shared margins.
    v=(L/(n*m))**2-(L**2-x2-y2+L)/(n*(n-1)*m*(m-1))
    add_ci(out,"disjoint_pairs",n,m,auc,sqrt(v))
    # Smooth Hanley-McNeil approximations under both orientations.
    q1,q2=auc/(2-auc),2*auc**2/(1+auc)
    for a,b,tag in [(n,m,"horizontal_first"),(m,n,"vertical_first")]:
        v=(auc*(1-auc)+(a-1)*(q1-auc**2)+(b-1)*(q2-auc**2))/(n*m)
        add_ci(out,"Hanley_McNeil_"+tag,n,m,auc,sqrt(v))
    return out


def single_tie(x,y):
    # A hypothetical diagonal replacing two unit moves reduces or increases
    # the loss by half a pair. Work on ROC corners, no assay readings.
    n,m=50,69
    widths,e,rise,left=roc_path(x,y,n,m)
    for shift in [-.5,.5]:
        L=widths@e+shift
        auc=1-L/(n*m)
        rows=[]
        for j in range(len(e)-(shift<0)):
            c=left[j+int(shift<0)]
            x2=widths@(e**2)+2*shift*e[j]+shift**2
            y2=rise@(left**2)+2*shift*c+shift**2
            dx=x2/(m*m)-n*(1-auc)**2
            dy=y2/(n*n)-m*(1-auc)**2
            se=sqrt(dx/(n*(n-1))+dy/(m*(m-1)))
            add_ci(rows,"DeLong_normal",n,m,auc,se)
        d=pd.DataFrame(rows)
        yield dict(loss_shift=shift,n_elbows=len(d),AUC=auc,
                   SE_min=d.SE.min(),SE_max=d.SE.max(),low_min=d.low.min(),
                   low_max=d.low.max(),high_min=d.high.min(),high_max=d.high.max(),
                   n_compatible_printed=(d.area_printed & d.interval_printed).sum())


def sex_splits():
    rows=[]
    for tolerance in [.05,.5]:
        for missing in range(71):
            for a in range(1,70-missing):
                b=70-missing-a
                i,j=round(.76*a),round(.65*b)
                if abs(100*i/a-76)>tolerance+1e-10 or abs(100*j/b-65)>tolerance+1e-10:
                    continue
                rows.append(dict(tolerance_percentage_points=tolerance,missing_CK=missing,
                 male_CK_count=a,female_CK_count=b,normal_male_CK=i,normal_female_CK=j))
    return rows


def main(pdf,jsn,jsnt,out):
    validate(pdf,jsn,jsnt)
    out.mkdir(parents=True,exist_ok=True)
    def save(s,name):
        pd.DataFrame(s).to_csv(out/(name+".csv"),index=False,float_format="%.13g")
    im=render(pdf)
    (x,y),screen=axis_screens(im)
    result=screen.groupby(["axis","n"]).agg(
      max_nominal=("nominal_max_pixels","max"),min_nominal=("nominal_max_pixels","min"),
      min_any_lower=("lower_bound_any_assignment","min"),
      best_nominal_fit=("refit_nominal_max_pixels","min"),
      worst_nominal_fit=("refit_nominal_max_pixels","max"),
      pass_1p2=("within_1p2","sum"),pass_0p8=("within_0p8","sum")).reset_index()
    print(result[(result.pass_1p2>0)|result.n.isin([50,69,70])].to_string(index=False))
    save(result,"grids")
    save(screen[(screen.gray_threshold==128)&(screen.vertical_minimum==10)],"primary_grid")
    widths,errors,rise,left=roc_path(x,y,50,69)
    assert int(widths@errors)==82
    print("no-tie discordances",int(widths@errors))
    # No row of this output represents a participant. Each gives aggregate
    # counts across one horizontal segment of the published ROC.
    save([dict(segment=j+1,x_width=int(a),y_deficit=int(b),area_loss_pairs=int(a*b))
          for j,(a,b) in enumerate(zip(widths,errors))],"area")
    estimates=[]
    for n,m in [(50,69),(50,70),(50,68),(100,69),(50,138),(100,138)]:
        estimates.extend(variance(x,y,n,m))
    print(pd.DataFrame(estimates)[:7].to_string(index=False))
    save(estimates,"intervals")
    save(list(single_tie(x,y)),"one_tie")
    sex=pd.DataFrame(sex_splits())
    assert len(sex[(sex.tolerance_percentage_points==.05)&(sex.missing_CK==0)])==1
    print(sex[sex.tolerance_percentage_points==.05].to_string(index=False))
    save(sex,"CK_percentages")


if __name__=="__main__":
    main(*sys.argv[1:4],Path(sys.argv[4]) if len(sys.argv)>4 else Path(__file__).with_name("results"))
