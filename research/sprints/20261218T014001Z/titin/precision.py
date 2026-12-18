"""P45. Aggregate box checks and nominal operating points from precomputed ROC area."""
from pathlib import Path
from io import BytesIO
from hashlib import sha256
from math import log, exp, sqrt, ceil
from statistics import NormalDist
from subprocess import check_output
import sys
sys.dont_write_bytecode=True
from roc import KAKEN
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import beta


def boxes(pdf):
    assert sha256(Path(pdf).read_bytes()).hexdigest()==KAKEN
    raw=check_output(["pdftoppm","-f","4","-l","4","-r","330","-singlefile",
       "-x","418","-y","495","-W","1300","-H","560","-png",str(pdf)])
    im=np.asarray(Image.open(BytesIO(raw)).convert("L"))
    assert im.shape==(560,1300)
    # Locate the seven numerical y-axis labels. The source has a baseline
    # but no unambiguous centers for ticks beside the printed digits.
    ys=np.flatnonzero((im[45:554,48:117]<90).sum(axis=1)>3)+45
    centers=np.array([g.mean() for g in np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)])
    assert len(centers)==7
    slope,origin=np.polyfit(np.arange(600,-1,-100),centers,1)
    axis=525+np.flatnonzero((im[525:542,900:1250]<128).mean(axis=1)>.9).mean()
    rows=[]
    for label,x0,x1,ranges in [
        ("ALS",505,631,[(521,527),(514,521),(494,501)]),
        ("SBMA",1022,1148,[(441,447),(388,397),(339,346)])]:
        marks=[]
        for start,end in ranges:
            dark=(im[start:end,x0:x1]<192).mean(axis=1)
            indices=np.where(dark>.9)[0]
            assert len(indices)>0
            marks.append(start+indices.mean())
        for anchor,offset in [("horizontal_axis",axis),("digit_centers",origin)]:
            q1,median,q3=(np.array(marks)-offset)/slope
            mean=27.2 if label=="ALS" else 190.7
            rows.append(dict(group=label,zero=anchor,calibration_pixels_per_100=-100*slope,
                 origin_pixels=offset,lower_edge=q1,central_line=median,upper_edge=q3,
                 reference_value=mean,reference_minus_central=mean-median,
                 pixel_separation=abs(mean-median)*abs(slope)))
    return pd.DataFrame(rows)


def shapes(s):
    # Illustrative sensitivity, assumes lognormal groups. The means are from
    # distinct descriptions and overlap between the ROC and box is unknown.
    z=NormalDist().inv_cdf(.75)
    for anchor,g in s.groupby("zero"):
        q=g.set_index("group")
        a,b=q.loc["ALS"],q.loc["SBMA"]
        for method in ["central_and_width","mean_and_width","mean_and_central",
                       "ALS_mean_and_central_SBMA_mean_SD"]:
            def moments(row):
                sd=log(row.upper_edge/row.lower_edge)/(2*z)
                loc=log(row.central_line)
                if method=="mean_and_width":
                    loc=log(row.reference_value)-sd**2/2
                if method in {"mean_and_central","ALS_mean_and_central_SBMA_mean_SD"}:
                    sd=sqrt(2*log(row.reference_value/row.central_line))
                if method=="ALS_mean_and_central_SBMA_mean_SD" and row.name=="SBMA":
                    sd=sqrt(log(1+(100.5/190.7)**2))
                    loc=log(row.reference_value)-sd**2/2
                return loc,sd
            ma,sa=moments(a)
            mb,sb=moments(b)
            area=NormalDist().cdf((mb-ma)/sqrt(sa**2+sb**2))
            yield dict(zero=anchor,hypothetical_model=method,ALS_log_SD=sa,
               SBMA_log_SD=sb,model_ALS_mean=exp(ma+sa**2/2),
               model_SBMA_mean=exp(mb+sb**2/2),model_AUC=area)


def points(area):
    # For k false positives set the threshold at the (n-k)th ascending
    # control score, classifying only strictly greater values as cases.
    # This is a legitimate order-statistic calculation only if the marker and
    # its direction were fixed outside these independent continuous samples.
    d=pd.read_csv(area)
    n=int(d.x_width.sum())
    m=69
    assert n==50 and d.area_loss_pairs.sum()==82
    for spec in [90,95,98,100]:
        k=n*(100-spec)//100
        j=np.searchsorted(np.cumsum(d.x_width),k,side="right")
        success=m-int(d.iloc[j].y_deficit)
        for tests in [1,8]:
            alpha=.05/tests
            yield dict(tests=tests,target_specificity_percent=spec,
                      control_false_positive_count=k,
                      true_positive_count=success,empirical_specificity=1-k/n,
                      empirical_sensitivity=success/m,
                      lower_specificity=beta.ppf(alpha,n-k,k+1),
                      lower_sensitivity=beta.ppf(alpha,success,m-success+1),
                      controls_for_zero_errors_lower_95=ceil(log(alpha)/log(.95)))


def main(pdf,out):
    out.mkdir(parents=True,exist_ok=True)
    b=boxes(pdf)
    for label,data in [("boxes",b),("shapes",list(shapes(b))),
                       ("operating_points",list(points(out/"area.csv")))]:
        s=pd.DataFrame(data)
        print(s.to_string(index=False))
        s.to_csv(out/(label+".csv"),index=False,float_format="%.13g")


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name("results"))
