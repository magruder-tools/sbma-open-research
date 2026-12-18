"""P09, P28, P29, P37, P38. Counts, plot calibration and design checks.

python analyze.py paper.pdf supplement.pdf data.xlsx [results-dir]
Poppler pdfimages, Python 3.12, numpy, scipy, pandas, openpyxl, Pillow.
The PCA outputs contain counts and aggregate centering errors only.
"""
import argparse
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import (label, center_of_mass, binary_closing, binary_erosion,
                           maximum_filter, distance_transform_edt)
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.stats import t

HASHES = ["95e776dad7d573e8ab7dd588668471d3cd8799d0656db723f48acc397fffb7df",
          "5064f9b4bf94f43d4187ca000c120be397974da3f4d8d238ad2fa3a6284eee83",
          "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"]
NAMES = ["NIH","UCL","Nido_comparison","UCL_1536"]
BOUNDS = [(935,1500,40,470),(935,1495,638,1117),(1185,2080,122,835),(800,1428,20,560)]
NIDO_LABELS = ("TPM3 MYL3 MYOM3 ACTN2 CSRP3 CORO6 NGRN HSPA2 CA3 MYBPC1 TTN MB "
               "DTNB NOS1 DUSP29 DMD SORBS1 FABP3 MYOM2 HSPB6 CHCHD10 MYL11 "
               "USP28 EDA2R IDI2 KLHL41 NEB MYBPC2 NDUFS6 MEGF10 MYL1 RBFOX3 "
               "THOP1 ENO3 PHOSPHO1 GOT1 CAPN3 ART3 RGMA MSTN").split()
# Approximate colored-protein endpoints traced from the ten leader lines in S1B.
# Last column records the star category in S1C, also checked against the image.
S1 = {"ART3":(1017.,108.,4),"RGMA":(1052.,267.,4),"CA3":(1244.,333.,4),
      "HSPB6":(1187.,403.,2),"MB":(1201,426.,2),"NOS1":(1186,438.,2),
      "MSTN":(1030.,440.,1),"EDA2R":(1168,446.,1),"MEGF10":(1153,456.,2),
      "PHOSPHO1":(1141,471.,1)}


def save(rows, name):
    pd.DataFrame(rows).to_csv(args.out / (name+".csv"), index=False, float_format="%.12g")


def read():
    for p, h in zip([args.paper,args.supp,args.xlsx], HASHES):
        assert sha256(p.read_bytes()).hexdigest() == h
    images = []
    for source, page in [(args.paper,4),(args.paper,6),(args.supp,1)]:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
            prefix = Path(tmp)/"plot"
            subprocess.run(["pdfimages","-png","-f",str(page),"-l",str(page),
                            str(source),str(prefix)], check=True)
            with Image.open(str(prefix)+"-000.png") as im:
                data = np.asarray(im.convert("RGB"))
            if page == 1:
                with Image.open(str(prefix)+"-001.png") as mask:
                    alpha = np.asarray(mask).astype(float)[:,:,None]/255.
                data = np.rint(data*alpha+255*(1-alpha)).astype("uint8")
            images.append(data)
    assert [x.shape[:2] for x in images] == [(2033,1662),(1786,2107),(1341,1428)]
    z = pd.read_excel(args.xlsx,sheet_name="Fig2 B.D+Fig3",header=1)
    z["row"] = z.index+3
    z["logp"] = -np.log10(z.padj)
    z["raw"] = -np.log10(z.P)
    panel = pd.read_excel(args.xlsx,sheet_name="Fig4",header=1)
    names = set(panel[panel.Study.eq("NIH")].Protein)
    assert names == {"MYLPF" if v=="MYL11" else v for v in NIDO_LABELS}
    return [images[0],images[0],images[1],images[2]], z


def panel_masks(images):
    pre = [images[0][:475,:700].copy(), images[1][578:1130,:700].copy(),
           images[2][:860,:1050].copy(), images[3][:620,:690].copy()]
    # Exclude legends and any residual headers.
    pre[0][:95,530:] = 255
    pre[1][:106,535:] = 255
    pre[2][:110,:185] = 255
    pre[3][:108,490:] = 255
    return pre


def pca_center(im):
    # Axes at component score zero are black dashed lines.
    def peak(values):
        lo,hi = len(values)//3,4*len(values)//5
        idx = np.flatnonzero(values[lo:hi] > .65*max(values[lo:hi]))+lo
        return np.average(idx, weights=values[idx])
    dark = im.max(axis=2)<100
    return np.array([peak(dark.sum(0)),peak(dark.sum(1))])


def glyph_stats(dist, erosion, double):
    lbl,n = label(dist > erosion,structure=np.ones((3,3)))
    sizes = np.bincount(lbl.ravel())
    assert len(sizes) == n+1
    big = sizes[1:].argmax()+1
    keep = (sizes>=7) & (np.arange(n+1)!=big) & (np.arange(n+1)!=0)
    multiplier = 1+(sizes/np.median(sizes[keep])>=double).astype(int)
    weights = (keep*multiplier)/sizes
    # One aggregate spatial moment per group. No individual point coordinates.
    origin = np.array(center_of_mass(weights[lbl])[::-1])
    return (int(sum(keep)), int(sum(keep*multiplier)), origin,
            np.array(center_of_mass(lbl==big)[::-1]))


def pca(images):
    rows, details = [], []
    ratios = [[(15,15)],[(12,49),(14,49),(11,48),(12,19)],[(27,10),(27,9)],[(12,12)]]
    for j,(name,im) in enumerate(zip(NAMES,panel_masks(images))):
        origin = pca_center(im)
        r,g,b = im.astype(int).transpose((2,0,1))
        masks = [(g-r>72)&(g-b>13)&(b-r>45), (r-g>76)&(g-b>47)&(r-b>160)]
        for closing in [3,4,5]:
            dist = [distance_transform_edt(binary_closing(mask,np.ones((closing,closing))))
                    for mask in masks]
            for erosion, double in product([2.1,2.3,2.9,3.1],[1.55,1.7,1.9]):
                groups = [glyph_stats(x,erosion,double) for x in dist]
                counts = [x[1] for x in groups]
                gap = np.average([x[2] for x in groups],weights=counts,axis=0)-origin
                main = (closing,erosion,double) == (4,2.3,1.7)
                rows.append(dict(panel=name,main=main,closing=closing,erosion=erosion,
                    double_threshold=double,control_components=groups[0][0],case_components=groups[1][0],
                    control_estimate=counts[0],case_estimate=counts[1],
                    abs_x_error_pixels=abs(gap[0]),abs_y_error_pixels=abs(gap[1])))
                if main:
                    for weights in ratios[j]:
                        for marker,k in [("all_small",2),("large_only",3)]:
                            residual = np.average([x[k] for x in groups],weights=weights,axis=0)-origin
                            details.append(dict(panel=name,markers=marker,weight_control=weights[0],
                                weight_case=weights[1],abs_x_error_pixels=abs(residual[0]),
                                abs_y_error_pixels=abs(residual[1])))
    data = pd.DataFrame(rows)
    base = data[data.main]
    assert base[["control_estimate","case_estimate"]].values.tolist() == [[15,15],[12,49],[27,10],[12,12]]
    assert base[["abs_x_error_pixels","abs_y_error_pixels"]].values.max() < .7
    save(rows,"PCA_sensitivity")
    save(details,"PCA_centering")


def design():
    # Aggregate normal-equation rank. Within-cell age variation contributes
    # a single age-only row. The case/control groups use Table 1 counts.
    groups = {"NIH_C":(15,58.7,7.3),"UCL_C":(12,59.4,10.7),"Nido_S":(9,61.7,4.0),
              "NIH_S":(15,57.6,7.8),"UCL_S":(19,60.8,9.3)}
    obs = ["NIH_C","UCL_C","Nido_S"]
    allsites = list(groups)
    def ranks(keys,extra,test):
        names = ["one","age"]+extra+[test]
        matrix = []
        within = 0.
        for key in keys:
            n,age,sd = groups[key]
            site,disease = key.split("_")
            fields = dict(one=1,age=age-60,case=int(disease=="S"),
                          NIH=int(site=="NIH"),UCL=int(site=="UCL"),
                          Nido=int(site=="Nido"),nido_case=int(key=="Nido_S"))
            matrix.append([np.sqrt(n)*fields[k] for k in names])
            within += (n-1)*sd**2
        matrix.append([0,np.sqrt(within)]+[0]*(len(names)-2))
        x = np.array(matrix,float)
        rank = np.linalg.matrix_rank(x)
        return dict(groups=" ".join(keys),terms=" ".join(names),target=test,columns=x.shape[1],
                    rank=rank,target_estimable=rank>np.linalg.matrix_rank(x[:,:-1]))
    entries = [ranks(obs,["UCL","Nido"],"case"),ranks(obs,["NIH","UCL"],"case"),
               ranks(obs,["UCL"],"case"),ranks(obs,["NIH"],"case"),ranks(obs,[],"case"),
               ranks(["NIH_C","Nido_S"],["Nido"],"case"),ranks(["UCL_C","Nido_S"],["Nido"],"case"),
               ranks(["NIH_C","Nido_S"],[],"case"),ranks(["UCL_C","Nido_S"],[],"case"),
               ranks(allsites,["UCL","Nido"],"case"),ranks(allsites,["UCL","Nido","case"],"nido_case")]
    assert [bool(r["target_estimable"]) for r in entries] == [
        False,False,True,True,True,False,False,True,True,True,False]
    save(entries,"design_ranks")


def ticks(im, horizontal, window, threshold):
    lo,hi,top,bot = window
    m = np.max(im,axis=2)<threshold
    counts = (m[top:bot,lo:hi].sum(axis=0) if horizontal else m[lo:hi,top:bot].sum(axis=1))
    idx = np.flatnonzero(counts>=2)
    return np.array([np.average(x+lo,weights=counts[x])
                     for x in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1) if len(x)])


def calibration(images):
    windows = [((930,1480,478,482),(30,466,921,925)),
               ((930,1490,1130,1134),(605,1120,918,922)),
               ((1180,2070,846,851),(105,814,1163,1169)),
               ((790,1425,572,578),(62,560,781,786))]
    rows, result = [], []
    for j,im in enumerate(images):
        x,y = [ticks(im,i==0,area,128 if j==3 else 125)
               for i,area in enumerate(windows[j])]
        assert len(x)==5 and len(y)==(4 if j==2 else 5)
        xt = np.linspace(-5,5,5)
        yt = np.arange(len(y))[::-1]*2.5
        sx,x0 = np.polyfit(xt,x,1)
        sy,y0 = np.polyfit(yt,y,1)
        rows.append(dict(panel=NAMES[j],x_zero=x0,x_per_log2=sx,y_zero=y0,y_per_neg_log10=sy,
                         max_x_tick_error=max(abs(sx*xt+x0-x)),max_y_tick_error=max(abs(sy*yt+y0-y))))
        result.append((x0,sx,y0,sy))
    save(rows,"ticks")
    return result


def peaks(im,j,threshold=3.5):
    x0,x1,y0,y1 = BOUNDS[j]
    r,g,b = im[y0:y1,x0:x1].astype(int).transpose((2,0,1))
    colors = [(r>145)&(r-g>120)&(r-b>120), (b>130)&(b-r>90)&(b-g>32)]
    out = []
    for mask,sign in zip(colors,[1,-1]):
        d = distance_transform_edt(mask)
        selected = (d==maximum_filter(d,7)) & (d>=threshold)
        segments,n = label(selected, np.ones((3,3)))
        if n:
            p = np.array(center_of_mass(selected,segments,range(1,n+1)))
            out += [dict(x=x+x0,y=y+y0,sign=sign) for y,x in p]
    return pd.DataFrame(out)


def discovery(images, cal, z):
    rows, examples = [], []
    for j in [0,1]:
        name = NAMES[j]
        data = z[z.Study.eq(name)].copy()
        p = peaks(images[j],j)
        x0,sx,y0,sy = cal[j]
        p["minus_log_P"] = (p.y-y0)/sy
        r,l = p.x.max(),p.x.min()
        high,low = data.Log2FoldChange.max(),data.Log2FoldChange.min()
        slope = (r-l)/(high-low)
        offset = l-slope*low
        subset = p[(p.minus_log_P>=3.5)&(p.x!=r)&(p.x!=l)]
        for mode,intercept,scale in [("ticks",x0,sx),("extrema",offset,slope)]:
            for outcome in ["logp","raw"]:
                prediction = np.column_stack((intercept+scale*data.Log2FoldChange,y0+sy*data[outcome]))
                dist,_ = cKDTree(prediction).query(subset[["x","y"]])
                # The reverse test counts high workbook rows lacking a visible peak.
                selected = (data[outcome]>3.5) & ~data.Log2FoldChange.isin([high,low])
                reverse,_ = cKDTree(p[["x","y"]]).query(prediction[selected])
                rows.append(dict(panel=name,calibration=mode,y_statistic=outcome,
                    x_origin=intercept,x_scale=scale,min_plot_on_ticks=(l-x0)/sx,
                    max_plot_on_ticks=(r-x0)/sx,min_sheet=low,max_sheet=high,
                    nonextreme_detected=len(subset),within_1px=sum(dist<1),within_3px=sum(dist<3),
                    median_distance=float(np.median(dist)),worst_distance=max(dist),
                    nonextreme_expected=sum(selected),expected_within_3px=sum(reverse<3)))
                if outcome == "logp":
                    for k in ["ART3","RGMA","EDA2R","HSPB6","TTN","CSRP3","Creatinine","CK"]:
                        w = data[data.Protein.eq(k)]
                        if w.empty:
                            continue
                        v = w.iloc[0]
                        distance = np.linalg.norm(p[["x","y"]].to_numpy()-
                            [intercept+scale*v.Log2FoldChange,y0+sy*v.logp],axis=1)
                        examples.append(dict(panel=name,mode=mode,protein=k,row=v.row,
                            beta_sheet=v.Log2FoldChange,nearest_detected_distance=min(distance)))
    save(rows,"volcano_checks")
    save(examples,"focal_positions")


def star_groups(im, threshold, size):
    # Separate nearby asterisks by erosion, then cluster symbols on the same line.
    m = np.max(im[1065:1280,116:],axis=2)<threshold
    m = binary_erosion(m,np.ones((size,size)))
    lbl,n = label(m,np.ones((3,3)))
    p = np.asarray(center_of_mass(m,lbl,range(1,n+1)))
    p = p[np.bincount(lbl.ravel())[1:]>(35 if size==1 else 13)]
    x,y = p[:,1],p[:,0]
    graph = (abs(x[:,None]-x)<18)&(abs(y[:,None]-y)<3)
    count,assign = connected_components(graph,directed=False)
    return [v for _,v in sorted((np.mean(x[assign==q]),int(sum(assign==q))) for q in range(count))]


def nido(images, cal, z):
    scores = star_groups(images[2],125,2)
    assert len(scores)==40 and [scores.count(k) for k in range(1,5)]==[3,12,3,22]
    for threshold,size in product([75,100,125,140],[2,3]):
        assert star_groups(images[2],threshold,size)==scores
    x0,sx,y0,sy = cal[2]
    tests = []
    for threshold in [2.5,3.,3.5,4.,4.5,5.]:
        p = peaks(images[2],2,threshold)
        p["logp"] = (p.y-y0)/sy
        tests.append(dict(radius_threshold=threshold,min_beta=(p.x.min()-x0)/sx,
                          max_beta=(p.x.max()-x0)/sx,peaks_ge2=sum(p.logp>=2),
                          peaks_ge3=sum(p.logp>=3),peaks_ge4=sum(p.logp>=4)))
    save(tests,"Nido_peak_sensitivity")
    max_seen = max(t["max_beta"] for t in tests)
    bounds = [max_seen, max_seen+.10, (max_seen+.10)*1.15, 2.5]
    names = ["MYLPF" if v=="MYL11" else v for v in NIDO_LABELS]
    f = z[z.Protein.isin(names)].pivot(index="Protein",columns="Study",values="Log2FoldChange").loc[names]
    rows = pd.DataFrame(dict(panel_label=NIDO_LABELS,workbook_label=names,stars=scores,
                             NIH=f.NIH.to_numpy(),UCL=f.UCL.to_numpy()))
    for k,v in zip(["visible","plus_010","plus_010_x115","fixed_250"],bounds):
        rows[k] = np.minimum(rows.NIH,rows.UCL)>v
    assert 1.8<max_seen<1.84 and sum(rows.plus_010)==15 and sum(rows.plus_010_x115)==10
    save(rows,"Nido_comparison")


def s1_star_counts(im):
    # Small glyphs in the star bands above boxplots. IDI2, NDUFS6 and THOP1
    # have #, # and ns lettering and are not used in this star check.
    result = {}
    for y,markers in [(737,{"CA3":155,"MB":353,"MEGF10":552,"NOS1":755,"HSPB6":957,
                           "EDA2R":1155,"PHOSPHO1":1353}),
                      (1027,{"MSTN":759,"RGMA":957,"ART3":1155})]:
        for marker,x in markers.items():
            m = im[y:y+12,x-18:x+18].max(axis=2)<120
            labels,n = label(m,np.ones((3,3)))
            result[marker] = int(sum(np.bincount(labels.ravel())[1:]>=5))
    return result


def replication(images,cal):
    x0,sx,y0,sy = cal[3]
    p = peaks(images[3],3,3.)
    stars = s1_star_counts(images[3])
    rows = []
    qmin = 1.0*np.sqrt(6*22/(11*(7.85**2+7.35**2)))
    qmax = 1.2*np.sqrt(6*22/(11*(7.75**2+7.25**2)))
    for key,(x,y,star) in S1.items():
        assert stars[key] == star, (key,star,stars[key])
        distance = np.linalg.norm(p[["x","y"]]-np.array([x,y]),axis=1)
        v = p.iloc[distance.argmin()]
        assert min(distance) < 1.5
        beta = (v.x-x0)/sx
        pval = 10**(-(v.y-y0)/sy)
        lo,hi = pval*10**(5/sy),pval*10**(-5/sy)
        cmin,cmax = [0,.01,.001,.0001,0][star],[1,.05,.01,.001,.0001][star]
        low_t,high_t = t.isf(cmax/2,22), t.isf(cmin/2,22)
        min_age_t = np.sqrt((low_t**2-qmax**2)*21/(22+qmax**2))
        max_age_p = 2*t.sf(min_age_t,21)
        assert pval <= max_age_p
        def needed_to_strengthen(target_p):
            # When the age-adjusted result must be stronger than the simple one,
            # find the minimal absolute residual correlation to reach it.
            if cmin == 0:
                return 0.
            target_t = t.isf(target_p/2,21)
            def f(r):
                q = np.clip(22*r/high_t, qmin, qmax)
                return (high_t+q*r)*np.sqrt(21/((22+q*q)*(1-r*r)))-target_t
            return 0. if f(0)>=0 else brentq(f,0,1-1e-7)
        upper_welch_p = 2*t.sf(t.isf(pval/2,22),11)
        rows.append(dict(marker=key,center_x=v.x,center_y=v.y,beta_plot=beta,
            beta_5px_radius=5/sx,P_plot=pval,P_lower_5px=lo,P_upper_5px=hi,
            stars=star,star_P_lower=cmin,star_P_upper=cmax,stars_overlap_5px=(cmin<=hi and lo<cmax),
            Pupper_x13=min(1,hi*13),Pupper_x40=min(1,hi*40),Pupper_x1536=min(1,hi*1536),
            max_P_after_age=max_age_p,min_abs_r_to_strengthen=needed_to_strengthen(pval),
            min_abs_r_strengthen_5px=needed_to_strengthen(hi),max_P_Welch=upper_welch_p))
    out = pd.DataFrame(rows)
    assert set(out.loc[out.Pupper_x1536<.05,"marker"]) == {"ART3","RGMA"}
    assert set(out.loc[~out.stars_overlap_5px,"marker"]) == {"MSTN","EDA2R"}
    save(out,"UCL_replication")


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["paper","supp","xlsx"]:
        parser.add_argument(name,type=Path)
    parser.add_argument("out",nargs="?",type=Path,default=Path(__file__).with_name("results"))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    images,z = read()
    design()
    cal = calibration(images)
    discovery(images,cal,z)
    nido(images,cal,z)
    replication(images,cal)
    pca(images)
    print("All checks passed.")
