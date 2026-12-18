"""P06, P13 and P14. Aggregate ROC, sensitivity to record weights and detection.

python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/jci.insight.176383.sd.pdf [results-dir]
Requires Poppler pdfimages, Python 3.12, numpy, scipy, pandas, openpyxl, Pillow.
Original PDF images are read into a temporary location and not exported.
"""
import hashlib
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import label, find_objects, binary_opening

XLSX = "d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703"
PDF = "5064f9b4bf94f43d4187ca000c120be397974da3f4d8d238ad2fa3a6284eee83"
# Published aggregate AUC labels for cross-checking. Order within each row left to right.
PROTEINS = ( "ACTN2 ART3 CA3 CAPN3 CHCHD10 CORO6 CSRP3 DMD DTNB DUSP29 "
             "EDA2R ENO3 FABP3 GOT1 HSPA2 HSPB6 IDI2 KLHL41 MB MEGF10 "
             "MSTN MYBPC1 MYBPC2 MYL1 MYL3 MYLPF MYOM2 MYOM3 NDUFS6 NEB "
             "NGRN NOS1 PHOSPHO1 RBFOX3 RGMA SORBS1 THOP1 TPM3 TTN USP28" ).split()
UCL = np.array([1,.993,1,.92,.933,.977,1,.812,.942,.977,
    .891,.969,1,.882,.901,.999,.943,.972,1,.921,
    .8,1,.997,.857,1,.983,.997,1,.79,.988,
    .838,.994,.915,.923,.873,.975,.827,.994,.927,.883])
NIH = np.array([.938,.973,.978,.942,.956,.996,.973,.991,.987,.978,
    .924,.924,.956,.84,.933,.96,.916,.964,.956,.822,
    .911,.982,.862,.956,.982,.924,.96,.956,.831,.929,
    .924,.924,.969,.964,.938,.956,.849,.969,.991,.911])
LABS = "ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH Glucose IGF1 Insulin Testosterone Triglycerides".split()


def read_figure(path):
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        base = Path(tmp)/"panel"
        subprocess.run(["pdfimages","-f","2","-l","2","-png",str(path),str(base)],check=True)
        with Image.open(str(base)+"-000.png") as image:
            assert image.size==(4252,2011)
            r,g,b = np.asarray(image.convert("RGB"),dtype=np.int16).transpose(2,0,1)
    red = (r-b>100) & (r-g>100)
    blue = (b-r>100) & (b-g>60)
    gray = (r==b) & (b==g) & (g>=220) & (g<=239)

    def lines(v,mincount):
        ix = np.flatnonzero(v>mincount)
        return np.array([(k.min()+k.max())/2 for k in np.split(ix,np.flatnonzero(np.diff(ix)>8)+1)])

    xs=lines(gray.sum(axis=0),1000).reshape(10,5)[:,[0,-1]]
    ys=lines(gray.sum(axis=1),2200).reshape(4,5)[:,[0,-1]]
    rectangles=[(*xs[i%10],*ys[i//10]) for i in range(40)]
    return red,blue,rectangles


def segments(mask,rectangles,vertical,mask_end=.81):
    """Read non-boundary line centers. Mask lower left where labels are printed."""
    raw=[]
    for i,(x0,x1,y0,y1) in enumerate(rectangles):
        startx, starty = int(x0)-4, int(y0)-4
        cell=mask[starty:int(y1)+5,startx:int(x1)+5].copy()
        cell[round(y0+.52*(y1-y0)-starty):,:round(x0+mask_end*(x1-x0)-startx)]=False
        pattern = np.ones((6,1),bool) if vertical else np.ones((1,10),bool)
        cells = binary_opening(cell,structure=pattern)
        for yb,xb in find_objects(label(cells)[0]):
            narrow=(xb.stop-xb.start) if vertical else (yb.stop-yb.start)
            if narrow>4:
                continue
            x=(xb.start+xb.stop-1)/2 + startx
            y=(yb.start+yb.stop-1)/2 + starty
            k=x-x0 if vertical else y1-y
            span=(x1-x0) if vertical else (y1-y0)
            if 2<k<span-2:
                raw.append([k,span,i])
    return np.asarray(raw)


def grid_errors(raw,d):
    k = raw[:,0]*d/raw[:,1]
    return abs(k-np.rint(k))*raw[:,1]/d


def heights(mask,rectangles,dx,dy,printed,halfwidth=2):
    """Read the area of each visible staircase using the midpoint of each x interval."""
    values=[]
    missing=0
    for i,(x0,x1,y0,y1) in enumerate(rectangles):
        step=[]
        for j in range(dx):
            mid = round(x0 + (j+.5)*(x1-x0)/dx)
            top = int(y0)-4
            bottom = round((y0+y1)/2) if j/dx<.75 else int(y1)+4
            line = mask[top:bottom,mid-halfwidth:mid+halfwidth+1].any(axis=1)
            idx = find_objects(label(line)[0])
            if not idx:
                # Blue segments obscured by red. The displayed AUC can check
                # whether the maximum possible integer area is necessary.
                missing += 1
                step.append(dy)
                continue
            ymid = (idx[0][0].start+idx[0][0].stop-1)/2 + top
            hf = dy*(y1-ymid)/(y1-y0)
            assert abs(hf-round(hf))*(y1-y0)/dy < 1
            step.append(round(hf))
        assert np.all(np.diff(step)<=0) and min(step)>=0 and max(step)<=dy
        assert abs(np.sum(step)/(dx*dy) - printed[i])<=.0005+1e-12
        assert abs((np.sum(step)-1)/(dx*dy)-printed[i])>.0005
        values.append(step)
    return np.asarray(values), missing


def weights(counts):
    """Uniform persons, then uniform observations within a person."""
    n=np.asarray(counts)
    return np.repeat(1/n,n)/len(n)


def bounds(h,cw,pw):
    """The smallest and largest weighted areas given the two sets of weights."""
    assert np.isclose(sum(cw),1) and np.isclose(sum(pw),1)
    assert np.all(np.diff(h)<=0)
    result=[]
    for descending in [False,True]:
        controls, cases = np.sort(cw), np.sort(pw)
        if descending:
            controls,cases=controls[::-1],cases[::-1]
        result.append(controls @ np.r_[0,np.cumsum(cases)][h])
    return np.clip(result,0,1)


def retained(h,n,v,w):
    """Sharp extremes when v of len(h) controls and w of n cases are retained."""
    s = h[::-1]
    lo = np.maximum(0,s[:v]-(n-w)).sum()
    hi = np.minimum(w,s[-v:]).sum()
    pair = np.array([lo,hi])/(v*w)
    assert np.allclose(pair,bounds(h,np.r_[np.ones(v)/v,np.zeros(len(h)-v)],
                                     np.r_[np.ones(w)/w,np.zeros(n-w)]))
    return pair


def verify_by_subsets(h,n,v,w):
    """Directly enumerate all control subsets and count feasible case wins by rank."""
    totals=[]
    by_rank=(np.arange(n)[:,None]<h[None,:]).astype(int)
    for keep in itertools.combinations(range(len(h)),v):
        wins=np.sort(by_rank[:,keep].sum(axis=1))
        totals.append([wins[:w].sum(),wins[-w:].sum()])
    return np.array([min(t[0] for t in totals),max(t[1] for t in totals)])/(v*w)


def auc_label_only(h,n,above,down):
    """Case count bounds using the full area without the order of the steps."""
    possible=[]
    for dc in range(n+1):
        dt=above-dc
        if 0<=dt<=len(h):
            lc,lt=n-dc,len(h)-dt
            fixed=lc*dt if down else dc*lt
            if fixed <= h.sum() <= fixed+dc*dt+lc*lt:
                possible.append(dc)
    return min(possible),max(possible)


def detection(h,n,above,down,keep_controls,keep_cases):
    """Conditional counts for a single common LOD on the raw ROC scale."""
    m=len(h)
    s=h[::-1]  # numbers of case wins, in order of most to least case-like control
    top=(m+n-above) if down else above
    top_controls = np.count_nonzero(s+np.arange(m)<top)
    top_cases = top-top_controls
    dc = n-top_cases if down else top_cases
    dt = m-top_controls if down else top_controls
    lc,lt=n-dc,m-dt
    assert dc+dt==above and min(dc,dt,lc,lt)>=0
    low = s.copy()
    if down:
        low[:lt]=0
    else:
        low[dt:]=dc
    fixed = int(low.sum())
    unknown = lc*lt
    a,b=auc_label_only(h,n,above,down)
    assert a<=dc<=b and fixed<=h.sum()<=fixed+unknown
    lower_h = low[::-1]
    submin = retained(lower_h,n,keep_controls,keep_cases)[0]
    assert np.isclose(submin,verify_by_subsets(lower_h,n,keep_controls,keep_cases)[0])
    return dict(cases_above=dc, controls_above=dt, cases_above_area_low=a,
        cases_above_area_high=b, auc_tied=(fixed+unknown/2)/(n*m),
        auc_below_worst=fixed/(n*m), auc_below_best=(fixed+unknown)/(n*m),
        auc_subset_below_worst=submin)


def run(book,pdf,out):
    assert __debug__
    for path,dig in [(book,XLSX),(pdf,PDF)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==dig
    out.mkdir(parents=True,exist_ok=True)

    def save(rows,name):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False,float_format="%.12g")

    raw=pd.read_excel(book,sheet_name="Fig2 B.D+Fig3",header=1)
    raw["row"]=raw.index + 3
    assert not raw.duplicated(["Study","Protein"]).any()
    discovery=raw[~raw.Protein.isin(LABS)]
    lod_rows=[]
    for site,df in discovery.groupby("Study"):
        n = 30 if site=="NIH" else 63
        def failing(d):
            z = df.AboveLOD*d/100
            return df.loc[abs(z-np.rint(z))>1e-8,"Protein"].tolist()
        low = min(range(1,101),key=lambda d:len(failing(d)))
        assert low==n
        assert set(failing(n))==({"SCRIB","IL6"} if site=="NIH" else {"TNF"})
        lod_rows.append(dict(site=site,n_proteins=len(df),smallest_best_grid=low,
            compatible=len(df)-len(failing(n)),exception_symbols=" ".join(sorted(failing(n)))))
    save(lod_rows,"detection_grid")

    red,blue,rect=read_figure(pdf)
    grid=[]
    tests=[]
    for site,mask,dx,dy,labels in [("UCL",red,14,49,UCL),("NIH",blue,15,15,NIH)]:
        for vertical,expected in [(True,dx),(False,dy)]:
            for end in [.81,.84]:
                segments_found=segments(mask,rect,vertical,mask_end=end)
                compatible=[d for d in range(2,81) if max(grid_errors(segments_found,d))<1]
                assert min(compatible)==expected
                errors=grid_errors(segments_found,expected)
                grid.append(dict(site=site,axis="x" if vertical else "y",text_mask_fraction=end,
                    segments=len(errors),panels=len(set(segments_found[:,2])),
                    min_grid=expected,max_pixel_error=errors.max(),
                    RMS_pixel_error=np.sqrt(np.mean(errors**2)),compatible_grids=" ".join(map(str,compatible))))
        for n0,n1 in [(12,19),(12,51),(14,49),(15,15)]:
            for credit in [1,2]:
                z=labels*n0*n1*credit
                fits=sum(abs(z-np.rint(z))<=.0005*n0*n1*credit+1e-10)
                tests.append(dict(site=site,cols=n0,rows=n1,half_credit_ties=(credit==2),
                    auc_labels_compatible=fits))
    save(grid,"roc_geometry")
    save(tests,"auc_lattice")
    u,miss_u=heights(red,rect,14,49,UCL)
    n,miss_n=heights(blue,rect,15,15,NIH)
    assert miss_u==0 and miss_n==309
    assert np.array_equal(heights(red,rect,14,49,UCL,1)[0],u)
    assert np.array_equal(heights(blue,rect,15,15,NIH,4)[0],n)
    print("AUC labels recovered",len(n),len(u),"NIH hidden heights",miss_n)

    # P13. All weighting exercises are conditional. No actual person identifiers or visits.
    ww=weights([1]*2+[2]*4+[3]*13)
    scenarios={"equal_case_14_controls":weights([1]*14),
               "equal_case_12_controls_two_pairs":weights([1]*10+[2]*2),
               "equal_case_12_controls_one_triple":weights([1]*11+[3])}
    subset=[]
    detect=[]
    for i,name in enumerate(PROTEINS):
        row=dict(protein=name,NIH_auc=n[i].sum()/225,UCL_auc=u[i].sum()/686)
        for ctrl in [12,14]:
            pair=retained(u[i],49,ctrl,19)
            assert np.allclose(pair,verify_by_subsets(u[i],49,ctrl,19))
            row[f"any_{ctrl}_19_low"],row[f"any_{ctrl}_19_high"]=pair
        for key,w in scenarios.items():
            row[key+"_low"],row[key+"_high"]=bounds(u[i],w,ww)
        subset.append(row)
        for site,h,ny,cutx,cuty in [("NIH",n[i],15,15,15),("UCL",u[i],49,12,19)]:
            obs=raw[raw.Protein.eq(name)&raw.Study.eq(site)].iloc[0]
            total=obs.AboveLOD*(len(h)+ny)/100
            assert abs(total-round(total))<1e-8
            above=round(total)
            down=obs.Log2FoldChange<0
            vals=detection(h,ny,above,down,cutx,cuty)
            if site=="NIH":
                # The opposite class assignment reverses the ranking direction
                # and transposes the table of favorable case-control comparisons.
                other=np.array([sum(h>=j) for j in range(1,ny+1)])
                swap=detection(other,ny,above,down,cutx,cuty)
                vals["cases_above_swapped_axes"]=swap["cases_above"]
                vals["auc_worst_swapped_axes"]=swap["auc_below_worst"]
            detect.append(dict(site=site,protein=name,source_row=obs.row,
                total_above=above,n_cases=ny,n_controls=len(h),decreased=down,**vals))
    subset=pd.DataFrame(subset)
    detect=pd.DataFrame(detect)
    save(subset,"rank_sensitivity")
    save(detect,"detection_sensitivity")
    screened = detect.groupby("protein").auc_subset_below_worst.min()>.90
    fully = (detect.total_above == detect.n_cases + detect.n_controls).groupby(detect.protein).all()
    assert screened.sum()==19 and set(screened[screened&fully].index)=={"HSPB6"}
    assert sum(subset.any_12_19_low>.8)==27 and sum(subset.any_12_19_low>.9)==22
    print("All 12 by 19 subsets, unweighted lower mean",subset.any_12_19_low.mean())
    print("Above .90 in both after subthreshold reordering",screened.sum())
    print("Fully above both limits",list(fully[fully].index))
    print("Also > .90",list(screened[screened&fully].index))


if __name__=="__main__":
    run(sys.argv[1],sys.argv[2],Path(sys.argv[3]) if len(sys.argv)>3 else Path(__file__).with_name("results"))
