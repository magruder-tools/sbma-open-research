"""Read only aggregate regression lines in Fratta et al. 2014, Neurology.

python3 extract.py article.pdf figure4.jpg supplement.docx
An extracted image6.png may replace the DOCX. Add --write to save lines.tsv.
No markers are located, counted or fitted. Inputs must be the published exports.
"""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from PIL import Image
import pymupdf
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize

# First and last tick centers in the source images (left, right, bottom, top),
# numerical x and y spans, sign of slope in raster coordinates.
PDF = ((121.5, 620.5, 957.5, 548.5, 15, 1, -1),
       (828.5, 1402.5, 957.5, 507.5, 15, 60, 1),
       (1520.5, 2063, 957.5, 509.5, 1, 60, 1))
JPG = ((40, 206, 318, 182, 15, 1, -1),
       (275, 466, 318, 168.5, 15, 60, 1),
       (505.5, 685.5, 318, 169, 1, 60, 1))
E6 = ((87.5, 365.5, 313.5, 78.5, 15, 60, 1),
      (534.5, 810.5, 313.5, 72, 1, 60, 1))
HERE = Path(__file__).resolve().parent


def raster(content, expected, channels="L"):
    assert sha256(content).hexdigest() == expected, "Check image edition and tick centers"
    return np.asarray(Image.open(BytesIO(content)).convert(channels), dtype=float)


def trend(a, ticks, trim, method, blur, threshold):
    l, r, b, t, dx, dy, sign = ticks
    start, end = int(l + (r-l)*trim), int(r - (r-l)*trim)
    x = np.arange(start, end)
    xc = x.mean()
    edge = 4 if method == "peak" else 3
    top = int(t) + edge
    pixels = a[top:int(b)-edge, start:end]

    if method == "peak":
        # Project all ink along candidate angles. Score the darkest strip,
        # refine its position and angle against integrated, smoothed contrast.
        y, col = np.nonzero(pixels < threshold)
        centered = x[col] - xc
        candidates = []
        for angle in np.arange(.035, 1.3, .002)*sign:
            row = np.rint(y-angle*centered).astype(int)+600
            hist = np.bincount(row, minlength=1800)
            score = np.convolve(hist, [1,1,1], "same")
            i = score.argmax()
            candidates.append((score[i], i-600+top, angle))
        _, y0, guess = max(candidates)
        dark = gaussian_filter(1-a/255, blur)

        def objective(params):
            center, rise = params
            points = np.stack([center+rise*(x-xc)/100, x])
            return -map_coordinates(dark, points, order=1).mean()

        fit = minimize(objective, [y0, guess*100], method="Nelder-Mead",
                       options={"fatol":1e-8, "xatol":1e-6, "maxiter":2000})
        assert fit.success
        center, rise = fit.x
        m = rise/100
    else:
        # Separate estimator. Bound each pixel's influence and split its
        # weight between adjacent projection bins. No local optimization.
        density = np.minimum(1-pixels/255, .55)
        y, col = np.nonzero(density > .04)
        wt = density[y,col]
        centered = x[col] - xc
        kernel = [.2,.6,1,.6,.2] if a.shape[0]>500 else [.15,1,.15]
        candidates = []
        for angle in np.arange(.05, 1, .001)*sign:
            row = y-angle*centered+300
            k = row.astype(int)
            w = row-k
            hist = np.bincount(k, weights=wt*(1-w), minlength=1200)
            hist += np.bincount(k+1, weights=wt*w, minlength=1200)
            score = np.convolve(hist, kernel, "same")
            candidates.append((score.max(), angle, score.argmax()+top-300))
        _, m, center = max(candidates)

    slope = -m*(dy/dx)*(r-l)/(b-t)
    intercept = (20 if dy>1 else 0) + (b-center)*dy/(b-t) - slope*((40 if dx>1 else 0)+(xc-l)*dx/(r-l))
    return slope, intercept


def output(pdf, jpg, supp):
    with pymupdf.open(pdf) as source:
        refs = [e[0] for e in source[5].get_images() if e[2:4] == (2087,1071)]
        data = source.extract_image(refs[0])["image"]
    hi = raster(data, "742fc8722b279eee11f994a66d17b64129b04aaf5a8527318f1308a0b20b1515")
    lo = raster(jpg.read_bytes(), "81bc4d47db4d8d6449d868816345a178ad469d708e39faf138c3c23e6ebaa771")
    if supp.suffix.lower()==".docx":
        with ZipFile(supp) as z:
            data = z.read("word/media/image6.png")
    else:
        data = supp.read_bytes()
    colors = raster(data, "835ba3d5be9e5f681e30ba289e33a4d1527b6f4ffc403a5fe3c36f5b2927caf3", "RGB")
    result = ["source\tmethod\ttrim\tA_MX\tB_YX\tC_YM\tA0\tB0\tC0\tAC_over_B"]
    for source, a, axes, blur in (("pdf",hi,PDF,1.6), ("jpeg",lo,JPG,.65)):
        for trim in (.04,.10,.14,.20,.25):
            for method in ("peak","bounded"):
                (A,D),(B,E),(C,F) = [trend(a,t,trim,method,blur,150) for t in axes]
                result.append(f"{source}\t{method}\t{trim:.2f}\t" +
                              "\t".join(f"{v:.6f}" for v in (A,B,C,D,E,F,A*C/B)))
    black = colors[:,:,0]
    red = 255-np.ptp(colors, axis=2)
    for label, a in (("weakness",black),("handrail",red)):
        for trim in (.08,.15,.22):
            (B,E),(C,F) = [trend(a,t,trim,"peak",.8,205) for t in E6]
            result.append(f"{label}\tpeak\t{trim:.2f}\t\t{B:.6f}\t{C:.6f}\t\t{E:.6f}\t{F:.6f}\t")
    return "\n".join(result)+"\n"


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("pdf","jpg","supplement"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = output(args.pdf, args.jpg, args.supplement)
    path = HERE / "lines.tsv"
    if args.write:
        path.write_text(text)
    else:
        # Allow tiny differences in optimization and image decoding.
        found = text.strip("\n").splitlines()
        saved = path.read_text().strip("\n").splitlines()
        assert found[0]==saved[0] and len(found)==len(saved)
        for x,y in zip(found[1:],saved[1:]):
            a,b = x.split("\t"),y.split("\t")
            assert a[:3]==b[:3] and len(a)==len(b)
            for v,w in zip(a[3:],b[3:]):
                assert v==w or abs(float(v)-float(w)) < 1e-4
    print("Aggregate trends checked",len(text.splitlines())-1)
