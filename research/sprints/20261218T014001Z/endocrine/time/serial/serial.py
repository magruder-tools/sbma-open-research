"""H04g-i. Published summaries only. Optional argument is the Exeter pre-proof."""
from math import sqrt
from itertools import product
from pathlib import Path
import csv
import hashlib
import sys

DEST = Path(__file__).resolve().parent
# Rounded readings from the center line and downward cap, in PDF points.
# Keys give elapsed minutes, first LH then testosterone.
# Order: 0%, -60%, +20%, center, cap.
POINTS = {
    460: [(100.53, 231.26, 56.91, 139.59, 209.75),
          (352.61, 483.04, 309.16, 384.93, 440.98)],
    480: [(100.53, 231.26, 56.91, 129.86, 223.83),
          (352.61, 483.04, 309.16, 376.12, 432.62)],
}


def verify(path):
    import pymupdf
    buf = Path(path).read_bytes()
    assert hashlib.sha256(buf).hexdigest() == '1289aca6c3ea11c996c801dea7d092f359610e316517b8d58ec9aabdda9fc09b'
    doc = pymupdf.open(stream=buf, filetype='pdf')
    a = doc[28].get_drawings()
    for minute, values in POINTS.items():
        for j, recorded in zip((22, 139), values):
            line = a[j]['items']
            assert len(line) == 48
            t0, t8 = line[0][2].x, line[-1][2].x
            k = min(range(len(line)), key=lambda i: abs(480*(line[i][2].x-t0)/(t8-t0)-minute))
            p = line[k][2]
            assert abs(480*(p.x-t0)/(t8-t0) - minute) < 0.5
            assert abs(a[j+k]['rect'].y0 - p.y) < .03
            observed = [a[j-h]['rect'].y0 for h in [1,9,2]] + [p.y, a[j+k]['rect'].y1]
            print(minute, j, [round(z, 3) for z in observed])
            assert max(abs(x-y) for x,y in zip(recorded, observed)) < .006


def bound(minutes, jitter=0., sd_scale=1., n=26., factor=None):
    # Independently relax the signs of each reading including both scale ticks.
    # For these data all means below 1 and caps below centers physically on the page.
    mu, sd, low = [], [], []
    for zero, bottom, top, mid, bar in POINTS[minutes]:
        small, large = ((bottom-top+x*2*jitter)/.8 for x in (-1,1))
        low.append(1-(mid-zero+2*jitter)/small)
        mu.append(1-(mid-zero-2*jitter)/large)
        sd.append((bar-mid+2*jitter)/small*sd_scale)
    radius = ((n-1)/n if factor is None else factor)*sd[0]*sd[1]
    return dict(minute=minutes, jitter=jitter, lh=mu[0], testosterone=mu[1],
                sd_lh=sd[0], sd_testosterone=sd[1],
                lower=max(0, low[0]*low[1]-radius), upper=mu[0]*mu[1]+radius)


def shared(b, miss_lh, miss_t):
    # Different endpoint ns within a common cohort of 26.
    # Cauchy on vectors restricted to the observed intersection. Total squared
    # norm over the full margin bounds each restricted norm from above.
    a, c = 26-miss_lh, 26-miss_t
    m = 26-miss_lh-miss_t
    sx2 = a*b['lh']**2+(a-1)*b['sd_lh']**2
    sy2 = c*b['testosterone']**2+(c-1)*b['sd_testosterone']**2
    q = sqrt(sx2*sy2)/m
    # Equal marginal length also allows arbitrary matching of leftovers.
    # Nonnegativity bounds the overlap sum by the sum after completion.
    if a == c:
        q = min(q, (a*b['lh']*b['testosterone']+(a-1)*b['sd_lh']*b['sd_testosterone'])/m)
    return dict(n_lh=a, n_t=c, overlap_at_least=m, safe_upper=q)


def write(name, records):
    with (DEST / name).open('w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(records[0]))
        out.writeheader()
        for row in records:
            out.writerow({k:round(v,8) if type(v)==float else v for k,v in row.items()})


if __name__ == '__main__':
    if len(sys.argv) > 1:
        verify(sys.argv[1])
    main = bound(480)
    assert main['upper'] < .9
    values = []
    for label, spec in [
        ('460 SD',bound(460)), ('480 SD',main), ('480 population SD',bound(480,factor=1)),
        ('480 plus or minus .5 pt each',bound(480,.5)),
        ('480 plus or minus 1 pt each',bound(480,1)),
        ('480 hypothetical 95pct half width t25',bound(480,sd_scale=sqrt(26)/2.05954)),
        ('480 hypothetical SEM',bound(480,sd_scale=sqrt(26)))]:
        values.append({'scenario':label,**spec,
                       'T_t25_half_width':spec['sd_testosterone']*2.05954/sqrt(26)})
    write('bounds.csv',values)
    write('overlap.csv',[shared(main,i,j) for i,j in product(range(5),repeat=2)])
    for base,day,change in [(3.50,2.97,-.54),(22.66,20.67,-2.32)]:
        print('S3 or S5, printed vs implied change if first omitted at equal n=48',
              change,(day-base)*48/47)
