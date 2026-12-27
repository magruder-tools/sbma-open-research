"""Ni et al. 2015, S1. Read the public workbook locally. Write aggregate estimates only.

Run with Python 3.12, numpy, pandas, scipy, xlrd. No patient rows are redistributed.
python study.py path/to/pone.0122279.s001.xls [directory-to-write-aggregates]
"""
import hashlib
from pathlib import Path
import sys
import xlrd
import numpy as np
import pandas as pd
from scipy.stats import t

HASH = '02da37a0d623db36f701ba77145d0b8eba64fb082aa4740bf5a06b9d645e76fd'
NAMES = ['median_CMAP', 'peroneal_CMAP', 'median_SNAP', 'ulnar_SNAP', 'sural_SNAP']
PUBLISHED = np.array([[6, 5.613], [2.655, 3.831], [6.723, 12.823],
                      [3.439, 6.339], [4.447, 8.658]])
VELOCITY = ['mCV_median', 'mCV_peroneal', 'sCV_median', 'sCV_ulnar', 'sCV_sural']


def load(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != HASH:
        raise ValueError('Input changed, please inspect before reusing')
    book = xlrd.open_workbook(str(path))
    def sheet(i, n):
        s = book.sheet_by_index(i-1)
        assert s.nrows == n+2
        dat = pd.DataFrame([s.row_values(k) for k in range(2, s.nrows)])
        assert dat.iloc[:, 0].is_unique
        return dat.iloc[:, 1:].apply(pd.to_numeric, errors='coerce')
    d = sheet(5, 87)
    d.columns = ['onset', 'age', 'duration', 'CAG'] + NAMES + VELOCITY
    f = sheet(1, 155).iloc[:, :4].copy()
    f.columns = ['CAG', 'onset', 'age', 'duration']
    for df in [d, f]:
        assert (df.age-df.onset == df.duration).all()
    assert d[NAMES].count().tolist() == [86,83,84,82,84]
    # A simple joint secondary summary on the same microvolt scale. Complete triples only.
    d['mean_SNAP'] = d[NAMES[2:]].mean(axis=1, skipna=False)
    return d, f


def terms(d):
    a, b, c = (d.age.to_numpy()-50)/10, (d.duration.to_numpy()-6)/5, d.CAG.to_numpy()
    return dict(const=np.ones(len(d)), age=a, dur=b, age2=a*a, dur2=b*b,
                ge47=(c >= 47).astype(float), gt49=(c > 49).astype(float), per5=(c-49)/5)


def model(d, y, exposure='gt49', adjust='dur age'):
    v = terms(d)
    x0 = np.column_stack([v['const']] + [v[k] for k in adjust.split()])
    X = np.column_stack((x0, v[exposure]))
    return fit(X, d[y].to_numpy())


def fit(X, y):
    """OLS, conventional and HC3 intervals, exact leave-one-out using the hat diagonal."""
    df = len(y)-X.shape[1]
    assert np.linalg.matrix_rank(X) == X.shape[1] and np.isfinite(y).all()
    A = np.linalg.solve(X.T @ X, X.T)
    b = A @ y
    resid = y-X@b
    press = resid / (1-(X*A.T).sum(axis=1))
    se = np.sqrt(np.sum(A[-1]**2)*(resid@resid)/df)
    hc3 = np.linalg.norm(A[-1]*press)
    crit = t.ppf(.975, df)
    x0 = X[:, :-1]
    B = np.linalg.pinv(x0)
    press0 = (y-x0@(B@y))/(1-(x0*B.T).sum(axis=1))
    r0, r1 = np.sqrt((press0**2).mean()), np.sqrt((press**2).mean())
    # Rank-one deletion formula. Positive gain means lower prediction error when included.
    omit = b[-1]-A[-1]*press
    return dict(n=len(y), beta=b[-1], ordinary_se=se, ordinary_p=2*t.sf(abs(b[-1]/se),df),
                hc3_se=hc3, lo=b[-1]-crit*hc3, hi=b[-1]+crit*hc3,
                hc3_p=2*t.sf(abs(b[-1]/hc3), df), rmse0=r0, rmse1=r1, gain_pct=100*(1-r1/r0),
                min_loo=omit.min(), max_loo=omit.max())


def save(out, name, records):
    out.mkdir(exist_ok=True, parents=True)
    frame = pd.DataFrame(records)
    frame.to_csv(out/(name+'.csv'), index=False, float_format='%.10g')
    return frame


def run(p, out):
    d, f = load(p)
    ages = []
    for frame, tag in [(f, 'all'), (d, 'nerve')]:
        for y in ['onset', 'age', 'duration']:
            ages.append(dict(cohort=tag, outcome=y, mean=frame[y].mean(),
                             **fit(np.column_stack((np.ones(len(frame)), frame.CAG)), frame[y].values)))
    save(out, 'timing', ages)
    summary, adjusted = [], []
    for k, name in enumerate(NAMES+['mean_SNAP']):
        q = d[d[name].notna()].copy()
        high = q.CAG>49
        base = model(q, name, 'gt49', 'dur')
        # ANCOVA adjusted means at the complete cases' own duration mean.
        means = q[name].mean()+base['beta']*(np.array([0,1])-high.mean())
        if k < 5:
            assert np.max(abs(means-PUBLISHED[k])) < .000501
        both = model(q, name, 'gt49', 'dur age')
        age_delta = model(q, 'age', 'gt49', 'dur')['beta']
        # Verify the omitted-variable identity using an independently fitted age coefficient.
        X = np.column_stack((np.ones(len(q)), high, q.duration, q.age))
        age_slope = np.linalg.lstsq(X, q[name], rcond=None)[0][-1]
        assert abs(base['beta']-both['beta']-age_slope*age_delta)<1e-8
        summary.append(dict(outcome=name, n_low=sum(~high), n_high=sum(high), zero=sum(q[name]==0),
                            mean=q[name].mean(), sd=q[name].std(), low=means[0], high=means[1],
                            delta=base['beta'], p=base['ordinary_p'], age_delta=age_delta,
                            age_slope=age_slope, age_component=age_slope*age_delta, adjusted=both['beta'],
                            attenuation_pct=100*(1-both['beta']/base['beta'])))
        for exposure in ['gt49', 'per5', 'ge47']:
            for adj in ['', 'dur', 'age', 'dur age', 'dur age age2', 'dur age age2 dur2']:
                adjusted.append(dict(outcome=name, exposure=exposure, adjust=adj or 'none',
                                     **model(q, name, exposure, adj)))
    tab = save(out, 'reproduce', summary)
    eff = save(out, 'coefficients', adjusted)
    print(tab[['outcome','delta','age_delta','adjusted','attenuation_pct']].round(3).to_string(index=False))
    print(eff.query("adjust == 'dur age' and exposure != 'ge47'")[
          ['outcome','exposure','beta','lo','hi','hc3_p','gain_pct']].round(4).to_string(index=False))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to verify input and published values')
    run(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
