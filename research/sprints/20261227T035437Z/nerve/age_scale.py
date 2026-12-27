"""Age sensitivity in rank and original units. All input values come from study.py
or published aggregate correlations. Do not assume that correlations transport across labs."""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from study import load, save, model, NAMES


def partial(yx, ya, xa):
    return (yx-ya*xa)/np.sqrt((1-ya*ya)*(1-xa*xa))


def main(source, out):
    d,_ = load(source)
    rows = []
    for name in NAMES+['mean_SNAP']:
        z = d[d[name].notna()]
        r = rankdata(z[[name,'CAG','age','duration']].to_numpy(),axis=0)
        rho = np.corrcoef(r.T)
        yx,ya,xa = rho[0,1],rho[0,2],rho[1,2]
        agepartial = partial(yx,ya,xa)
        def residual(cov):
            A = np.column_stack((np.ones(len(z)),r[:,cov]))
            return np.corrcoef((r[:,:2]-A @ np.linalg.lstsq(A,r[:,:2],rcond=None)[0]).T)[0,1]
        assert np.isclose(residual([2]),agepartial)
        # Detrend each response by an externally specified constant age slope.
        # Zero adjusted contrast occurs at (duration-adjusted gap)/(group age contrast).
        effect = model(z,name,'gt49','dur')['beta']
        age_gap = model(z,'age','gt49','dur')['beta']
        break_even = effect/age_gap
        assert abs(model(z.assign(corrected=z[name]-break_even*z.age),
                         'corrected','gt49','dur')['beta'])<1e-10
        rows.append(dict(outcome=name,n=len(z),rho_repeat=yx,rho_age=ya,rho_repeat_age=xa,
                         partial_age=agepartial,partial_duration=residual([3]),
                         partial_both=residual([2,3]),zero_slope_per_decade=10*break_even,
                         half_slope_per_decade=5*break_even,group_age_gap=age_gap))
    frame=save(out,'age_scale',rows)
    print(frame[['outcome','rho_repeat','rho_age','rho_repeat_age','partial_age','partial_both',
                 'zero_slope_per_decade']].round(3).to_string(index=False))
    # Rhodes et al. 2009, Supplementary Table 1, Average SNAP, printed to 2 decimals.
    # This is an implied threshold if measured in the same sample, not an estimate.
    print('NIH threshold', .28/-.67, 'range with rounding,',
          sorted([.285/-.665,.275/-.675]))
    print('Implied NIH partial r, if repeat vs age = -0.2, -0.4 or -0.6:',
          [round(partial(.28,-.67,x),3) for x in [-.2,-.4,-.6]])


if __name__=='__main__':
    main(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
