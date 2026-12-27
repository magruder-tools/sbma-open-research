"""Bounds for aggregate differences across all maximum matchings. No pair keys saved."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
from itertools import permutations, combinations
from study import load, save, NAMES


def bounds(gap, ok, cost):
    """Return sharp min/max with no outcomes in the eligibility mask.

    Orient rows to be the smaller side. Add as many possible null partners as rows.
    Minimize unmatched count, then optimize the secondary quantity within that size.
    The penalty exceeds any change of the secondary objective over real pairs.
    """
    if gap.shape[0] > gap.shape[1]:
        gap, ok, cost = gap.T, ok.T, cost.T
    m, n = ok.shape
    def solve(objective, allowed):
        u = np.max(np.abs(objective)) if objective.size else 0.
        penalty = (2*m+1)*(u+1)
        C = np.full((m,n+m), penalty, dtype=float)
        C[:, :n] = np.where(allowed, objective, np.inf)
        r, c = linear_sum_assignment(C)
        return r[c<n], c[c<n]
    low, high = solve(gap,ok), solve(-gap,ok)
    simple = solve(cost,ok)
    k = len(low[0])
    assert k == len(high[0]) == len(simple[0])
    if not k:
        return 0, np.nan, np.nan, np.nan, np.nan
    # Restrict to maximum matchings of minimum total cost, measured in integer years squared.
    assert np.all(cost == np.rint(cost))
    sep = 2*k*np.max(np.abs(gap))+1
    bestlow, besthigh = [solve(cost*sep+s*gap,ok) for s in [1,-1]]
    for x in (bestlow, besthigh):
        assert len(x[0]) == k and cost[x].sum() == cost[simple].sum()
    return (k, *(np.mean(gap[z]) for z in [low, high, bestlow, besthigh]))


def self_test():
    rng = np.random.default_rng(337)
    for m, n in [(3,4), (5,3), (4,4)]:
        for _ in range(40):
            g = rng.integers(-10,11,(m,n))/10
            ok = rng.random((m,n))<.4
            cost = rng.integers(0,6,(m,n))
            k, *t = bounds(g,ok,cost)
            for size in range(min(m,n),-1,-1):
                scores = [(cost[list(a),list(b)].sum(),g[list(a),list(b)].sum())
                          for a in combinations(range(m),size) for b in permutations(range(n),size)
                          if ok[list(a),list(b)].all()]
                if scores:
                    assert k == size
                    if k:
                        best = min(v[0] for v in scores)
                        a = [x/k for _,x in scores]
                        b = [x/k for c,x in scores if c==best]
                        assert np.allclose(t, [min(a),max(a),min(b),max(b)])
                    break


def main(source, out):
    self_test()
    study,_ = load(source)
    rows = []
    for name in NAMES+['mean_SNAP']:
        q = study.loc[study[name].notna(), :]
        for cut in [49, 46]:
            hi, lo = q.loc[q.CAG>cut], q.loc[q.CAG<=cut]
            def diff(n):
                return np.subtract.outer(hi[n].to_numpy(), lo[n].to_numpy())
            age, dur, gap = abs(diff('age')), abs(diff('duration')), diff(name)
            for a,b in [(3,2),(2,1),(1,1),(0,0),(5,3),(3,100),(100,2)]:
                ok = (age<=a)&(dur<=b)
                z = bounds(gap,ok,age**2+dur**2)
                rows.append(dict(outcome=name, cut=cut, age_limit=a, duration_limit=b, higher=len(hi),
                                 lower=len(lo), candidate_edges=int(ok.sum()), pairs=z[0],
                                 min_gap=z[1], max_gap=z[2], closest_min=z[3], closest_max=z[4]))
    frame = save(out,'paired_bounds', rows)
    print(frame.query("age_limit == 3 and duration_limit == 2 and cut == 49")[
        ['outcome','pairs','min_gap','max_gap','closest_min','closest_max']].round(3).to_string(index=False))


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("Run with assertions on")
    main(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
