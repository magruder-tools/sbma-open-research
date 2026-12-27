"""Age eligibility sensitivity. Uses only Sheet5. No identifiers are output."""
from pathlib import Path
import sys
from study import load, save
import numpy as np


def run(p,out):
    d,_ = load(p)
    q = d[d.sural_SNAP.notna()]
    z = q.sural_SNAP.to_numpy()
    a = q.age.to_numpy()  # age at genetic diagnosis, a proxy
    assert (len(z), sum(z < 6), sum(z == 6), sum(z == 0)) == (84,59,1,3)
    print('If numerator 44 is eligible and <6, eligible denominator at most',
          44+sum(z>=6), 'and fraction at least', 44/(44+sum(z>=6)))
    rows=[]
    for cutoff in [59,60]:
        for tolerance in [0,1,2,3,5]:
            yes, maybe = (a+tolerance<=cutoff), (a-tolerance<=cutoff)
            for low,operator in [(z<6,'<6'),(z<=6,'<=6')]:
                l1,l2 = sum(yes&low),sum(maybe&low)
                h1,h2 = sum(yes&~low),sum(maybe&~low)
                rows.append(dict(max_age=cutoff, tolerance=tolerance, low_rule=operator,
                                 low_min=l1, low_max=l2, eligible_min=l1+h1, eligible_max=l2+h2,
                                 fraction_min=l1/(l1+h2), fraction_max=l2/(l2+h1),
                                 possible_44=l1<=44<=l2,
                                 possible_44_of_84=l1<=44<=l2 and h1<=40<=h2))
    frame=save(out,'age_threshold',rows)
    assert not np.any(frame.possible_44_of_84)
    print(frame[(frame.tolerance==0)&(frame.low_rule=='<6')][
          ['max_age','low_min','eligible_min','fraction_min']].round(4).to_string(index=False))


if __name__=='__main__':
    run(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
