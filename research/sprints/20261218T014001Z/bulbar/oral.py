#!/usr/bin/env python3
"""W07c. Sensitivity to oral residue, quartile conventions and count averaging.
Source: PMDA K106, Table 2.7.6.2-4, printed pp. 61–62. Python 3.10+, stdlib.
Keep challenge.py alongside this file.
"""
from challenge import feasible, elevated


def joint(n, *ns):
    return max(0, sum(ns) - (len(ns) - 1)*n)


if __name__ == "__main__":
    # For the 10 mL count, each n=42 arm had median 2.0 and Q3 2.0.
    # With the conventional median and ordinary Q3, rank 21 in each arm
    # must exceed 1 even after generous allowance for display rounding.
    q3_high = 2.05
    med_low = 1.95
    x21 = 2*med_low - q3_high
    assert x21 > 1
    print(f"Lower bound for rank 21 in each 42-person arm: {x21:.2f}")
    repeat = [("pooled median only",42), ("two arm medians and Q3",44)]
    for grid in [1, 2]:
        fits = feasible("count_10", grid)
        count = min(elevated(fits))
        print("count step",1/grid,"conditional lower count",count)
        repeat.append((f"grid {1/grid}",count))
    assert repeat[-2][1] == 46
    # Pooled Q3 levels: oral 10.00, pharyngeal initial 10.00, sequence 5.00.
    for nlow in (63,62):
        for rule, above in repeat:
            print(f"each low >= {nlow} | {rule} | repeat >= {above}"
                  f" | joint two >= {joint(84,nlow,above)}"
                  f" | joint three >= {joint(84,nlow,nlow,above)}")
