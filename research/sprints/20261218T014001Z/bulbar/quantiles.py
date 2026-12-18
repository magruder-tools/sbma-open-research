#!/usr/bin/env python3
"""W09i | Unfiltered analysis plus order and coarse integer constraints."""
from nesting_check import fit
for stage in range(5):
    for arm in 'AP':
        print('stage',stage,'arm',arm,fit(arm,filtered=False,cutoffs=True,quarts=stage))
