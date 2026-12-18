"""Post hoc scale check from Kawase et al. 2025 Table 1, PMID 41342137."""
for group,t,l,x in [('SBMA',28.2,5.4,158.5),('Healthy comparison',23.5,4.2,110.6)]:
    # If the same samples were used for all three means, covariance with divisor n equals
    # the mean product minus the product of means. Use full half-decimal rounding intervals.
    print(group, 'SI product covariance, nominal and rounding range',
          *(round(v,5) for v in (x-t*l,x-.05-(t+.05)*(l+.05),x+.05-(t-.05)*(l-.05))))
