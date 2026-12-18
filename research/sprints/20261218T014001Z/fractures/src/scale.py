"""B08d and B08g. Public aggregate labels, reported mean changes and coding checks."""
from phase import fr,f,cols,save
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

# K102 PDF 36. Values are people with fracture terms, osteoporosis, either, fracture codes.
pools={'48_active':(142,4,2,6,4),'48_placebo':(141,4,1,5,4),
       'all_active':(240,33,7,36,42),'11_placebo':(42,2,0,2,2)}
rows=[]
for label,(N,x,y,u,e) in pools.items():
    b=x+y-u
    assert 0<=b<=min(x,y) and max(x,y)<=u<=N
    rows.append([label,N,x,e,y,u,b,x-b,y-b,N-u])
save('overlap','pool N any_fracture codes any_osteoporosis union both fracture_only osteoporosis_only neither',rows)
# K103 Appendix 3 PDF 7. Event terms for which relation could not be excluded.
poss={'tibia':(3,3),'fibula':(2,2),'foot':(2,2),'ankle':(1,2),'humerus':(1,1),'rib':(1,1),'vertebral_compression':(1,1)}
rows=[]
for k,r in fr.items():
    x,y=r[7]
    a,b=poss.get(k,(0,0))
    assert x>=a and y>=b and y-b>=x-a
    rows.append([k,x,y,a,b,y-b])
assert [sum(z[j] for z in rows) for j in [2,3,4,5]]==[42,11,12,30]
save('related','term people_all events_all people_possible events_possible events_other',rows)

# K102 PDF 43–44 means g/cm², change is the reported percentage, not recomputed from group means.
baseline={'early':1.0639,'delayed':1.0867,'11_active':1.0874,'11_placebo':1.0621}
bmd=[('early',48,1.0056,-5.51),('delayed',48,1.0844,-.18),('early',144,.9581,-10.06),('delayed',144,1.0179,-7.04),
     ('11_active',24,1.0552,-2.76),('11_placebo',24,1.0700,.79),('11_active',48,1.0278,-5.32),('11_placebo',48,1.0655,.32)]
rows=[]
for g,w,m,t in bmd:
    rows.append([g,w,baseline[g],m,t,100*(m/baseline[g]-1)])
save('density','group nominal_week baseline_mean visit_mean reported_mean_pct ratio_of_means_pct',rows)
# Exploratory exact tests. Pooled cumulative association has no temporal interpretation.
rows=[]
for name,t in [('randomized_fracture',[[4,138],[4,137]]),('randomized_broad',[[6,136],[5,136]]),
               ('fracture_by_osteoporosis_active',[[4,3],[29,204]])]:
    q=odds_ratio(t)
    lo,hi=q.confidence_interval()
    f=fisher_exact(t)
    rows.append([name,*t[0],*t[1],f.statistic,q.statistic,lo,hi,f.pvalue])
save('tables','comparison a b c d sample_OR conditional_OR ci_lower ci_upper Fisher_two_sided',rows)
