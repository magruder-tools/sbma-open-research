"""Cross-check single-predictor fits by subtraction, without a model-fitting library."""
import csv,math,sys
from pathlib import Path
d=Path(sys.argv[1])
def rows(k):
    with (d/f'x12_{k}.csv').open() as f:return list(csv.DictReader(f))
for less in ['True','False']:
    genes=[r for r in rows('expression') if r['old']=='False' or less=='False']
    assert len(genes)==(40 if less=='True' else 49)
    for group in ['D','T']:
        x=[float(r[group]) for r in genes]
        y=[float(r['W']) for r in genes]
        sxy=math.fsum(a*b for a,b in zip(x,y))
        sxx=math.fsum(a*a for a in x)
        match=lambda r:r['exclude_inspected']==less and r['target']=='W' and r['source']==group and r['loss']=='ols' and r['mn_rule']=='mn1' and r['mn_limit']=='1' and r['min_enrichment']=='10'
        scale,=[v for v in rows('scale') if match(v)]
        errors,=[v for v in rows('fit') if match(v)]
        check=lambda a,b:math.isclose(a,float(b),rel_tol=5e-8)
        assert check(sxy/sxx,scale['coefficient'])
        for mode in ('gene','chrom'):
            key='chr' if mode=='chrom' else 'gene'
            err=[]
            for i,r in enumerate(genes):
                omit=[j for j,u in enumerate(genes) if u[key]==r[key]]
                num=sxy-math.fsum(x[j]*y[j] for j in omit)
                den=sxx-math.fsum(x[j]**2 for j in omit)
                err.append(abs(y[i]-x[i]*num/den))
            assert check(math.fsum(err),errors[mode+'_abs'])
            assert check(math.hypot(*err),errors[mode+'_l2'])
            print(less,group,mode,sxy/sxx,math.fsum(err),math.hypot(*err))
