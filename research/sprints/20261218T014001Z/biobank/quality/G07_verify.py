"""Check the contrasts and print a short plain-text summary."""
from pathlib import Path
import csv, sys

out=Path(sys.argv[1]).resolve()


def rows(name,profile=False):
    with (out/(name+('_profile' if profile else '')+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def data(name):
    return {r['test']:{k:float(v) for k,v in r.items() if k!='test'} for r in rows(name)}


def eligibility(r):
    return r['Q']>=.95 or (r['enclosing']>=1 and r['Q']>=.05 and r['DP']>=10 and
            r['ci1_low']<=r['a']<=r['ci1_high'] and
            (r['b']==0 or r['ci2_low']<=r['b']<=r['ci2_high']))


def check(x,label):
    if not x: raise ValueError(label)


def compare(suffix):
    tag='native' if not suffix else 'exact-sum comparison'
    x=data('G07_native'+suffix)
    for k,r in x.items():
        if r['b']!=0 or k=='coverage_control': continue
        check(r['row_delta']==r['dummy_delta']==0,k+' row invariance')
        check(abs(r['Q_resummed']-2*r['H']/r['N'])<1e-10,k+' exact grid identity')
        if k!='read_prob_control': check(r['invalid_or_divzero']==0,k+' invalid default path')
    check(x['coverage_control']['row_delta']>0,'count-term negative control')
    check(x['short']['N']==7 and x['short']['H']>.999999,'short haploid control')
    check(x['short']['Q']<.3 and x['x_diploid']['Q']>.95,'ploidy contrast')
    check(x['short']['Q']==x['forced_hap']['Q'],'ploidy override')
    check(x['x_diploid']['Q']==x['forced_dip']['Q']==x['autosome']['Q'],'diploid controls')
    check(eligibility(x['short']) and not eligibility(x['pooled_range']),'shared-range contrast')
    check(not eligibility(x['cov10']) and eligibility(x['cov20']),'coverage contrast')
    print(tag,'short Q, widened Q, diploid Q',x['short']['Q'],x['pooled_range']['Q'],x['x_diploid']['Q'])
    check(eligibility(x['hap_stress']) and x['hap_stress']['a']==38,'stress counterexample')
    first,second=('G08_'+mode+suffix for mode in ['native','square'])
    a,b=data(first),data(second)
    for key in ['no_FRR','narrow','at38_narrow','bypass','nine_F','three_F','four_F']:
        check(a[key]==b[key],key+' should be unchanged')
    r,t=a['at38'],b['at38']
    check(r['b']==t['b']==38 and r['NLL']==t['NLL'],'38 winner invariant')
    check(not eligibility(r) and eligibility(t),'conditional Q threshold')
    print(tag,'unchanged ML 38, Q scores',r['Q'],t['Q'])
    for key in ['mixed','alternative','wide']:
        check(a[key]['b']>50 and b[key]['b']<38,key+' expected engineered contrast')
    for r in [a['mixed'],b['mixed']]:
        check(r['lower']<r['a']<r['b']<r['upper'],'grid-edge artefact')
        check(eligibility(r),'weak-arm check failed')
    check(a['nine_F']['upper']==50 and a['ten_F']['upper']==53,'FRR grid boundary')
    check(a['ten_F']['NLL']!=b['ten_F']['NLL'],'class-term positive control')
    for name,m in [(first,a),(second,b)]:
        p=[r for r in rows(name,True) if r['test']=='mixed']
        scores={int(r['repeats']):float(r['negative_log_likelihood']) for r in p}
        if name==first: base=scores
        else: check(all(base[i]==scores[i] for i in base if i<=50),'profile control through 50')
        print(name,'ML, Q, NLL(36)-NLL(65)',int(m['mixed']['b']),m['mixed']['Q'],scores[36]-scores[65])
    p,q=(data('perturb_'+mode+suffix) for mode in ['native','square'])
    check(p.keys()==q.keys() and len(p)==28,'perturbations')
    flips={k for k in p if p[k]['b']>=38>q[k]['b']}
    print(tag,'one-cell perturbations with original direction',len(flips),'of',len(p))
    check(flips=={k for k in p if not k.startswith('F')},'sensitivity by class')
    x,y=(data('fixed_'+mode+suffix) for mode in ['native','square'])
    check(len(x)==8 and all(x[k]['b']==y[k]['b'] for k in x),'fixed grid FRR perturbation')
    print(tag,'fixed-grid FRR perturbations with changed ML',sum(x[k]['b']!=y[k]['b'] for k in x),'of',len(x))


for s in ['', '_exact']: compare(s)
print('All replay checks passed.')
