"""R16d. Infer aggregation families, without presuming the authors' workflow."""
from independent import *
from copy import deepcopy
CLINICAL=set('Creatinine CK ALT Glucose AST Insulin Triglycerides GH GGT FFA IGF1 Testosterone Cholesterol Free_Testosterone'.split())


def adjust(p):
    order=sorted(p,key=p.get,reverse=True)
    prev=D(1)
    out={}
    for i,k in enumerate(order):
        prev=min(prev,p[k]*len(order)/(len(order)-i))
        out[k]=prev
    return out


def report(a,b):
    u={k:d['UCL'] for k,d in a.items() if 'UCL'in d}
    n={k:d['NIH'] for k,d in a.items() if 'NIH'in d}
    assert len(n)==2939 and len(u)==2923 and set(n)-set(u)==CLINICAL|{'SMAD1','ARHGAP25'}
    pr={k:v for k,v in n.items()if k not in CLINICAL}
    clin={k:n[k] for k in CLINICAL}
    rows=[]
    calc={}
    for g,pool in [('UCL',u),('NIH_proteins',pr),('clinical',clin),('NIH_combined',n)]:
        q=adjust({k:v[1]for k,v in pool.items()})
        calc[g]=q
        for lab,s in [('proteins',pr),('clinical',clin)]if g=='NIH_combined'else [(g,pool)]:
            d={k:abs(v[2]-q[k])for k,v in s.items()}
            rows.append(dict(family=g,subset=lab,n=len(s),n_family=len(q),max_abs_difference=float(max(d.values())),
                    agree_1e13=sum(v<D('1e-13')for v in d.values()),
                    reported=sum(v[2]<D('.05')for v in s.values()),recalculated=sum(q[k]<D('.05') for k in s),
                    reclassified=sum((v[2]<D('.05'))!=(q[k]<D('.05')) for k,v in s.items())))
    for g in ['reported','NIH_proteins','NIH_combined']:
        q=calc[g] if g!='reported' else {k:v[2]for k,v in n.items()}
        t=deepcopy(a)
        for k in pr:
            v=t[k]['NIH']
            t[k]['NIH']=v[:2]+(q[k],)+v[3:]
        eligible=[x for x in pairs(t,b)if x['sig_n']and x['sig_u']]
        for lab,entries in [('both_detected',[x for x in eligible if x['det']]),('any_detection',eligible)]:
            r=grade(entries,g)
            rows.append(dict(family=g,subset=lab,n=len(entries),
             same=r['same'],opposite=r['opposite'],greater=r['greater'],pairs=r['pairs']))
        print(g,'proteins before CK by adjusted P',sum(q[k]<q.get('CK',n['CK'][2])for k in pr),
              'raw',sum(n[k][1]<n['CK'][1] for k in pr))
    with open(HERE/'families.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)
    print('Combined BH changes',sorted(k for k,r in n.items()if (r[2]<D('.05'))!=(calc['NIH_combined'][k]<D('.05'))))
    print('Combined BH affects joint',sorted(k for k,r in n.items()if k in u and u[k][2]<D('.05')and
                     (r[2]<D('.05'))!=(calc['NIH_combined'][k]<D('.05'))))


if __name__=='__main__':report(*read(*sys.argv[1:3]))
