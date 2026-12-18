"""Extend exact lookup uniformly to EUR proxies after the chromosome 7 observation."""
from variants import *
from reference import POP,sentinels,url,json
from collections import defaultdict


def ldsets(d,minimum):
    sent=sentinels(Path(d)/'PMC3335296.xml')
    assert len(sent)==81
    names={}
    for k in sent:
        records=json.loads((Path(d)/'ldp'/(k+'.json')).read_text())
        assert all(r['population_name']==POP and k in (r['variation1'],r['variation2'])for r in records)
        names[k]={k:1.0}
        for r in records:
            if float(r['r2'])>=minimum:
                n=r['variation2'] if k==r['variation1']else r['variation1']
                names[k][n]=float(r['r2'])
    # Merge sentinel regions that share any LD marker, rather than count them twice.
    clusters=[]
    for k,s in names.items():
        merge=[i for i,(seeds,allv)in enumerate(clusters)if set(s)&allv]
        v=set(s)
        seed={k}
        for i in reversed(merge):
            a,b=clusters.pop(i)
            v.update(b);seed.update(a)
        clusters.append((seed,v))
    return clusters,names


def analysis(t,p,d):
    rows=[]
    flags=[]
    hits=[]
    for m in [1.01,1,.95,.9,.8]:
        label='exact' if m>1 else str(m)
        clusters,names=ldsets(d,m)
        record=defaultdict(list)
        k3=defaultdict(list)
        for seed,vs in clusters:
            u=p[p.rs.isin(vs)]
            tag=' '.join(sorted(seed))
            triple=bool(seed.intersection([A,Z,'rs342293']))
            for name in set(u.oid):
                record[name].append(tag)
                if triple:k3[name].append(tag)
            for rs,r in u.groupby('rs'):
                best=max((look.get(rs,-1),k)for k,look in names.items())
                if m==.8:
                    hits.append(dict(seeds=tag,proxy=rs,top_link=best[1],r2=best[0],st9_n=len(r),st9_start=r.st9.min(),
                                     sentinel_match=rs in seed,triple=triple))
        cnt=np.array([len(record[z])for z in t.oid])
        spec=np.array([len(k3[z])for z in t.oid])
        for z,s in [('full',cnt),('triple',spec),('other_only',(cnt>0)&(spec==0))]:
            for q,mask in [('any',s>0),('zero',s==0),('one',s==1),('two',s==2),('three_plus',s>=3),('two_plus',s>=2)]:
                if z=='other_only'and q!='any':continue
                for typ,f in [('all',np.ones(len(t),dtype=bool)),('neither',~(t.sig|t.Nonly|t.Uonly))]:
                    rows.append(dict(ld=label,choice=z,universe=typ,clusters=len(clusters),**measure(t[mask&f],q)))
        for _,r in t[t.sig].iterrows():
            flags.append(dict(ld=label,name=r['name'],opposite=r.opposite,rep=r.rep,clusters=len(record[r.oid]),
                   triple=len(k3[r.oid]),region=' / '.join(sorted(record[r.oid]))))
    save('linked',hits)
    save('ld_groups',rows)
    save('ld_hits',flags)
    return pd.DataFrame(rows)


if __name__=='__main__':
    tab=analysis(*data(*sys.argv[1:3]),sys.argv[3])
    print(tab[(tab.ld.isin(['exact','1','0.8']))&(tab.universe=='all')&(tab.group.isin(['any','two_plus']))][
        ['ld','choice','clusters','group','n','gap_pos','both','disc6','same40','disc8','same43','gap']].round(3).to_string(index=False))
