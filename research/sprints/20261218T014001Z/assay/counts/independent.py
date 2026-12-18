"""Verify R16 using direct XML, name-only matching, decimal arithmetic."""
from pathlib import Path
import sys,csv,collections,statistics
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'context'))
from xmlcheck import raw


def read(sbma,sun):
    x=collections.defaultdict(dict)
    for i,(name,site,effect,p,q,detect)in raw(sbma,2,3,'ABCFGH'):
        if site not in ('NIH','UCL'):continue
        assert site not in x[name]
        x[name][site]=(D(effect),D(p),D(q),D(detect),i)
    entries=collections.defaultdict(list)
    for i,(id,base,blood,added)in raw(sun,26,4,'ABCD'):
        if not id:continue
        name,uni,oid,version,panel=id.split(':')
        assert abs(D(blood)-D(base)-D(added))<=D('1.01e-7')
        entries[name].append((D(added),oid,panel,i))
    return x,entries


def bh(x):
    for site in ['NIH','UCL']:
        t=sorted((v[site][1:3]for v in x.values()if site in v))
        n=len(t)
        prev=D(1)
        d=[]
        for rank,(p,q)in reversed(list(enumerate(t,1))):
            prev=min(prev,p*n/rank)
            d.append((abs(prev-q),prev<D('.05'),q<D('.05')))
        print(site,n,'max BH difference',max(d)[0],'respective below .05',
              sum(a for _,a,b in d),sum(b for _,a,b in d),'differ',sum(a!=b for _,a,b in d))


def pairs(x,lookup):
    out=[]
    miss=[]
    for name,d in x.items():
        if len(d)!=2:continue
        n,_,nq,nd,ni=d['NIH']
        u,_,uq,ud,ui=d['UCL']
        sig_n=nq<D('.05')
        sig_u=uq<D('.05')
        if len(lookup[name])!=1:
            if sig_n and sig_u:miss.append(name)
            continue
        w,oid,panel,i=lookup[name][0]
        out.append(dict(name=name,oid=oid,panel=panel,row=i,n_row=ni,u_row=ui,
          cells=w,gap=n-u,both=n>0>u,reverse=n<0<u,larger=n>u,
          same=n*u>0,det=min(nd,ud)>50,sig_n=sig_n,sig_u=sig_u))
    print('unmatched joint hits',miss)
    return out


def grade(y,name):
    s=[x['cells']for x in y if x['same']]
    d=[x['cells']for x in y if not x['same']]
    return dict(group=name,n=len(y),same=len(s),opposite=len(d),both=sum(x['both']for x in y),
       reverse=sum(x['reverse']for x in y),larger=sum(x['larger']for x in y),
       max_same=max(s,default=None),min_opposite=min(d,default=None),
       pairs=len(s)*len(d),greater=sum(u>v for u in d for v in s),ties=sum(u==v for u in d for v in s),
       above_same=sum(x>D('.1')for x in s),above_opposite=sum(x>D('.1')for x in d),
       median_gap=statistics.median(x['gap']for x in y)if y else None)


def test(rows):
    out=[grade(rows,'all_exact')]
    for suff,f in [('',lambda a:a['det']),('_no_filter',lambda a:True)]:
        for label,c in [('both',lambda a:a['sig_n']and a['sig_u']),
                        ('NIH_only',lambda a:a['sig_n']and not a['sig_u']),
                        ('UCL_only',lambda a:a['sig_u']and not a['sig_n']),
                        ('neither',lambda a:not a['sig_n']and not a['sig_u'])]:
            group=[x for x in rows if f(x)and c(x)]
            r=grade(group,label+suff)
            out.append(r)
            if label=='both':
                print(r)
                for panel in sorted(set(x['panel']for x in rows)):
                    out.append(grade([x for x in group if x['panel']!=panel],label+suff+'_drop_'+panel))
            if label!='neither':
                for tag,fun in [('above',lambda a:a['cells']>D('.1')),('below',lambda a:a['cells']<=D('.1'))]:
                    out.append(grade([x for x in group if fun(x)],label+suff+'_'+tag))
    for k,f in [('high',lambda y:-y['cells']),('zero',lambda y:abs(y['cells']))]:
        for p,t in [('all',rows),('II',[a for a in rows if a['panel'].endswith('_II')])]:
            out.append(grade(sorted(t,key=f)[:100],p+'_'+k))
    with open(HERE/'xml.csv','w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)


if __name__=='__main__':
    x,entries=read(*sys.argv[1:3])
    bh(x)
    test(pairs(x,entries))
