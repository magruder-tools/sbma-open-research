"""Stress test the transcript rank. Reuse the exact earlier external readers."""
from pathlib import Path
import sys
from itertools import product
import numpy as np,pandas as pd
from bridge import read,factors,HERE,write
def tail(v,index):
    q=v[index]
    return (int(np.sum(v>=q-1e-10)),int(np.sum(np.abs(v)>=abs(q)-1e-10))) if np.isfinite(q) else (None,None)
def change(v,definition,offset=0):
    if definition=='geometric':
        with np.errstate(divide='ignore',invalid='ignore'):
            return np.log2(v[:,4:]+offset).mean(1)-np.log2(v[:,:4]+offset).mean(1)
    with np.errstate(divide='ignore',invalid='ignore'):
        return np.log2((v[:,4:].mean(1)+offset)/(v[:,:4].mean(1)+offset))
def smaller(v):
    l=np.log2(v[:,:4]);h=np.log2(v[:,4:])
    return [((h.sum(1)-h[:,j])-(l.sum(1)-l[:,i]))/3 for i,j in product(range(4),repeat=2)]
def rank_checks(a,b,L,out):
    uu=a[L.i];vv=b[L.j]
    y=np.r_[0:4,8:12]
    f=dict(KO=factors(a)['MR'],SBMA=factors(b)['MR'])
    x=uu/f['KO'];z=vv[:,y]/f['SBMA'][y]
    n=np.flatnonzero((L.ko_name=='Sln')&(L.aso_name=='Sln')).item()
    full=np.minimum(uu.min(1),vv.min(1));focus=np.minimum(uu.min(1),vv[:,y].min(1))
    masks={'any':np.ones(len(L),bool),'min1all20':full>=1,'min10all20':full>=10,
           'min10all16':focus>=10,'positive16':focus>0,'min5all16':focus>=5,'min20all16':focus>=20,
           'min25all16':focus>=25,'min5016':focus>=50,'min10016':focus>=100,
           'controlMeans10':(uu[:,:4].mean(1)>=10)&(vv[:,:4].mean(1)>=10),
           'same_label10':(L.ko_name==L.aso_name).to_numpy()&(focus>=10)}
    sr=[];top=[];drop=[]
    for defn in ['geometric','arithmetic']:
        for offset in [0,.1,.5,1,5]:
            c=change(x,defn,offset);d=change(z,defn,offset)
            with np.errstate(invalid='ignore'):delta=d-c
            for name,mask in masks.items():
                u=mask&np.isfinite(delta)
                ix=np.where(u)[0]
                r=dict(mode=defn,offset=offset,filter=name,n=len(ix),retained=bool(u[n]))
                if u[n]:
                    plus,ab=tail(delta[ix],np.where(ix==n)[0].item())
                    r.update(sln_gap=delta[n],positive_rank=plus,abs_rank=ab,ASO_rank=tail(d[ix],np.where(ix==n)[0].item())[0])
                    if name in ('positive16','min10all20','any') and offset in (0,1):
                        for which,v in [('up',delta),('down',-delta)]:
                            for pos,i in enumerate(ix[np.argsort(-v[ix])[:10]],1):
                                top.append(dict(mode=defn,offset=offset,filter=name,tail=which,rank=pos,gene=L.index[i],ko_name=L.ko_name.iloc[i],
                                    aso_name=L.aso_name.iloc[i],lowest16=focus[i],KO=c[i],ASO=d[i],diff=delta[i]))
                sr.append(r)
    for name in ['min10all20','min10all16','positive16','min20all16']:
        ok=masks[name]
        base=np.flatnonzero(ok);s=np.flatnonzero(base==n).item()
        x0=smaller(x[ok]);z0=smaller(z[ok])
        for i,j in product(range(16),repeat=2):
            v=z0[j]-x0[i]
            plus,ab=tail(v,s)
            drop.append(dict(filter=name,KO_pair=i,ASO_pair=j,positive_rank=plus,abs_rank=ab,top=L.ko_name.iloc[base[v.argmax()]],
                             sln_gap_fixed_scaling=v[s]))
    write(out,'rank_filters',sr);write(out,'rank_others',top);write(out,'rank_omit',drop)
    print(pd.DataFrame(drop).groupby('filter').positive_rank.agg(['min','max','median',lambda x:(x==1).sum()]),flush=True)
def readers(externalfolder,old):
    sys.path.insert(0,str(old/'muscle'))
    from state_inputs import all_cohorts
    from state_axis import pairs
    from acquire import manifest,get
    from hashlib import sha256
    checks='dn annot mddn ar26 ar5 ar52 GSE305395 dn21 GSE217928 sev136627 sev136627md GSE136627 GSE313229 sev313229 bac GSE296707 polyq GSE329198 gc GSE202787 GSE127929 sev127929 sev127929md GSE272083 sev272083 GSE166655 ar45 GSE185977 bmp GSE221480 salmon vm25'.split()
    seen=set()
    for r in manifest():
        if r['key'] in checks:
            k=get(r['key'],externalfolder)
            assert sha256(k.read_bytes()).hexdigest()==r['sha256'],r['key']
            seen.add(r['key'])
    assert seen==set(checks)
    return all_cohorts,pairs

def external(a,L,externalfolder,out,old):
    all_cohorts,pairs=readers(externalfolder,old)
    # Use only unique symbols in the shared KO / 52-week reference.
    x0=a/a.sum(0)*1.e6
    small=L[(L.ko_name==L.aso_name)&~L.ko_name.duplicated(False)&L.ko_name.notna()]
    x=pd.DataFrame(x0[small.i],index=small.ko_name)
    rec=[]
    for st in all_cohorts(externalfolder,include_fpkm=False):
        assert st.x.index.is_unique
        common=x.index.intersection(st.x.index)
        targets=pairs(st)
        if st.key=='ar52':targets+=[('ASO','WT')]
        if st.key in ['bmp','ar45']:targets+=[('treated','WT')]
        for pos,neg in targets:
            for mode,floor,offset in [('positive',0,0),('every_0.1',.1,0),('all_plus0.1',-1,.1),('every_1',1,0)]:
                ab=st.select(pos).loc[common].to_numpy()
                cd=st.select(neg).loc[common].to_numpy()
                base=x.loc[common].to_numpy()
                test=(np.minimum.reduce([u.min(1) for u in [ab,cd,base]])>floor)
                subset=common[test]
                y=dict(cohort=st.key,study=st.study,case=pos,base=neg,case_n=ab.shape[1],base_n=cd.shape[1],
                       kind=st.kind,universe=mode,n=len(subset),has_sln='Sln' in common,retained='Sln' in subset)
                if y['has_sln']:
                    i=common.get_loc('Sln')
                    y.update(case_avg=ab[i].mean(),base_avg=cd[i].mean(),min_case=ab[i].min(),min_control=cd[i].min())
                if y['retained']:
                    k0=change(base[test],'arithmetic',offset)
                    k1=np.log2((ab[test].mean(1)+offset)/(cd[test].mean(1)+offset))
                    assert np.isfinite(k1).all() and np.isfinite(k0).all()
                    t=subset.get_loc('Sln')
                    y.update(own=k1[t],ko=k0[t],relative=k1[t]-k0[t],own_pos=tail(k1,t)[0],
                         relative_pos=tail(k1-k0,t)[0],relative_abs=tail(k1-k0,t)[1])
                rec.append(y)
        if st.key=="bmp":break  # fixed previous panel ends here, excludes unresolved GSE193539
    assert len(rec)==4*35
    write(out,'external_ranks',rec)
    print('External contrasts',len(rec)//4)
if __name__=='__main__':
    a,b,L=read(Path(sys.argv[1]))
    out=Path(sys.argv[3]) if len(sys.argv)>3 else HERE/'results'
    old=Path(sys.argv[4]) if len(sys.argv)>4 else HERE.parents[1]/'20261218T014001Z'
    rank_checks(a,b,L,out)
    external(a,L,Path(sys.argv[2]),out,old)
