"""Line-level cross-fitting. No Supplement Table 1/2 used for candidate selection.
Always move all six libraries for a cell line together.
"""
from pathlib import Path
from itertools import product,combinations
from functools import lru_cache
import sys,numpy as np,pandas as pd
from source import matrix,normalizations,publish
from contrasts import MARGIN


def levels(x,m,lines,unit,off,meanlog=True):
    panel=m[m.line.isin(lines)]
    y=x[panel.index]
    if unit=='MR':z=next(normalizations(y))[1]
    else:
        assert unit=='CPM'
        z=1e6*y/y.sum()
    q=np.stack([z.loc[:,(panel.line==line)&(panel.drug==arm)].values
                for line in lines for arm in [False,True]],axis=1)
    assert q.shape[1:]==(2*len(lines),3)
    a=np.log2(q+off).mean(2) if meanlog else np.log2(q.mean(2)+off)
    return a.reshape(len(q),len(lines),2)


def score(discover,held,covered,screen=True,details=False):
    # Each array has control first and SBMA second. No test measurements in screen.
    diff=discover[:,1,0]-discover[:,0,0]
    shift=discover[:,1,1]-discover[:,1,0]
    choose=(np.abs(diff)>1)&covered
    eligible=choose.sum()
    if screen:
        choose &= (np.abs(shift)>1)&(shift*diff<0)&(np.abs(diff+shift)<np.abs(diff))
    direction=np.sign(diff[choose])
    den=len(direction)
    h=held[choose]
    bg=direction*(h[:,1,0]-h[:,0,0])
    f=direction*(h[:,1,0]-h[:,1,1])
    c=direction*(h[:,0,0]-h[:,0,1])
    g=f-c
    end=bg-g
    right=bg>0
    halved=np.abs(end)<=.5*np.abs(bg)
    favorable=f>=MARGIN
    control=c>=MARGIN
    stronger=g>=MARGIN
    passed=right & favorable & stronger & halved
    def med(a):return np.median(a) if len(a)>0 else np.nan
    out=dict(covered=covered.sum(),training_gap=eligible,selected=den,up_train=(direction>0).sum(),
             disease_sign=right.sum(),case_direction=(f>0).sum(),ctrl_direction=(c>0).sum(),
             case_125=favorable.sum(),ctrl_125=control.sum(),excess_125=stronger.sum(),
             both_125=(favorable&control).sum(),same_and_fav=(right&favorable).sum(),
             half=halved.sum(),joint=passed.sum(),median_gap=med(bg),median_case=med(f),
             median_ctrl=med(c),median_excess=med(g))
    if details:return out,choose,passed
    return out


def run(folder,out):
    x,m,names=matrix(folder)
    lines=sorted(m.line.unique())
    assert lines==['H179','H180','SB17','SB3']
    labels=tuple(range(4))
    case=(2,3)
    means=np.column_stack([x.loc[:,m.line==k].mean(1).to_numpy() for k in lines])
    @lru_cache(None)
    def get(indices,unit,off,meanlog):
        return levels(x,m,[lines[i] for i in indices],unit,off,meanlog)
    def pair(w,unit,off,split,ml):
        return get(w,unit,off,ml) if split else get(labels,unit,off,ml)[:,list(w),:]
    rows=[]
    check=np.zeros((len(x),2),int)
    spec=[('MR',.5,10,False,True,True),('MR',.5,10,True,True,True),
          ('MR',.5,1,False,True,True),('MR',.5,50,False,True,True),
          ('MR',.1,10,False,True,True),('MR',1,10,False,True,True),
          ('MR',.5,10,False,False,True),('MR',.5,10,False,True,False),
          ('CPM',.01,10,False,True,True),('CPM',.5,10,False,True,True)]
    for j,(unit,off,minct,split,ml,screen) in enumerate(spec):
        for k,cs in enumerate(combinations(labels,2)):
            ct=tuple(sorted(set(labels)-set(cs)))
            for h,(a,b) in enumerate(product(range(2),repeat=2)):
                train,test=(ct[a],cs[b]),(ct[1-a],cs[1-b])
                assert (set(train)|set(test))==set(labels)
                u=pair(train,unit,off,split,ml)
                v=pair(test,unit,off,split,ml)
                cov=(means[:,list(train)]>=minct).all(1)
                res,pick,passed=score(u,v,cov,screen=screen,details=True)
                if j==0 and cs==case:
                    check[pick,0]+=1
                    check[pick,1]+=passed
                rows.append(dict(spec=j,unit=unit,offset=off,min_mean=minct,separate=split,meanlog=ml,
                                 require_shift=screen,allocation='observed' if cs==case else f'alt{k+1}',
                                 split=h+1,**res))
    df=pd.DataFrame(rows)
    publish(df,out,'split')
    common=pd.DataFrame(check,columns=['discovery_hits','joint_passes']).value_counts().reset_index(name='genes')
    publish(common.sort_values(['discovery_hits','joint_passes']),out,'recurrence')
    print('Four held-out pairs')
    print(df.query("spec==0 and allocation=='observed'").iloc[:,8:].round(3).to_string(index=False))
    print(common[common.discovery_hits>0].to_string(index=False))
    report=[]
    for (s,g),part in df.groupby(['spec','allocation']):
        use=part[part.selected>0]
        frac=use[['disease_sign','case_125','ctrl_125','excess_125','joint']].div(use.selected,axis=0)
        row=dict(spec=s,allocation=g,scorable=len(use),n_min=part.selected.min(),n_max=part.selected.max(),
                 above_quarter=(frac.ctrl_125>=.25).sum(),below_half=(frac.joint<.5).sum())
        for name in frac:
            for st in ['min','max','median']:
                row[name+'_'+st]=getattr(frac[name],st)()
        report.append(row)
    r=pd.DataFrame(report)
    publish(r,out,'split_summary')
    subset=['spec','allocation','scorable','n_min','n_max','above_quarter','below_half','disease_sign_median',
            'case_125_median','ctrl_125_median','excess_125_median','joint_median']
    print(r[(r.spec==0)|(r.allocation=='observed')][subset].round(3).to_string(index=False))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
