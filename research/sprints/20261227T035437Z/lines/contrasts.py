"""Line-aware effect summaries in the *selected* GSE297069 table.
Intended to describe four lines. No claim of cross-donor significance.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from source import matrix,normalizations,mapping,reported,publish
from image_check import signals

MARGIN=np.log2(1.25)


def collapse(z,m,offset=.5,how='mean_log'):
    # Order: 2 unaffected (vehicle,drug) and 2 affected (vehicle,drug)
    lines=sorted(set(m.line))
    assert [k.startswith('SB') for k in lines]==[False,False,True,True]
    xy=np.stack([z.loc[:,(m.line==k)&(m.drug==j)].values for k in lines for j in (False,True)],axis=1)
    a=np.log2(xy+offset).mean(axis=2) if how=='mean_log' else np.log2(xy.mean(axis=2)+offset)
    return a.reshape(len(z),4,2)


def assess(a,direction):
    s=np.sign(np.asarray(direction))
    assert np.all(np.abs(s)==1)
    base=a[:,:,0]
    comp=base[:,:2]
    sbma=base[:,2:]
    gap=sbma.mean(1)-comp.mean(1)
    effect=a[:,:,1]-base
    ctrl_change=effect[:,:2].mean(1)
    case_change=effect[:,2:].mean(1)
    residual=gap+case_change
    both=residual-ctrl_change
    c=-s[:,None]*effect[:,:2]
    b=-s[:,None]*effect[:,2:]
    ranks=(np.min(s[:,None]*sbma,1)>np.max(s[:,None]*comp,1))
    fav=b.min(1)>0
    stronger=b.min(1)>c.max(1)
    halved=np.abs(both)<=.5*np.abs(gap)
    closer=(np.abs(a[:,2:,1]-comp.mean(1,keepdims=True))<np.abs(sbma-comp.mean(1,keepdims=True))).all(1)
    return dict(vehicle_gap=gap,case_shift=case_change,control_shift=ctrl_change,
                shift_difference=case_change-ctrl_change,case_vs_unexposed=residual,case_vs_exposed=both,
                control_both=c.min(1)>0,control_both_1p25=c.min(1)>=MARGIN,control_both_reverse=c.max(1)<0,
                case_both=fav,case_both_1p25=b.min(1)>=MARGIN,ordered=ranks,beats_controls=stronger,
                ordered_and_moves=ranks&fav&stronger,halved_both=halved,closer_both_lines=closer,
                halved_fixed=np.abs(residual)<=.5*np.abs(gap),
                rule=ranks&fav&stronger&halved,rule_no_overshoot_away=ranks&fav&stronger&halved&closer)


def sensitivity(df,**info):
    k=~df.exception
    return dict(**info,n=len(df),n_other=k.sum(),ctrl_fav=df.control_both[k].sum(),
                ctrl_fav_1p25=df.control_both_1p25[k].sum(),ctrl_reverse=df.control_both_reverse[k].sum(),
                case_both=df.case_both.sum(),ordered=df.ordered.sum(),ordered_and_moves=df.ordered_and_moves.sum(),
                halved_fixed=df.halved_fixed.sum(),halved_both=df.halved_both.sum(),rule=df.rule.sum(),
                rule_closer=df.rule_no_overshoot_away.sum(),rule_other=df.rule[k].sum())


def main(cache,out):
    table,r=reported(cache)
    x,m,names=matrix(cache)
    _,amb=mapping(names,table.index)
    assert set(amb)=={'PDE8B','HERC2P3'}
    assert mapping(names,r.index)[1]==['PDE8B']
    rows=[]
    for unit,z in normalizations(x):
        for dup in ('first','drop','last'):
            ids,_=mapping(names,r.index,dup)
            inputs=z.loc[list(ids.values())]
            q=r.loc[list(ids)].copy()
            q['id']=list(ids.values())
            q['sparse']=(x.loc[list(ids.values())].T.groupby([m.line,m.drug]).mean().min(axis=0).values<10)
            q['same_way']=q.d*q.t>0
            q['paper_half']=(q.d+q.t).abs()<=.5*q.d.abs()
            for off in ([.5,.1,1.] if unit=='MR' else [.5,.1,.01]):
                for how in ('mean_log','log_mean'):
                    a=collapse(inputs,m,off,how)
                    df=q.assign(**assess(a,q.d))
                    info=dict(unit=unit,duplicate=dup,offset=off,summary=how)
                    rows.append(sensitivity(df,**info))
                    if (unit,dup,off,how)==('MR','first',.5,'mean_log'):
                        primary=df.copy()
                        rows.append(sensitivity(df[~df['sparse']],**{**info,'summary':'mean_log_min10'}))
    p=primary
    check=pd.DataFrame(rows)
    publish(p.reset_index(),out,'contrasts')
    publish(check,out,'sensitivity')
    unique=check.loc[~check.summary.str.contains('min10')]
    print('Primary and abundance screen'); print(check.iloc[:2].to_string(index=False))
    print('Sensitivities');print(unique.iloc[:,4:].agg(['min','max']).to_string())
    print('Opposite, closer, half, exceptions, sparse, rule',sum(~p.same_way),sum(abs(p.d+p.t)<abs(p.d)),
          p.paper_half.sum(),p.index[p.same_way].tolist(),p['sparse'].sum(),p.index[p.rule].tolist())
    print('Paper vs primary D and T',*[round(spearmanr(p[t],p[a]).statistic,4) for t,a in [('d','vehicle_gap'),('t','case_shift')]])
    scores=[]
    for tag,edges,method,sig,keep in signals(cache):
        if method!='signed' or edges not in ('middle','inset'):continue
        assert keep.all()
        for col,items in [('left',['vehicle_gap']),('right',['case_shift','case_vs_unexposed','case_vs_exposed','shift_difference','control_shift'])]:
            color=sig[:,int(col=='right')]
            for key in items:
                val=p[key].values
                scores.append(dict(image=tag,edges=edges,column=col,contrast=key,rows=len(p),
                                   signs=np.sum(np.sign(val)==np.sign(color)),rho=spearmanr(color,val).statistic))
    sc=pd.DataFrame(scores)
    print(sc.head(6).to_string(index=False))
    publish(sc,out,'color_counts')


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
