"""T15 post hoc diagnostic, never for clinical prediction. The outcome is
year-end distance. The simplest calibration uses baseline pairs alone.
"""
from itertools import combinations
import numpy as np

from common import line,part,assoc,exact_permutation,partial


def calibration(feature,initial,train):
    """Fit cross-sectional linear relationship to other baseline assessments.
    Return implied baseline level for each held-out participant in train.
    """
    predictions=[]
    for j in train:
        rest=train[train!=j]
        b=np.polyfit(feature[rest],initial[rest],1)
        predictions.append(np.polyval(b,feature[j]))
    return np.array(predictions)


def loss(pred,observed):
    err=pred-observed
    return np.mean(abs(err)),np.sqrt(np.mean(err**2)),np.mean(err)


def fitted_risk(features,target,ids):
    X=np.column_stack([np.ones(len(target)),*features])
    yhat=[]
    for k in ids:
        train=ids[ids!=k]
        b=np.linalg.lstsq(X[train],target[train],rcond=None)[0]
        yhat.append(X[k]@b)
    return loss(yhat,target[ids])


def intervals(v):
    def risk(start,end,ids,s0,w0,w1):
        f=lambda z:part(z,start)
        out=[loss(w0[ids],w1[ids])[0],fitted_risk([],w1-w0,ids)[0],
             fitted_risk([w0],w1,ids)[0],fitted_risk([s0],w1-w0,ids)[0],
             fitted_risk([s0],w1,ids)[0],fitted_risk([s0,w0],w1,ids)[0]]
        for x in (v.cad,v.proj,v.frs):
            out.append(fitted_risk([w0,f(x)],w1,ids)[0])
        out.append(loss(calibration(s0,w0,ids),w1[ids])[0])
        return np.asarray(out)
    for tag,y in [('wheel',v.wheel),('TUG',v.tug),('total all numeric',v.frs)]:
        line(tag,'Other participants train, matched endpoints. MAE columns below.')
        line('start, end, n, carry, mean change, baseline outcome, stance for change, stance for level,')
        line('baseline outcome plus stance, plus cadence instead, plus projection instead, plus FRS instead,')
        line('start-time calibration among paired group')
        for start,end in [(0,2),(2,0),(0,1),(1,0),(1,2),(2,1)]:
            s0=part(v.screen,start)
            w0,w1=part(y,start),part(y,end)
            ids=np.flatnonzero(np.isfinite(w0+w1+s0+part(v.screen,end)))
            out=risk(start,end,ids,s0,w0,w1)
            line(6*start,6*end,len(ids),*out)
            if start==0 and end==2:
                line('Partial baseline stance vs annual change controlling baseline outcome',
                     partial(s0,w1-w0,w0))
                if tag=='wheel':
                    for k in (1,2):
                        vals=np.asarray([risk(start,end,np.array(z),s0,w0,w1)
                                         for z in combinations(ids,len(ids)-k)])
                        x=vals[:,5]-vals[:,0]
                        line('Delete '+str(k)+' and refit. Outcome and stance vs carry, min, max, wins, count',
                             min(x),max(x),np.sum(x<0),len(x))
                    line('Alternative baseline variables added to baseline wheel. Future level MAE.')
                    for val,x in [('DS',v.ds),('SV95C',v.sv95),('mean speed',v.speed),
                                  ('stride',v.stride),('wheel squared',v.wheel**2),('aid',v.aid)]:
                        line(val,*fitted_risk([w0,part(x,0)],w1,ids))


def t15(v):
    line('T15. Post hoc baseline calibration. All ten baselines, excluding each target.')
    stance=part(v.stance,0)
    w0,w6,w12=(part(v.wheel,j) for j in range(3))
    all_ids=np.arange(len(stance))
    estimate=calibration(stance,w0,all_ids)
    discrepancy=estimate-w0
    line('Visit, n, MAE, RMSE, mean signed error')
    for m,y in [(6,w6),(12,w12)]:
        ok=np.isfinite(y)
        for label,p in [('carry',w0),('stance calibration',estimate),('50% shrinkage',(estimate+w0)/2)]:
            line(str(m)+' '+label,sum(ok),*loss(p[ok],y[ok]))
        line('Closer than carry',sum(abs(estimate-y)<abs(w0-y)))
    line('Year predictions using actual month 6 wheel, then average of baseline and 6 months')
    ok=np.isfinite(w12+w6)
    line('Month 6',*loss(w6[ok],w12[ok]))
    line('Average of two',*loss((w0[ok]+w6[ok])/2,w12[ok]))
    line('Discrepancy vs change. n, Pearson, Spearman, change slope, sign matches')
    for tag,z in [('0 to 6',w6-w0),('0 to 12',w12-w0),('6 to 12',w12-w6)]:
        line(tag,*assoc(discrepancy,z),sum(discrepancy*z>0))
    line('Baseline stance alone vs change from 6 to 12',*assoc(stance,w12-w6))
    for tag,z in [('TUG',v.tug),('SBMAFRS all numeric',v.frs)]:
        line('Discrepancy and '+tag+' from 6 to 12',*assoc(discrepancy,part(z,2)-part(z,1)))
    err=[]
    for name,x in [('stance',v.stance),('cadence',v.cad),('projection',v.proj),
                   ('FRS',v.frs),('DS',v.ds),('stride',v.stride)]:
        pred=calibration(part(x,0),w0,all_ids)
        err.append((pred-w0)[ok])
        line(name+' baseline-calibrated annual MAE, RMSE, bias, Pearson, rank with change 6 to 12',
             *loss(pred[ok],w12[ok]),*assoc(pred-w0,w12-w6)[1:3])
    err=np.column_stack(err)
    for rank in [False,True]:
        for k in [1,4,6]:
            line('Permutation family size '+str(k)+', rank='+str(rank),
                 *exact_permutation(err[:,:k],(w12-w6)[ok],rank))
    for k in [1,2]:
        vals=[]
        for ids in combinations(all_ids,len(all_ids)-k):
            ids=np.asarray(ids)
            pred=calibration(stance,w0,ids)
            delta=pred-w0[ids]
            delta_mae=np.nanmean(abs(pred-w12[ids]))-np.nanmean(abs(w0[ids]-w12[ids]))
            vals.append([*assoc(delta,(w12-w6)[ids])[1:3],delta_mae])
        values=np.asarray(vals)
        line('Delete '+str(k)+' from all baselines and refit. Min then max Pearson, rank, MAE difference')
        line('min',*values.min(axis=0))
        line('max',*values.max(axis=0))
    intervals(v)
