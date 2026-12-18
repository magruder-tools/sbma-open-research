"""Same-walk checks. No row or participant-level output."""
import numpy as np
from common import (line,summary,part,timesummary,assoc,change,paired,
                    exact_permutation,partial,interaction_fit,visit_fit)


def t07(v):
    line('T07. Visit-level agreement. Discrepancy = projection minus comparison.')
    line('Comparison, n, mean signed (m), MAE (m), max absolute (m)')
    for label,y in [('wheel',v.wheel),('bilateral projection',v.bilateral),
                    ('360 x average gait speed',360*v.speed),
                    ('360 x average length / average cycle',360*v.stride/v.cycle)]:
        err=v.proj-y
        err=err[np.isfinite(err)]
        line(label,len(err),err.mean(),abs(err).mean(),abs(err).max())
    ok=np.isfinite(v.proj+v.wheel)
    dif=v.proj-v.wheel
    line('Within 10% of wheel, under wheel, common visits, distinct participants',
         np.sum(abs(dif)<=.10*v.wheel),np.sum(dif<0),ok.sum(),len(np.unique(v.group[ok])))
    line('Summaries below are n, mean, SD, 95% t interval.')
    for tag,x in [('signed',dif),('absolute',abs(dif))]:
        means=np.array([np.nanmean(x[v.group==g]) for g in np.unique(v.group)])
        line('One mean per person '+tag,*summary(means))
        deleted=[np.delete(means,i).mean() for i in range(len(means))]
        line('Delete-one range',min(deleted),max(deleted))
        for a in [0,1]:
            z=means[part(v.aid,0)==a]
            line('Aid '+str(a)+' at person level, '+tag,*summary(z))
            line('Aid '+str(a)+' visit-weighted mean '+tag,np.nanmean(x[v.aid==a]))
    for label,val in [('measured wheel change',change(v.wheel)),
                      ('projection minus wheel change',change(dif)),
                      ('absolute diff of changes',abs(change(dif)))]:
        line(label,*summary(val))
    adj=part(v.proj,2)*part(v.wheel,0)/part(v.proj,0)-part(v.wheel,2)
    line('Absolute error after personal baseline ratio calibration',*summary(abs(adj)))
    line('Annual changes. n, Pearson, Spearman, slope wheel vs projection',
         *assoc(change(v.proj),change(v.wheel)))
    line('Same sign',np.sum(change(v.proj)*change(v.wheel)>0))
    c0,c1=part(v.cad,0),part(v.cad,2)
    l0,l1=part(v.stride,0),part(v.stride,2)
    C=1.5*(c1-c0)*(l1+l0)
    L=1.5*(l1-l0)*(c1+c0)
    z=change(v.proj)
    assert np.allclose(C+L,z)
    for group,sel in [('matched',np.isfinite(change(v.wheel)+z)),('all sensor pairs',np.isfinite(z))]:
        for lab,x in [('projection',z),('cadence component',C),('stride component',L)]:
            line(group+' annual '+lab,*summary(x[sel]))
        opposed=(C*L<0)
        cancel=(2*abs(z)<=abs(C)+abs(L))&(abs(C)+abs(L)>0)
        line(group+' opposing changes, at least half offset',np.sum(sel&opposed),np.sum(sel&cancel))


def balanced_cv(y,A,g):
    """Leave out each participant, weight each training participant equally.
    Each test participant contributes one MAE and one mean squared error.
    """
    errors=[]
    for block in np.unique(g):
        test=g==block
        train=~test
        count=np.bincount(g[train])
        weights=1/np.sqrt(count[g[train]])
        b,_,rank,_=np.linalg.lstsq(A[train]*weights[:,None],y[train]*weights,rcond=None)
        assert rank==A.shape[1]
        diff=y[test]-A[test] @ b
        errors.append((np.mean(abs(diff)),np.mean(diff**2)))
    mae,mse=np.asarray(errors).mean(axis=0)
    return np.array([mae,np.sqrt(mse)])


def incremental(v):
    line('Block holdout. MAE and RMSE before/after adding timing, then MAE difference and deletion range.')
    for outcome,y in [('wheel metres',v.wheel),('TUG seconds',v.tug)]:
        for feature,x in [('raw',v.stance),('screened',v.screen),('DS',v.ds)]:
            sel=np.isfinite(x+y+v.proj+v.baseline)
            g=v.group[sel]
            for tag,metric in [('cadence',v.cad),('projection',v.proj)]:
                A=np.column_stack([v.design,metric,v.baseline])[sel]
                B=np.column_stack([A,x[sel]])
                risks=[]
                for k in [-1,*np.unique(g)]:
                    keep=g!=k
                    z=y[sel][keep]
                    risks.append(np.r_[balanced_cv(z,A[keep],g[keep]),
                                       balanced_cv(z,B[keep],g[keep])])
                risks=np.array(risks)
                delta=risks[:,2]-risks[:,0]
                line(outcome,feature,tag,int(sel.sum()),*risks[0],delta[0],
                     delta[1:].min(),delta[1:].max())


def t12(v):
    line('T12. Sensor coverage and mechanical screening')
    valid=np.isfinite(v.discrepancy)
    line('Sensor, wheel, both, simultaneous DS=stance in all channels, maximum averaging error',
         sum(valid),sum(np.isfinite(v.wheel)),sum(valid&np.isfinite(v.wheel)),
         sum(v.copy_match),v.max_formula_error)
    line('Below 0.1 pp, above 60 pp, flagged and exactly repeated',
         sum(abs(v.discrepancy)<.1),sum(abs(v.discrepancy)>60),sum(v.copy_match&v.flag))
    assert np.array_equal(v.flag,v.copy_match)
    line('Month 6. n, mean, SE, rank with SBMAFRS, visit-only F, df2 and p')
    for mode,x in [('raw',v.stance),('screened',v.screen),('proxy',v.proxy),('DS',v.ds)]:
        z=part(x,1)
        line(mode,*timesummary(z),assoc(z,part(v.frs,1))[2],*visit_fit(x,v))
    line('Mixed-model sensitivity. n, variance ratio, slope and plug-in SE, month 6 and 12 slopes,')
    line('delete-person range for baseline slope, then baseline intercept, 12 and 6 month intercept shifts and slope shifts')
    for mode,x in [('stance raw',v.stance),('stance screened',v.screen),
                   ('stance proxy',v.proxy),('DS raw',v.ds),('DS screened',np.where(v.flag,np.nan,v.ds)),
                   ('cadence',v.cad),('length',v.stride),('SV95C',v.sv95),('mean speed',v.speed),
                   ('length screened',np.where(v.flag,np.nan,v.stride)),
                   ('SV95C screened',np.where(v.flag,np.nan,v.sv95))]:
        m=interaction_fit(x,v)
        deleted=np.array([interaction_fit(x,v,k).b[1] for k in np.unique(v.group)])
        line(mode,m.n,m.ratio,m.b[1],m.se[1],m.b[1]+m.b[5],m.b[1]+m.b[4],
             deleted.min(),deleted.max(),*m.b[[0,2,3,4,5]])
    line('Checks against wheel distance. n, Pearson, Spearman, ordinary slope')
    for j,t in enumerate([0,6,12]):
        line('Visit '+str(t),*assoc(part(v.stance,j),part(v.wheel,j)))
    line('Visit 6 screened',*assoc(part(v.screen,1),part(v.wheel,1)))
    for tag,x in [('raw',v.stance),('screened',v.screen)]:
        ok=np.isfinite(x+v.wheel)
        X=np.column_stack([np.eye(10)[v.group],v.design[:,1:]])[ok]
        resid=np.eye(sum(ok))-X @ np.linalg.pinv(X)
        a,b=resid @ x[ok],resid @ v.wheel[ok]
        line('Subject and visit fixed effects '+tag+', n, r, slope',
             len(a),np.corrcoef(a,b)[0,1],np.polyfit(a,b,1)[0])
    line('Annual changes. n, Pearson, Spearman, slope on stance change')
    for tag,y in [('wheel',v.wheel),('TUG',v.tug),('cadence',v.cad),
                  ('projection',v.proj),('projection error',v.proj-v.wheel),
                  ('FRS all numeric',v.frs)]:
        x,z=paired(change(v.stance),change(y))
        line(tag,*assoc(x,z))
        if tag in ('wheel','TUG'):
            for rank in (False,True):
                line(tag+' permutation rank='+str(rank),*exact_permutation(x,z,rank))
            r=np.array([np.corrcoef(np.delete(x,i),np.delete(z,i))[0,1] for i in range(len(x))])
            line('Delete-person Pearson range',r.min(),r.max())
            line('Partial r adjusting change in projection, cadence individually',
                 partial(change(v.stance),change(y),change(v.proj)),
                 partial(change(v.stance),change(y),change(v.cad)))
    line('Baseline stance with separate TUG',*assoc(part(v.stance,0),part(v.tug,0)))
    incremental(v)
    line('Context only, assigned treadmill speeds in Frenkel-Toledo et al. 2005 Table 3')
    for tag,velocity,swing in [('control',[.97,1.09,1.21,1.33],[34.74,35.12,35.62,36.25]),
                               ('PD',[.84,.95,1.05,1.16],[32.39,33.02,33.62,33.89])]:
        slope=360*(velocity[-1]-velocity[0])/(swing[0]-swing[-1])
        line(tag+' projected metres per stance percentage point using extreme speed means',slope)
