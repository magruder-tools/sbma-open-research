"""Compare new two-site ranks with the separately sampled UCL data.
Use after replicate.py and stress.py. Transcription and axes from supplement p.1.
"""
from pathlib import Path
import sys,io,itertools
import pandas as pd
import numpy as np
import fitz
from PIL import Image
from crosswalk import HERE,source,save
def run(folder,out):
    raw=pd.read_csv(HERE/'replication13.csv')
    j=pd.read_csv(out/'joint_screen.csv')
    m=raw.merge(j[j.selected],on='Protein',validate='one_to_one')
    m['hit']=~m.stars.isin(['trend','ns'])
    assert len(m)==13 and m.hit.sum()==10
    # Whole native embedded 1428 by 1341 figure, local origin (693,0).
    with fitz.open(source(folder,'jci.insight.176383.sd.pdf')) as pdf:
        f,=pdf[0].get_images()
        a=np.array(Image.open(io.BytesIO(pdf.extract_image(f[0])['image'])).convert('RGB')).astype(int)
    assert a.shape[:2]==(1341,1428)
    # Native pixel measurements. 0 at (422,548), 5 at x=721, -5 at 123,
    # -log10 p=10 at y=76. Axis and center allowances deliberately coarse.
    def null(i):return np.where(i.hit,0.,np.nan)
    for _,r in m[m.hit].iterrows():
        x,y=693+int(r.x),int(r.y)
        c=np.median(a[y-2:y+3,x-2:x+3],axis=(0,1))
        assert (c[0]-c[2])*(1 if r.direction_C=='up' else -1)>90,(r.Protein,c)
    m['figB_log2']=(m.x-422)/59.8
    m['figB_logp']=(548-m.y)/47.2
    # Coordinate error envelope, not statistical confidence intervals.
    m['x_abs_low']=(abs(m.x-422)-5)/60.2
    m['x_abs_high']=(abs(m.x-422)+5)/59.4
    m['logp_low']=(548-m.y-5)/47.6
    m['logp_high']=(548-m.y+5)/46.8
    m['p_low']=10**(-m.logp_high)
    m['p_high']=10**(-m.logp_low)
    for k in [13,40,1536]:
        m['bonf'+str(k)]=np.where(m.p_high<.05/k,'yes',np.where(m.p_low<.05/k,'border','no'))
    assert (m.direction_C==np.where(m.NIH>0,'up','down')).all()
    assert (m.loc[m.hit,'figB_log2']*m.loc[m.hit,'NIH']>0).all()
    # Check coarse stars against volcano, do not force a match.
    for i,r in m[m.hit].iterrows():
        k=int(r.stars)
        lo,hi=[(0,1),(.01,.05),(.001,.01),(.0001,.001),(0,.0001)][k]
        m.loc[i,'star_overlap']=bool(r.p_low<hi and r.p_high>=lo)
    cols=['Protein','stars','hit','direction_C','NIH','UCL','bound','floor','m0_raw_2dir','min_LOD','figB_log2','figB_logp','x_abs_low','x_abs_high','p_low','p_high','star_overlap','bonf13','bonf40','bonf1536']
    save(m[cols].sort_values('bound',ascending=False),out,'independent')
    summary=[]
    y=m.hit.to_numpy()
    for name,arr in [('lower bound',m.bound),('minimum shift',m.floor),('weaker site evidence',-m.m0_raw_2dir),('minimum detection',m.min_LOD)]:
        x=np.array(arr)
        def wins(k,z):
            diff=x[z & k][:,None]-x[~z & k]
            return (diff>0).sum()+.5*(diff==0).sum()
        k=np.ones(len(m),bool)
        val=wins(k,y)
        v=np.array([wins(k,~np.isin(np.arange(13),ix)) for ix in itertools.combinations(range(13),3)])
        check=[wins(np.arange(13)!=j,y)/(27 if y[j] else 20) for j in range(13)]
        assert len(v)==286
        summary.append(dict(score=name,wins=val,pairs=30,fraction=val/30,as_high=(v>=val).sum(),placements=len(v),
                             omit_one_min=min(check),omit_one_max=max(check)))
    save(summary,out,'rank_check')
if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
