"""One row per published marker. Secondary, post hoc sensitivity across three cohorts."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from crosswalk import HERE,save
out=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'results'
def get(n):return pd.read_csv(out/(n+'.csv'))
d=get('joint_screen').query('selected').set_index('Protein')
j=get('independent').set_index('Protein')
a=get('activity')
c=get('function_checks')
d=d[['NIH','UCL','min_LOD','bound','m0_bonf','m0_holm','m0_bh','m50_holm','m100_holm']].copy()
d['separate_UCL_stars']=j.stars
d['separate_UCL_figB_log2']=j.figB_log2
d['separate_UCL_figB_p_hi']=j.p_high
# Conditional on externally selected markers in a fresh sample, fixed roster,
# valid two-sided tests and agreeing direction. Split 0.05 across two stages.
for k in [13,40]:
    d[f'three_groups_figB_{k}']=((d.m0_bonf<.025)&(d.separate_UCL_figB_p_hi<.025/k)).where(d.separate_UCL_stars.notna())
    d[f'three_groups_figC_{k}']=((d.m0_bonf<.025)&(d.separate_UCL_stars.isin(['4','3']) if k==13 else d.separate_UCL_stars.eq('4'))).where(d.separate_UCL_stars.notna())
for study,trait,short in [('NIH','Thigh.MRI.Muscle.Fat.Fraction','thigh'),('UCL','Creatine.Kinase','CK'),('UCL','6MWT','6MWT'),('UCL','Walking','walk_item'),('UCL','Stairs','stairs')]:
    f=c[c.Study.eq(study)&c.Trait.eq(trait)].set_index('Protein')
    assert len(f)==len(d)
    for label in ['r','P','p_Holm_40']:
        d[f'{study}_{short}_{label}']=f[label]
for h in [0,.5,1,3,24]:
    f=a[a.setting.eq('cycling')&a.h.eq(h)].set_index('Protein')
    d['cycling_'+str(h)+'h_SD']=f.beta
    d['cycling_'+str(h)+'h_pooled_q']=f.pooled
save(d.reset_index(),out,'panel')
print(d.groupby(['three_groups_figB_13','three_groups_figC_13']).size())
print(d[d.three_groups_figB_13==True].index)
