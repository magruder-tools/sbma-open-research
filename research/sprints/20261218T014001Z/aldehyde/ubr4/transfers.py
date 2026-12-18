"""P57b/i/j, P57k.3, P59. Test external mouse cohorts and time courses.
Use one score per biological unit. No sample-specific results are written.
"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy import stats
root=Path(__file__).resolve().parents[1]
sys.path.extend([str(root),str(root.parent/'muscle')])
from neighborhood import compare,summary,evaluate
import state_inputs as si
from matrices import load
from train import load_training,as_symbol,cpm
from spatial import PANEL

MARKERS=list(dict.fromkeys('Aldh3a1 Sln Uchl1 Eda2r Ubr4 Ankrd1 Myog Chrng Runx1 Ncam1 Fbxo32 Trim63 Gadd45a Myh7 Myh2 Myh4 Ckm Ttn Myh3 Mymk Pdgfra Scn5a Gpx3 Hmox1 Aldh1a1 Aldh2 Nqo1 Nfe2l2 Ube2b Rbbp4 Rbbp7 Hat1 Hprt Rplp0 Nmrk2 Tnfrsf12a Gclm'.split()))
CODES={'hu':[('168h','0h')],'ar52':[('AR113Q','WT'),('ASO','AR113Q'),('ASO','WT')],
       'ar26':[('AR113Q','WT')],'ar5':[('AR113Q','WT')],
       'bac15':[('SBMA','rescue')],'bac26':[('SBMA','rescue')],
       'dn21ta':[('DEN','sham')],'dn21edl':[('DEN','sham')],'dn14':[('DENV','CTL')],
       'sca1':[('case','WT')],'r62':[('case','WT')],
       'gc':[('Male_CORT','Male_VEH'),('Female_CORT','Female_VEH')],
       'orx':[('WT_ORX','WT_SHAM'),('KO_SHAM','WT_SHAM'),('KO_ORX','KO_SHAM')],
       'dht':[('WT_DHT','WT_Empty'),('KO_DHT','KO_Empty'),('KO_Empty','WT_Empty')],
       'indarko':[('cARKO_Sham','Control_Sham'),('Control_DHT','Control_Sham'),('cARKO_DHT','cARKO_Sham')]}


def read_sets(sets):
    return {k:pd.read_csv(sets/(k+'_set.csv'),index_col=0) for k in ['naive','local']}


def markers(key,y,case,paired=False,unlinked=False,method='log2_per_million_plus_half'):
    result=[]
    case=np.asarray(case,bool)
    assert y.index.is_unique and np.isfinite(y.values).all()
    d=y.loc[:,case].mean(axis=1)-y.loc[:,~case].mean(axis=1)
    for gene in MARKERS:
        if gene not in y.index:continue
        x=y.loc[gene].to_numpy(float)
        z=evaluate(x,case,paired,unlinked)
        result.append([key,gene,method,paired,unlinked,sum(case),sum(~case),
                        np.mean(x[case]),np.mean(x[~case]),(d>d[gene]).sum()+1,len(d),*z])
    return result


def publish(mark,tests,out,prefix):
    out.mkdir(exist_ok=True,parents=True)
    df=pd.DataFrame(mark,columns='contrast gene method paired unlinked n_case n_control exposed reference descending_rank universe effect permutation assignments omit_min omit_max'.split())
    df.to_csv(out/(prefix+'_markers.csv'),index=False,float_format='%.9g')
    print(df.pivot(index='contrast',columns='gene',values='effect').reindex(columns='Aldh3a1 Sln Uchl1 Eda2r Ubr4 Ankrd1 Myog Mymk'.split()).round(3).to_string())
    summary(tests,out,prefix+'_scores.csv')


def datasets(cache):
    # Keep every input gene in library normalization where the original matrix permits it.
    for m in load(cache,list(CODES)):
        y=m.log().T.groupby(m.unit).mean().T
        g=m.group.groupby(m.unit).first().loc[y.columns]
        mode='log2_abundance_plus_half' if m.mode=='abundance' else 'log2_CPM_plus_half'
        for exposed,ref in CODES[m.name]:
            take=g.isin([exposed,ref])
            yield m.name+'_'+exposed+'_v_'+ref,y.loc[:,take],(g[take]==exposed).values,False,False,mode
    _,ar,sm,_=load_training(cache)
    x=as_symbol(np.log2(cpm(ar)+.5),sm)
    yield 'AR_KO',x,x.columns.str.startswith('ARKO'),False,False,'log2_CPM_plus_half'
    # Use the M09 per-million convention on uniquely mapped genes for remaining contrasts.
    for m in si.training(cache):
        z=np.log2(m.x+.5)
        group='DN' if m.key.startswith('day') else 'injured'
        mask=m.group.eq(group).values
        if group=='DN':
            key=lambda t:t.split('-')[-1]
        else:
            key=lambda t:t.replace('saline','').replace('injured','')
        assert list(map(key,z.columns[mask]))==list(map(key,z.columns[~mask]))
        yield m.key,z,mask,True,False,'log2_M09_'+m.kind+'_per_million_plus_half'
    # Avoid loading unneeded studies from the longer M09 route.
    ctx=si.heldout(cache,include_fpkm=False)
    for k,arms in [('surgery14',[('denervation','control')]),('mdx_mTR',[('mdx_mTR','WT')]),
                   ('cachexia',[('fasted','control'),('KIC','control')])]:
        m=next(ctx)
        assert k==m.key
        for exposed,ref in arms:
            mask=m.group.isin([exposed,ref])
            yield k+'_'+exposed,np.log2(m.x.loc[:,mask]+.5),m.group[mask].eq(exposed).values,False,k=='surgery14','log2_M09_'+m.kind+'_per_million_plus_half'
    m=si.fpkm(cache,si.mapping(cache))
    for exposed in ['PX','DX','MX']:
        mask=m.group.isin([exposed,'U'])
        yield 'injury_'+exposed,np.log2(m.x.loc[:,mask]+.5),m.group[mask].eq(exposed).values,False,False,'log2_M09_FPKM_per_million_plus_half'
    # Independent SBMA cohorts from the M06 and M05 loaders. Flag the disputed comparison.
    data,_=si.march.derive(cache)
    for age in (1,2):
        m=data[age,'count']
        yield 'AR100Q_month'+str(age),m.log(),m.group.eq('AR100Q').values,False,False,'log2_CPM_plus_half'
    for m in si.interventions.load(cache):
        for group,reference in [('disease','WT'),('treated','disease')]:
            if m.name=='amir' and reference=='WT':continue
            c=m.group.isin([group,reference])
            if group not in set(m.group)or reference not in set(m.group):continue
            yield m.name+'_'+group,m.log().loc[:,c],m.group[c].eq(group).values,False,m.name=='amir','log2_CPM_plus_half'


def main(cache,sets,out):
    r=read_sets(sets)
    mark=[];tests=[]
    for key,x,case,paired,unlinked,method in datasets(cache):
        print(key,flush=True)
        mark+=markers(key,x,case,paired,unlinked,method)
        tests+=compare(key,x,case,r,paired=paired,unlinked=unlinked)
    publish(mark,tests,out,'mouse')


if __name__=='__main__':main(*map(Path,sys.argv[1:]))
