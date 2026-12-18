"""B09a. US reference calibration. No individual data output.
Read https://www.cdc.gov/nchs/policy/data-user-agreement.html before use.
Statistical analysis of same-cycle public modules only.
"""
from pathlib import Path
import hashlib,sys,io,csv,requests
import pandas as pd,numpy as np
root=Path(__file__).resolve().parents[1]
inp={r['source']:r for r in csv.DictReader((root/'inputs.tsv').open(),delimiter='\t')}
def read(name,cycle):
    key=f'{name}_{cycle}.xpt'
    meta=inp[key]
    year=2011+2*'GHIJ'.index(cycle)
    assert meta['url']==f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{key}'
    if len(sys.argv)==1:
        r=requests.get(meta['url'],timeout=120)
        r.raise_for_status()
        b=r.content
    else:
        path=next(Path(x)/key for x in sys.argv[1:] if (Path(x)/key).exists())
        b=path.read_bytes()
    assert len(b)==int(meta['bytes']) and hashlib.sha256(b).hexdigest()==meta['sha256']
    a=pd.read_sas(io.BytesIO(b),format='xport').set_index('SEQN',verify_integrity=True)
    # SAS zero can import as approximately 5e-79. Preserve missing values.
    num=a.select_dtypes('number').columns
    a[num]=a[num].mask(a[num].abs()<1e-10,0)
    return a
def save(key,rows):
    out=root/'results';out.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(out/(key+'.csv'),index=False,float_format='%.10g',lineterminator='\n')
def process(c):
    demo=read('DEMO',c)
    d=demo[demo.WTMEC2YR>0][['RIAGENDR','RIDAGEYR','RIDRETH3','RIDEXMON','WTMEC2YR','SDMVSTRA','SDMVPSU']].rename(
       columns=dict(RIDAGEYR='age',RIDRETH3='category',RIDEXMON='season',WTMEC2YR='weight'))
    design=d[['SDMVSTRA','SDMVPSU']].drop_duplicates().copy()
    design['cycle']=c
    men=d[(d.RIAGENDR==1)&d.age.between(40,59)].copy()
    size=read('BMX',c)[['BMXHT','BMXWT']].rename(columns=dict(BMXHT='height',BMXWT='mass'))
    a=men.join(size,validate='one_to_one').join(read('DXX',c),validate='one_to_one')
    limbs=['LA','RA','LL','RL']
    flags=['DXA'+z+k for z in limbs+['TR','HE'] for k in ('BV','TV')]
    ok=(a.DXAEXSTS==1)&a[flags].eq(0).all(axis=1)
    w=a[ok].copy()
    w['alst']=w[['DXD'+z+'LE' for z in limbs]].sum(axis=1,min_count=4)/1000
    w['fat']=w.DXDTOFAT/1000
    w['lean']=w.DXDTOLE/1000
    w['smi']=w.alst/(w.height/100)**2
    w=w[['age','category','season','weight','height','mass','SDMVSTRA','SDMVPSU','alst','fat','lean','smi']].dropna()
    assert len(w)==[623,720,604,471]['GHIJ'.index(c)]
    n=len(w)
    w=w.join(read('VID',c)[['LBXVIDMS']],validate='one_to_one')
    w=w[w.LBXVIDMS.notna()].copy()
    w['vitD']=w.LBXVIDMS/2.5
    w['cycle']=c
    assert set(w.season)=={1,2}
    w=w.join(read('DSQTOT',c)[['DSDCOUNT','DSQTVD']],validate='one_to_one')
    no=w.DSDCOUNT.eq(0)
    pos=w.DSQTVD.gt(0)
    w['no_supplements']=no
    w['no_D_amount']=(~no&~pos).astype(float)
    w['ln_ten']=np.log1p(w.DSQTVD.where(pos,0)/10)
    w['listed_D']=pos.astype(float)
    questions=['PAQ605','PAQ620','PAQ635','PAQ650','PAQ665']
    w=w.join(read('PAQ',c)[questions+['PAD680']],validate='one_to_one')
    w['sit_h']=w.PAD680.where(w.PAD680.between(0,1440))/60
    acts=[]
    for k in questions:
        w[k]=w[k].map({1:1.,2:0.})
        acts.append(k)
    flow=dict(cycle=c,men_examined=len(men),body_sample=n,vitD=len(w),
              activity_complete=len(w.dropna(subset=acts+['sit_h'])),no_supplements=int(no.sum()),
              D_listed=int(pos.sum()),other_supplement_or_unknown=int(w.no_D_amount.sum()))
    assert not (pos&no).any()
    return w.reset_index(drop=True),design.reset_index(drop=True),flow
def load():
    rec=[process(k) for k in 'GHIJ']
    x=pd.concat([r[0] for r in rec],ignore_index=True)
    design=pd.concat([r[1] for r in rec],ignore_index=True)
    save('flow',[r[2] for r in rec])
    return x,design
if __name__=='__main__':load()
