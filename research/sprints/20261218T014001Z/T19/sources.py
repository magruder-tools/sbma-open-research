"""Read public CDC survey files locally or in memory, retaining only aggregates on disk."""
from hashlib import sha256
from pathlib import Path
import io,csv,urllib.request
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
YEAR={'G':2011,'H':2013,'I':2015,'P':2017,'L':2021}
FILES=['DEMO','BMX','FASTQX','TST','MCQ','DIQ','GLU']

def put(name,rows):
 df=pd.DataFrame(rows)
 assert not set(df.columns).intersection({'SEQN','SDMVSTRA','SDMVPSU','RIDAGEYR','BMXBMI','RIAGENDR'})
 df.to_csv(BASE/(name+'.csv'),index=False,float_format='%.7g')

def source(z,part):
 name=('P_'+part if z=='P' else part+'_'+z)+'.xpt'
 url='https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/'+str(YEAR[z])+'/DataFiles/'+name
 return name,url

def read_part(z,part,source_dir):
 name,url=source(z,part)
 with (BASE/'manifest.csv').open() as stream:
  row=next(r for r in csv.DictReader(stream) if r['file']==name)
 if source_dir:
  data=(Path(source_dir)/name).read_bytes()
 else:
  with urllib.request.urlopen(url,timeout=90) as f:data=f.read()
 if sha256(data).hexdigest()!=row['sha256']:raise ValueError('Public file changed. Review the revision before treating this run as a replication: '+name)
 df=pd.read_sas(io.BytesIO(data),format='xport').set_index('SEQN',verify_integrity=True)
 # Some pandas XPORT readers decode IBM numeric zero as 5.397605e-79.
 return df.mask(df.abs()<1e-65,0.)

def cycle(z,source_dir,keep_index=False):
 def part(name):return read_part(z,name,source_dir)
 mec='WTMECPRP' if z=='P' else 'WTMEC2YR'
 base=part('DEMO')[[mec,'RIAGENDR','RIDAGEYR','RIDRETH3','SDMVSTRA','SDMVPSU']]
 base=base.loc[base[mec]>0].rename(columns={mec:'w_mec'})
 demo=base.rename(columns={'RIDAGEYR':'age','RIDRETH3':'group','SDMVSTRA':'s','SDMVPSU':'u'})
 labweight={'P':'WTTSTPP','L':'WTPH2YR'}.get(z)
 lab=part('TST')
 fields=['LBX'+k for k in ['TST','EST','AND'] if 'LBX'+k in lab]
 if labweight:fields.append(labweight)
 ff=part('FASTQX').rename(columns={'PHDSESNZ':'PHDSESN'})
 meal=ff.PHAFSTHR+ff.PHAFSTMN/60
 duration=meal.copy()
 for i,k in enumerate(['COF','ALC','GUM','ANT','SUP']):
  q=ff[f'PHQ0{i+2}0']
  recent=(ff['PHA'+k+'HR']+ff['PHA'+k+'MN']/60).where(q==1,np.inf).where(q.isin([1,2]))
  duration=np.minimum(duration,recent)
 ff['foodfast']=meal;ff['fast']=duration
 fg='WTSAFPRP' if z=='P' else 'WTSAF2YR'
 d=demo.join([lab[fields],part('BMX')[['BMXBMI','BMXHT','BMXWT']],ff[['PHDSESN','fast','foodfast']],
              part('MCQ')[['MCQ220']],part('DIQ')[['DIQ010']],part('GLU')[[fg]]],how='left')
 d['bmi']=d.BMXBMI;d['w']=d[labweight] if labweight else d.w_mec
 d['wf']=d[fg];d['cycle']=z
 d['base']=(d.RIAGENDR==1)&d.age.between(37,79)
 assert d.s.notna().all() and d.u.notna().all()
 assert (d.groupby('s').u.nunique()>=2).all()
 return d if keep_index else d.reset_index(drop=True)
