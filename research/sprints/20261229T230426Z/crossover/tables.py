"""Read aggregate values from the versioned MEXPRESS paper and supplement.
Each array stores reported treatment, period and summary dimensions, never individual records.
"""
from pathlib import Path
import sys, hashlib, csv, re, urllib.request, math
import fitz, numpy as np
HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Use normal Python with assertions enabled')

def inputs():
    if len(sys.argv)!=3:raise SystemExit('Use: python3 SCRIPT.py SOURCE_CACHE RESULTS')
    paths=[Path(q) for q in sys.argv[1:]]
    for p in paths:p.mkdir(exist_ok=True,parents=True)
    return paths

def source(cache,name):
    with (HERE/'sources.tsv').open() as f:
        info,=[x for x in csv.DictReader(f,delimiter='\t') if x['file']==name]
    p=cache/name
    if p.exists():v=p.read_bytes()
    else:
        with urllib.request.urlopen(info['url'],timeout=60) as f:v=f.read(int(info['bytes'])+1)
    # The registry client saves a trailing newline. The direct API can omit it.
    if name.endswith('.json') and len(v)+1==int(info['bytes']) and not v.endswith(b'\n'):
        v+=b'\n'
    if len(v)!=int(info['bytes']) or hashlib.sha256(v).hexdigest()!=info['sha256']:
        raise ValueError('Version changed: '+name)
    if not p.exists():
        with p.open('xb') as f:f.write(v)
    return v

def save(out,label,rows):
    def fmt(x):
        if isinstance(x,(float,np.floating)):
            return format(x,'.10g') if math.isfinite(x) else ''
        return str(x)
    with (out/(label+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:w.writerow({k:fmt(v) for k,v in r.items()})

keys=['latency_gap','latency_room','latency_cold','CMAP_gap','CMAP_room','CMAP_cold','ALSFRS_R',
      'SBMAFRS','tongue_kPa','grip_room_kg','grip_cold_kg','cycles_room','cycles_cold',
      'walk_sec','FVC_pct','PEF_pct']
units=['ms']*3+['mV']*3+['points']*2+['kPa','kg','kg','cycles','cycles','seconds','pct','pct']
def read(cache):
    main=fitz.open('pdf',source(cache,'PMC9639628.pdf'))
    sup=fitz.open('pdf',source(cache,'ACN3-9-1702-s001.pdf'))
    def lines(doc,start,end):
        return [z.strip().replace('\x01','±').replace('\x03','-') for j in range(start-1,end)
             for z in doc[j].get_text().splitlines() if z.strip() and z.strip()!=str(j+1)]
    def get(a):
        return np.array([list(map(float,r.split(' ± '))) for r in a])
    def position(t):
        p=[i for i,s in enumerate(t) if s=='Placebo']
        assert len(p)==16
        for k,token in [(6,'ALSFRS-R'),(7,'SBMAFRS'),(8,'Tongue pressure'),(12,'under cold'),(15,'%PEF')]:
            assert token in ' '.join(t[p[k]-2:p[k]])
        return p
    s4=lines(sup,11,17);s6=lines(sup,20,26);s5=lines(sup,18,19);t4=lines(main,9,9)
    p4,p6,pt=map(position,[s4,s6,t4])
    carry=[float(r) for r in s5 if re.fullmatch(r'(?:0\.\d+|1)',r)]
    assert len(carry)==32
    row={}
    for k,tag in enumerate(keys):
        a,b,q=p4[k],p6[k],pt[k]
        for t,j,d in [(s4,a,6),(s6,b,3),(t4,q,2)]:
            assert t[j+d+1]=='Mexiletine'
        assert s4[a+14].startswith('Differences') and s6[b+8].startswith('Differences')
        # First dimension P, M. Second period 1, 2. Third baseline, follow-up, change. Last mean, SD.
        periods=np.stack([get(s4[start:start+6]).reshape(2,3,2) for start in (a+1,a+8)])
        printed=np.array(list(map(float,s4[a+15:a+21]))).reshape(2,3)
        # First dimension P, M, M minus P. Second prior, no prior, total. Last mean, SD.
        prior=np.stack([get(s6[start:start+3]) for start in (b+1,b+5,b+9)])
        summary=np.stack([get(t4[start:start+2]) for start in (q+1,q+4)])
        coef=np.array(list(map(float,re.findall(r'-?\d+\.\d+',t4[q+6]+' '+t4[q+7]))))
        assert coef.shape==(4,) and coef[1]<coef[0]<coef[2]
        row[tag]=(periods,printed,prior,summary,coef,carry[2*k:2*k+2])
    assert row['ALSFRS_R'][4].tolist()==[.51,-.1,1.12,.094]
    assert row['tongue_kPa'][4].tolist()==[1.33,.2,2.45,.023]
    assert row['cycles_cold'][4].tolist()==[1.43,.59,2.27,.002]
    return row
if __name__=='__main__':
    c,o=inputs()
    for name,(p,d,q,t,coef,cp) in read(c).items():
        print(name,'change vs implied',np.round(p[:,:,2,0]-p[:,:,1,0]+p[:,:,0,0],3).ravel(),
              'S4 vs cells',(d[:,2]-p[1,:,2,0]+p[0,:,2,0]).round(3),
              'S6 vs implied',round(q[-1,-1,0]-(p[1,:,2,0]-p[0,:,2,0]).mean(),3),cp)
