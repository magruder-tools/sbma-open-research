"""P61k,l. Aggregate-only audit of Figure 8a in Marchioretti et al.
Evaluate entered measurements and graph geometry separately.
No individual clinical records, lane values or inferred identities are written.
"""
from pathlib import Path
import io,hashlib,zipfile,re,sys,urllib.request,itertools
import pymupdf,openpyxl
import pandas as pd
import numpy as np
from scipy import stats
SOURCES={
  "march.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/PMC9902403.1.pdf",
    "845c358d9b77a8b271bfdb41f70d556148d3a381454e4c2f203763e83f14cf99"
  ],
  "march.zip": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM7_ESM.zip",
    "a4527e9087197570a84fb6209f97599bf606fb0cea43f6101672eaae4ee7326b"
  ],
  "marchsi.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM1_ESM.pdf",
    "cd84889bdf4ad64ac615d9831dd7c0d07c66b2127ad905211101701d9625e524"
  ],
  "marchpr.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM2_ESM.pdf",
    "17c49c87aacf6eb05b0abf58eaa6ffe090df0da1a49f3aed076bdc1930c6af31"
  ],
  "marchrs.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM6_ESM.pdf",
    "379edb85e09c5d771e5a79b33ac8f217cdedd6021e4047bb0c34b121fd10ec02"
  ]
}
TESTS=['ryr1','serca1','casq','sln','pv']
SLOTS={'sln':(2,6),'serca1':(7,11),'ryr1':(12,17),'pv':(18,22),'casq':(23,27)}
XBASE={'ryr1':267.06,'serca1':322.85,'casq':376.54,'pv':430.44,'sln':486.23}


def inputs(folder,fetch=False):
    folder.mkdir(parents=True,exist_ok=True)
    for name,(url,sha)in SOURCES.items():
        file=folder/name
        if fetch and not file.exists():
            with urllib.request.urlopen(url,timeout=90)as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==sha
            file.write_bytes(data)
        assert hashlib.sha256(file.read_bytes()).hexdigest()==sha


def workbook(folder):
    with zipfile.ZipFile(folder/'march.zip')as z:
        raw=openpyxl.load_workbook(io.BytesIO(z.read('Raw data - Marchioretti et al.xlsx')),read_only=True,data_only=True)
        sx=openpyxl.load_workbook(io.BytesIO(z.read('statistica summary.xlsx')),read_only=True,data_only=True)
        a=list(raw['Figure 8a'].values)
        s=list(sx['FIG 8'].values)
    assert a[0][1:3]==('Controls','Patients')
    assert a[1][2].startswith('Bubble') and a[20][1]=='Outlier'
    for j,name in enumerate(TESTS):
        k,l=SLOTS[name]
        assert a[k-1][0].lower()==name and 'AR100Q 2M' in s[j+1][1] and name in s[j+1][1].lower()
        v=[np.array([b for b in col if isinstance(b,(float,int))],float) for col in list(zip(*a[k-1:l]))[1:3]]
        df,t,p=map(float,re.findall(r'[\d.]+',s[j+1][2]))
        yield name,*v,df,t,p


def rank(x,y):
    return (np.sum(y[:,None]>x)+.5*np.sum(y[:,None]==x))/len(x)/len(y)


def exact(x,y):
    # Unrestricted label permutations conditional on the measured groups and exchangeability.
    z=np.r_[x,y]
    n=len(x)
    picks=np.array(list(itertools.combinations(range(len(z)),n)))
    def stat(t):return abs(t[:n].mean()-t[n:].mean())
    def p(t):
        a=t[picks].sum(axis=1)
        d=np.abs(a/n-(t.sum()-a)/len(y))
        return (d>=stat(t)-1.e-10).mean()
    return len(picks),p(z),p(stats.rankdata(z))


def calculate(x,y):
    r=stats.ttest_ind(x,y,equal_var=True)
    w=stats.ttest_ind(x,y,equal_var=False)
    vals=[stats.ttest_ind(np.delete(x,i),y).pvalue for i in range(len(x))]
    vals+=[stats.ttest_ind(x,np.delete(y,i)).pvalue for i in range(len(y))]
    return [len(x),len(y),x.mean(),y.mean(),rank(x,y),abs(r.statistic),r.pvalue,w.pvalue,*exact(x,y),min(vals),max(vals)]


def graphical(folder):
    pdf=pymupdf.open(folder/'march.pdf')
    g=pdf[12].get_drawings()
    for name,axis in XBASE.items():
        # Read six ticks directly from the PDF, verify equal spacing and y calibration.
        ticks=sorted([d['rect'].y0 for d in g if d['type']=='s' and abs(d['rect'].x1-axis)<.05
              and 1.5<d['rect'].width<1.8 and d['rect'].height<.01 and 250<d['rect'].y0<306])
        assert len(ticks)==6 and max(abs(np.diff(ticks)-10.75))<.05
        def level(v):return (ticks[-1]-v)*2.5/(ticks[-1]-ticks[0])
        groups=[];geometry=[]
        for offset in [12.13,26.14]:
            mid=axis+offset
            dots=[];caps=[];bars=[]
            for d in g:
                r=d['rect'];u=(r.x1+r.x0)/2
                v=(r.y1+r.y0)/2
                if abs(u-mid)>4 or not 249<v<307:continue
                if (d['type']=='fs' and d['fill']==(0.,0.,0.) and 1.1<r.width<1.3 and
                    1.1<r.height<1.3 and [i[0] for i in d['items']]==4*['c']):dots.append(level(v))
                # Prefer bar stroke (height at its center) over rectangle fill.
                if d['type']=='s' and 8.5<r.width<9.5 and abs(r.y1-ticks[-1])<.05:
                    bars.append(level(r.y0))
                if d['type']=='s':
                    for t in d['items']:
                        if t[0]=='l' and 4.5<abs(t[1].x-t[2].x)<4.8 and abs(t[1].y-t[2].y)<.01:
                            caps.append(level(t[1].y))
            assert len(dots) in (3,4,5,6) and len(caps)==2 and len(bars)==1,(name,offset,len(dots),len(caps),len(bars))
            a=np.array(dots)
            groups.append(a)
            geometry.append([name,'control' if offset<20 else 'SBMA',len(dots),a.mean(),stats.sem(a),bars[0],np.mean(caps),np.ptp(caps)/2])
        yield name,*groups,geometry


def summary(folder,out):
    inputs(folder)
    z=pymupdf.open(folder/'marchsi.pdf')[1].get_text()
    b,c=z.split('SBMA')[1:3]
    assert [i.count('vastus')for i in (b,c)]==[6,4]
    assert b.count('quadriceps')==c.count('quadriceps')==1
    g={k:(x,y,meta) for k,x,y,meta in graphical(folder)}
    results=[];dig=[];alt=[]
    for name,x,y,df,t,p in workbook(folder):
        assert len(x)+len(y)-2==df
        vals=calculate(x,y)
        results.append([name,'sheet',*vals,t,p])
        a,b,geo=g[name]
        dig.extend(geo)
        if name=='sln':
            assert len(b)==5 and len(y)==4
            # This is a separate graphical sensitivity. Do not assign a dot to a lane.
            assert np.min(abs(a[:,None]-b))<1e-5
            assert np.max(abs(np.sort(b)[1:]-np.sort(y)))<.004
            assert np.max(abs(np.sort(a)-np.sort(x)))<.004
            for j in range(len(x)+1):
                # Ordering only. A fifth unmeasured value can beat j of the controls.
                order=np.arange(9)
                below=order[:4]+(order[:4]>=j)
                rest=order[~np.isin(order,below)]
                alt.append([j,rank(below,rest),exact(below,rest)[2]])
        else:
            assert len(a)==len(x) and len(b)==len(y)
        results.append([name,'graph',*calculate(a,b),np.nan,np.nan])
    cols='marker source n_control n_case mean_control mean_case prob_higher t student welch allocations exact_difference exact_rank omit_min omit_max summary_t summary_p'
    q=pd.DataFrame(results,columns=cols.split())
    h=pd.DataFrame(dig,columns='marker group dots mean_dots sem_dots bar_height cap_center cap_half_width'.split())
    u=pd.DataFrame(alt,columns=['extra_beats','prob_higher','exact_rank'])
    out.mkdir(parents=True,exist_ok=True)
    for s,v in [('group',q),('geometry',h),('missing',u)]:
        v.to_csv(out/(s+'.csv'),index=False,float_format='%.10g')
        print(v.round(6).to_string(index=False))


if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    inputs(folder,'--fetch' in sys.argv)
    summary(folder,out)
