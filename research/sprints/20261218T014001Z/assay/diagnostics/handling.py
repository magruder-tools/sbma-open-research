"""R13. Use paired data only to compute group statistics. No individual records exported."""
from offsets import *
from scipy.stats import rankdata
from collections import Counter
from bs4 import BeautifulSoup
import re
SHA=['81c8c62417f71aa04306f9c56da1488efcd1f6f8718331c0378f98e033f9d6e2',
     'c2c8f9d1117c4e3610cdf6d99eb0daca45c5b6e2be86328c837fe11d92d423ab',
     '6f2aacf77eb487580a8f4409df4af28841d1005f3c7c9e7e01f1e199d8b57b15',
     '78d7d2b2cc6e722b2a62d1af1bcd61e21ac68d13a30147067144dac514a4ba92']


def read(p,i):
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==SHA[i]
    if i==2:return BeautifulSoup(Path(p).read_bytes(),'xml')
    return openpyxl.load_workbook(p,data_only=True,read_only=True)


def paired(p):
    book=read(p,0)
    a,b=[list(t.values)for t in book.worksheets[:2]]
    assert a[1]==b[1] and [r[0]for r in a[2:]]==[r[0]for r in b[2:]]
    assert len(a)==21 and len(set(r[0]for r in a[2:]))==19 and len(set(a[1][1:]))==1463
    models=set(r[0]for r in list(book.worksheets[6].values)[2:])
    assert len(models)==551
    x,y=[np.array([r[1:] for r in mat[2:]],float) for mat in (a,b)]
    def cors(x,y):
        x=x-x.mean(0)
        y=y-y.mean(0)
        return (x*y).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum(0))
    d=x-y
    assert np.max(abs(np.median(d,0)))<2.1e-16
    assert Counter((abs(d)<1.e-8).sum(0))=={1:1454,2:9}
    nmin=np.min([cors(np.delete(x,j,0),np.delete(y,j,0))for j in range(19)],0)
    names=list(a[1][1:])
    return pd.DataFrame(dict(name=names,column=np.arange(2,1465),
        model=[g in models for g in names],pair_r=cors(x,y),pair_rank=cors(rankdata(x,axis=0),rankdata(y,axis=0)),
        pair_min_r=nmin,pair_mad=np.median(abs(d),0),pair_sd=np.std(d,axis=0,ddof=1)))


def stress(p):
    y=read(p,1)
    a=list(y.worksheets[0].values)
    z=[dict(oid=r[1],hem_row=i,ht=r[3],blood=r[5],hem=r[7],freeze=r[9])
       for i,r in enumerate(a[2:],3)if r[1] is not None]
    data=pd.DataFrame(z)
    assert len(z)==1472 and len(set(data.oid))==1472
    return data


def matrix(p):
    alias={'CAIX':'CA9','CASP-8':'CASP8','CD40-L':'CD40LG','CSF-1':'CSF1','Gal-1':'LGALS1',
        'Gal-9':'LGALS9','HO-1':'HMOX1','IFN-gamma':'IFNG','IL-1 alpha':'IL1A','IL8':'CXCL8',
        'MCP-1':'CCL2','MCP-2':'CCL8','MCP-3':'CCL7','MCP-4':'CCL13','MUC-16':'MUC16',
        'PDGF subunit B':'PDGFB','PD-L1':'CD274','PD-L2':'PDCD1LG2','TIE2':'TEK',
        'TRAIL':'TNFSF10','TWEAK':'TNFSF12','VEGFR-2':'KDR'}
    table=read(p,2).find('table-wrap',id='Tab3').find_all('tr')[1:]
    vals=[]
    for j,r in enumerate(table,1):
        row=[t.get_text(strip=True)for t in r.find_all('td')]
        if max(float(x)for x in row[4:6])>=75:continue
        name=re.findall(r'\(([^()]+)\)',row[0])[-1]
        try:v=float(row[6].replace(',','.'))
        except ValueError:continue
        vals.append(dict(name=alias.get(name,name),exact=name not in alias,
                         mt_row=j,mat=np.log2(v)))
    assert len(vals)==86
    return pd.DataFrame(vals)


def mesa(p):
    z=read(p,3)
    ids={}
    pos={}
    lod=list(z.worksheets[16].values)[2:]
    cor=list(z.worksheets[2].values)[3:]
    assert len(lod)==len(cor)==2708
    for i,r in enumerate(lod,3):
        ob=(r[7],r[12],r[13],r[14])
        assert r[12]==1889 and abs(r[13]/r[12]*100-r[14])<1e-8
        assert ids.setdefault(r[2],ob)==ob
        pos[(r[0],r[1],r[2])]=(i,r[9])
    results=[]
    for i,r in enumerate(cor,4):
        oid=r[4]
        level,total,low,pct=ids[oid]
        j,ls=pos[(r[0],r[3],oid)]
        results.append(dict(oid=oid,seq=r[3],uniprot=r[0],cor_row=i,lod_row=j,Olow=low,
                            Slow=ls,threshold=level,M=1-low/total,cross_r=r[6],alternate_r=r[7],order=r[5]))
    assert len(ids)==2172
    return pd.DataFrame(results)

def analyze(a,p,h,c,m,sbma):
    from collections import defaultdict
    raw=openpyxl.load_workbook(sbma,read_only=True,data_only=True)
    names=set(v[0]for v in list(raw['Fig4'].values)[2:]) & set(a.name)
    print('panel',len(names),list(sorted(str(x)for x in names))[:6])
    assert len(names)==40 and set(FOCUS)<=names
    # Suppress row-specific export. Join one median per Olink ID for broad assessment.
    probe=m.groupby('oid').agg(M=('M','first'),threshold=('threshold','first'),cross=('cross_r','median'),
             alt=('alternate_r','median'),nseq=('seq','size'),Smax=('Slow','max'),Olow=('Olow','first')).reset_index()
    assert not p.name.duplicated().any() and not c.name.duplicated().any()
    d=a.merge(p,how='left',on='name').merge(h,how='left',on='oid').merge(c,how='left',on='name').merge(probe,how='left',on='oid')
    assert len(d)==2914
    print('matching names',len(d.ht.dropna()),sum(d.name==d.ht))
    for k in ['M','mat','pair_r','hem','freeze']:
        print(k,d[k].count())
    co=[]
    for field in ['mat','pair_r','pair_rank','pair_min_r','pair_sd','pair_mad','hem','freeze','M','threshold','cross','alt']:
        masks={'all':d.index==d.index,'K_gt999':d.K>.999,'U_full':d.U==1,
               'U_full_N_le16':(d.U==1)&(d.detected_N<=16),'U_full_N_zero':(d.U==1)&(d.N==0)}
        if field.startswith('pair'):masks['validated']=d.model==True
        if field=='mat':masks['exact']=d.exact==True
        for label,mask in masks.items():
            g=d[mask&d[field].notna()]
            y=g[field]
            opts=dict(external=field,subset=label,n=len(y),positive=sum(y>0),negative=sum(y<0),
                      abs_gt05=sum(abs(y)>.5),median=y.median(),q1=y.quantile(.25),q3=y.quantile(.75))
            cols=['N','U','K','delta_detection','diffd','diffz','ndelta','udelta']
            for method in ['pearson','spearman']:
                if len(g)>=10:r=g[[field]+cols].corr(method=method)[field]
                for k in cols:opts[method[0]+'_'+k]=r[k] if len(g)>=10 else np.nan
            co.append(opts)
    pd.DataFrame(co).to_csv(here('comparisons.csv'),index=False,float_format='%.9g')
    # Only derived statistics and selected workbook locators on focal targets.
    chosen=d[d.name.isin(FOCUS)]
    chosen['name oid column model pair_r pair_rank pair_min_r pair_sd pair_mad hem_row hem freeze'.split()].to_csv(here('paired.csv'),index=False,float_format='%.9g')
    cp=a[a.name.isin(names)][['name','oid']].merge(m,how='left',on='oid')
    cp[['name','oid','seq','cor_row','lod_row','Olow','Slow','cross_r','alternate_r']].to_csv(here('probes.csv'),index=False,float_format='%.9g')
    print('panel MESA',len(cp),cp.cross_r.count(),cp.name[cp.cross_r.isna()].tolist())
    dist=[]
    e=chosen[chosen.name=='EDA2R'].cross.iloc[0]
    for label,mask in [('any',d.M.notna()),('single',d.nseq==1),
            ('both_above_single',(d.nseq==1)&(d.Smax==0)&(d.Olow==0)),
            ('both_above_single_cv5',(d.nseq==1)&(d.Smax==0)&(d.Olow==0)&(d.cv_pct<=5)),
            ('SBMA40',d.name.isin(names)),('SBMA40_single',d.name.isin(names)&(d.nseq==1))]:
        v=d[mask&d.M.notna()].cross
        dist.append(dict(group=label,n=len(v),below_EDA2R=sum(v<e),median=v.median(),
                         q1=v.quantile(.25),q3=v.quantile(.75),over_half=sum(v>=.5)))
    save(here('agreement.csv'),dist)


if __name__=='__main__':
    j,k,p,h,c,m=sys.argv[1:7]
    analyze(build(j,k),paired(p),stress(h),matrix(c),mesa(m),j)
