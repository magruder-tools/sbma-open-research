"""Compare Figure 3B of Choi et al. against the two male discovery groups.
Usage: python crosswalk.py CACHE [OUTPUT]. Re-fetch missing public files from sources.tsv.
"""
import hashlib,csv,sys,urllib.request,io
from pathlib import Path
import numpy as np
import pandas as pd
import fitz
from PIL import Image
from scipy.stats import t,norm,binom
from scipy.special import stdtridf
HERE=Path(__file__).resolve().parent
EIGHT="AFM FETUB FBLN1 IGFBP2 CFHR5 F13B COMP CRTAC1".split()
LABS="ALT AST CK Cholesterol Creatinine FFA Free_Testosterone GGT GH Glucose IGF1 Insulin Testosterone Triglycerides".split()
def source(folder,filename):
    folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
    row,=[r for r in csv.DictReader(open(HERE/'sources.tsv'),delimiter='\t') if r['file']==filename]
    f=folder/filename
    if not f.exists():
        with urllib.request.urlopen(row['url'],timeout=120) as conn:b=conn.read(int(row['bytes'])+1)
        assert hashlib.sha256(b).hexdigest()==row['sha256']
        f.write_bytes(b)
    assert f.stat().st_size==int(row['bytes']) and hashlib.sha256(f.read_bytes()).hexdigest()==row['sha256']
    return f
def save(d,out,name):
    pd.DataFrame(d).to_csv(out/(name+'.csv'),index=False,float_format='%.11g',lineterminator='\n')

def visual(folder,raw):
    """Figure colors as a transcription check only. Fields report drawn colors, never P values."""
    with fitz.open(source(folder,'PMC13637129.1.pdf')) as pdf:
        fig,=[i for i in pdf[7].get_images() if i[2:4]==(1985,1687)]
        a=np.asarray(Image.open(io.BytesIO(pdf.extract_image(fig[0])['image'])).convert("RGB"),float)
    # Independent printed Table 2 and Fig 3B labels.
    primary=set("AFM APOC4 C3 CPN2 FCN3 FETUB APOD C9 CA1 CD44 CD5L CFHR5 F10 FBLN1 FCGBP HPR IGFBP2 NRP1".split())
    assert set(raw.query('call=="predominant"').gene)==primary
    assert set(raw.query('call=="shared"').gene)==set(EIGHT[-3:])
    out=[]
    for i,r in raw.iterrows():
        y=round(346+i*35.83)
        def sample(x,dy=0):
            return np.median(a[y+dy-5:y+dy+6,x-7:x+8],axis=(0,1))
        R,G,B=np.median(a[y-10:y+11,1070:1092],axis=1)[np.argmin(np.median(a[y-10:y+11,1070:1092,1],axis=1))]
        flag='other' if R>210 else 'shared' if R>50 else 'predominant'
        assert r.call==flag,(i,r.gene,flag,R,G,B)
        z=dict(gene=r.gene,pixel_y=y,label_color=flag)
        for k,x in zip(['HC','AD','PD','ALS'],[1299,1346,1487,1534]):
            colors=[]
            for dy in [-4,0,4]:
                R,G,B=sample(x,dy)
                colors.append('up' if R-B>9 else 'down' if B-R>9 else 'white')
            assert len(set(colors))==1,(i,k,colors)
            z[k]=colors[0]
            z[k+'_R_minus_B']=int(round(sample(x)[0]-sample(x)[2]))
        assert z['HC']==r.field
        z['colored_disease_cells']=sum(z[k]!='white' for k in ['AD','PD','ALS'])
        out.append(z)
    return pd.DataFrame(out)
def run(folder,out):
    raw=pd.read_csv(HERE/'choi.csv')
    assert raw.gene.is_unique and len(raw)==38 and (raw.field=='up').sum()==11
    raw['named']=raw.gene.isin(EIGHT)
    raw['order']=np.arange(1,len(raw)+1)
    check=visual(folder,raw)
    save(check,out,'color_check')
    x=pd.read_excel(source(folder,'jci.insight.176383.sdval.xlsx'),sheet_name="Fig2 B.D+Fig3",header=1)
    x['row']=np.arange(3,len(x)+3)
    lab=x.Protein.isin(LABS)
    assert lab.sum()==14 and x.loc[lab,'Study'].eq('NIH').all()
    x=x.loc[~lab].copy()
    assert not x.duplicated(['Protein','Study']).any()
    assert x.groupby('Study').size().to_dict()=={'NIH':2925,'UCL':2923}
    assert np.max(abs(x.Log2FoldChange/x.se-x.t))<1e-9
    assert np.isfinite(x[['se','t','P','padj','AboveLOD']].to_numpy()).all()
    x['ref_df']=stdtridf(x.P/2,-abs(x.t))
    assert np.max(abs(x.loc[x.Study.eq('NIH'),'ref_df']-28))<1e-5
    assert np.max(abs(x.P-2*t.sf(abs(x.t),x.ref_df)))<1e-7
    x['lo']=x.Log2FoldChange-t.ppf(.975,x.ref_df)*x.se
    x['hi']=x.Log2FoldChange+t.ppf(.975,x.ref_df)*x.se
    x['site']=x.Study
    both=x.loc[x.Study=='NIH'].merge(x.loc[x.Study=='UCL'],on='Protein',suffixes=('_NIH','_UCL'))
    assert len(both)==2923
    b=both.set_index("Protein")
    # Difference of independent estimates. The endpoints and assays must be comparable for
    # substantive interpretation. The t approximation is illustrative for UCL mixed models.
    v,w=b.se_NIH**2,b.se_UCL**2
    re=pd.DataFrame(index=b.index)
    re["delta"]=b.Log2FoldChange_NIH-b.Log2FoldChange_UCL
    re["se"]=(v+w)**.5
    re["z"]=re.delta/re.se
    re["df"]=(v+w)**2/(v**2/b.ref_df_NIH+w**2/b.ref_df_UCL)
    re['P_normal']=2*norm.sf(abs(re.z))
    re['P_t']=2*t.sf(abs(re.z),re.df)
    re['low']=re.delta-t.ppf(.975,re.df)*re.se
    re['high']=re.delta+t.ppf(.975,re.df)*re.se
    re['rank_abs_z']=abs(re.z).rank(ascending=False,method='min')
    re['rank_abs_delta']=abs(re.delta).rank(ascending=False,method='min')
    re['same_direction']=np.sign(b.Log2FoldChange_NIH)==np.sign(b.Log2FoldChange_UCL)
    re['both_LoD80']=b.AboveLOD_NIH.ge(80)&b.AboveLOD_UCL.ge(80)
    re['named']=re.index.isin(EIGHT)
    re['BH_t_full']=re.P_t.rank(method='max')
    s=re.P_t.sort_values()
    re['BH_t_full']=(s*len(s)/np.arange(1,len(s)+1))[::-1].cummin()[::-1].clip(upper=1)
    save(re.loc[re.index.isin(raw.gene)].reset_index(),out,'differences')
    d=raw.merge(pd.DataFrame({'Study':['NIH','UCL']}),how='cross').merge(x.drop(columns=['site']),left_on=['gene','Study'],right_on=['Protein','Study'],how='left')
    d['assay']=d.Protein.notna()
    d['agrees']=((np.where(d.field=='up',1,-1)*d.Log2FoldChange)>0).where(d.assay)
    d['match_05']=((d.agrees==True)&d.P.lt(.05)).where(d.assay)
    d['match_8']=((d.agrees==True)&d.P.lt(.05/8)).where(d.assay&d.named)
    d['match_39']=((d.agrees==True)&d.P.lt(.05/39)).where(d.assay)
    d['status']=np.where(d.assay,"reported",np.where((d.gene=='IGF1')&(d.Study=='NIH'),"lab only","no exact protein row"))
    save(d.drop(columns='Protein'),out,'site_checks')
    rows=[]
    for key,sub in [('named',raw.named),('all visible',pd.Series(True,index=raw.index)),('predominant',raw.call.eq('predominant')),('shared',raw.call.eq('shared')),('other visible',~raw.named)]:
        for cutoff in [0,50,80,90]:
            for site in ['NIH','UCL','both']:
                m=d[d.gene.isin(raw.loc[sub,'gene'])&d.assay&d.AboveLOD.ge(cutoff)]
                m=m[m.Study.eq(site)] if site!='both' else m[m.gene.isin(m.gene[m.gene.duplicated()])]
                if m.empty:continue
                o=dict(panel=key,above_LOD_at_least=cutoff,site=site,listed=int(sub.sum()),measured=m.gene.nunique())
                for col in ['agrees','match_05','match_8','match_39']:
                    if col=='match_8' and key!='named':continue
                    f=m[m[col]==True]
                    o[col]=int((f.groupby('gene').size()==(1 if site!='both' else 2)).sum())
                rows.append(o)
    save(rows,out,'transfer')
    panel=[]
    for sub in [re,re[re.both_LoD80],re.loc[re.index.isin(raw.gene)],re[re.named]]:
        panel.append(dict(n=len(sub),same_direction=sub.same_direction.sum(),abs_z_ge_afm=(abs(sub.z)>=abs(re.at['AFM','z'])).sum(),
                     delta_ge_afm=(abs(sub.delta)>=abs(re.at['AFM','delta'])).sum(),nominal_disagreements=(sub.P_t<.05).sum(),
                     abs_z_median=np.median(abs(sub.z)),abs_z_95=np.quantile(abs(sub.z),.95)))
    save(panel,out,'panel_context')
    print('Cross-platform check',len(raw),'labels,',len(both),'common assays')
if __name__=='__main__':
    out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    out.mkdir(exist_ok=True,parents=True)
    run(sys.argv[1],out)
