"""Audit the 12 published MID1 bars and alternative read classes on GSE138053."""
from pathlib import Path
import itertools,io,sys,zipfile
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import spearmanr
from ipsc_load import load,MID,AR,DOC
from nuclei import checked,save

def split(v,mode):
    # Six rows in the GEO order, each alternating DHT and vehicle.
    m=np.asarray(v).reshape(6,2)
    a=m[:3];b=m[3:]
    if mode=='equal_labels':b=np.stack([b[0],(b[1]+b[2])/2])
    if mode=='labels_1_2':b=b[[0,1]]
    if mode=='labels_1_3':b=b[[0,2]]
    assert mode in ('replicates','equal_labels','labels_1_2','labels_1_3')
    return a,b

def result(v,mode,cond):
    def ratio(x,y):return x.mean()/y.mean() if y.mean()>0 else np.nan
    a,b=split(v,mode)
    if cond=='mean':a=a.mean(1);b=b.mean(1)
    else:k={'DHT':0,'vehicle':1}[cond];a=a[:,k];b=b[:,k]
    r=ratio(a,b)
    omit_a=[ratio(np.delete(a,i),b) for i in range(len(a))]
    omit_b=[ratio(a,np.delete(b,j)) for j in range(len(b))]
    both=[ratio(np.delete(a,i),np.delete(b,j)) for i in range(len(a)) for j in range(len(b))]
    pos=bool(min(*a,*b)>0)
    g=2**(np.log2(a).mean()-np.log2(b).mean()) if pos else np.nan
    perm=np.r_[a,b]
    rank=[]
    for ii in itertools.combinations(range(len(perm)),len(a)):
        keep=np.isin(np.arange(len(perm)),ii)
        rank.append(perm[keep].mean()-perm[~keep].mean())
    return dict(case_mean=a.mean(),comparison_mean=b.mean(),ratio=r,geo_ratio=g,higher=(a[:,None]>b).sum(),
        total=len(a)*len(b),omit_case_min=min(omit_a),omit_case_max=max(omit_a),
        omit_control_min=min(omit_b),omit_control_max=max(omit_b),omit_both_min=min(both),omit_both_max=max(both),
        realloc_at_least=(np.array(rank)>=a.mean()-b.mean()-1e-12).sum(),realloc_total=len(rank))
    
def condition(v,mode):
    a,b=split(v,mode)
    x=a[:,0]-a[:,1];y=b[:,0]-b[:,1]
    def step(z):
        if z.min()<=0:return np.nan
        return 2**np.log2(z[:,0]/z[:,1]).mean()
    s,t=step(a),step(b)
    return dict(case_increase=(x>0).sum(),case_n=len(a),control_increase=(y>0).sum(),control_n=len(b),
          case_ratio=s,control_ratio=t,ratio_of_ratios=s/t if t>0 else np.nan,
          case_change=x.mean(),comparison_change=y.mean(),change_diff=x.mean()-y.mean())

def med(a,mask=None):
    v=a if mask is None else a[mask]
    ok=(v>0).all(1)
    assert ok.sum()>1000
    g=np.log(v[ok])
    m=np.median(g-g.mean(1,keepdims=True),axis=0)
    return np.exp(m-m.mean())

def normalize(a,denom=None):
    d=a.sum(0) if denom is None else denom
    return a/d*1e6

def inputs(labels,x,s,out):
    n=labels.Exons.to_numpy()
    mult=n>0
    extended=mult&(labels['Gene length']>labels['Exon length']).to_numpy()
    # Derived rule after testing individual length and count combinations.
    amt=np.where(mult[:,None],x['te'],x['tg'])
    mass=amt/labels['Exon length'].to_numpy()[:,None]
    recon=normalize(mass)
    md=np.abs(x['tpm']-recon)
    i=labels.index.get_loc(MID)
    assert md.max()<1e-5 and md[i].max()<1e-8
    assert (x['te'][~mult]==0).all()
    assert np.all(x['te']+x['ti']==x['tg']) and np.all(x['ue']+x['ui']==x['ug'])
    top=np.argsort(-mass.mean(1))[:3]
    top_tpm=np.argsort(-x['tpm'].mean(1))[:3]
    assert set(top_tpm)==set(top)
    assert set(labels.iloc[top].Name)=={'RN7SL1','RN7SK','Metazoa_SRP_138'}
    assert not mult[top].any() and i not in top
    dominant=mass[top].sum(0)/mass.sum(0)
    rows=[dict(n_genes=len(n),n_libraries=len(dominant),measurements=md.size,
          n_zero_exons=(~mult).sum(),n_positive_exons=mult.sum(),n_span=extended.sum(),
          abs_max=md.max(),mid_abs_max=md[i].max(),three_min=dominant.min(),three_max=dominant.max(),
          zero_min=(mass[~mult].sum(0)/mass.sum(0)).min(),zero_max=(mass[~mult].sum(0)/mass.sum(0)).max())]
    save(out,'ipsc_reconstruction',rows)
    details={'fraction_zero_exon_rows':mass[~mult].sum(0)/mass.sum(0),
     'fraction_top_three':dominant,'gene_sum':x['tg'].sum(0),'exon_sum':x['te'].sum(0),
     'junction_sum':x['tj'].sum(0),'intron_multiexon_sum':x['ti'][extended].sum(0),
     'intron_to_exon_background':x['ti'][extended].sum(0)/x['te'][extended].sum(0),
     'read_support_mid_intronic_fraction':x['ti'][i]/x['tg'][i],
     'junction_exon_fraction_mid':x['tj'][i]/x['te'][i],
     'tpm_median_factor':med(x['tpm']),'exon_median_factor':med(x['te'])}
    qc=[]
    for k,v in details.items():
        for cond in ['DHT','vehicle','both']:
            ids=np.arange(12) if cond=='both' else np.arange(int(cond=='vehicle'),12,2)
            u=v[ids]
            qc.append(dict(metric=k,condition=cond,minimum=u.min(),maximum=u.max(),median=np.median(u)))
    save(out,'ipsc_library_ranges',qc)
    # These expression measures have different units. Only compare ratios between groups.
    compare={}
    for ident in (MID,AR):
        idx=labels.index.get_loc(ident)
        d={'gene_TPM':x['tpm'][idx], 'transcript_TPM_sum':s.loc[ident].to_numpy(),
           'gene_TPM_no_top3':x['tpm'][idx]/(1-dominant),
           'TPM_positive_exons':mass[idx]/mass[mult].sum(0)*1e6,
           'TPM_median':x['tpm'][idx]/med(x['tpm']),
           'intron_to_exon':x['ti'][idx]/x['te'][idx],
           'intron_to_exon_relative':x['ti'][idx]/x['te'][idx]/details['intron_to_exon_background'],
           'junction_to_exon':x['tj'][idx]/x['te'][idx]}
        for k in ('ug','tg','ue','te','uj','tj','ui','ti'):
            a=x[k]
            use=extended if k[-1]=='i' else np.ones(len(a),bool)
            d[k+'_class_cpm']=a[idx]*1e6/a[use].sum(0)
            d[k+'_gene_cpm']=a[idx]*1e6/x['tg'].sum(0)
            d[k+'_median']=a[idx]/med(a,use)
        compare[labels.index.get_loc(ident)]=d
    contrasts=[];conditions=[]
    for idx,pool in compare.items():
        name=labels.Name.iloc[idx]
        for method,v in pool.items():
            for unit in ('replicates','equal_labels','labels_1_2','labels_1_3'):
                header=dict(gene=name,measure=method,unit=unit)
                for cond in ('vehicle','DHT','mean'):
                    contrasts.append(dict(**header,condition=cond,**result(v,unit,cond)))
                conditions.append(dict(**header,**condition(v,unit)))
    save(out,'ipsc_effects',contrasts)
    save(out,'ipsc_conditional',conditions)
    return compare

def graphic(folder,labels,x,out):
    with zipfile.ZipFile(checked(folder,DOC)) as z:
        raw=z.read('word/media/image1.png')
    im=np.array(Image.open(io.BytesIO(raw)).convert('L'))
    assert im.shape==(765,1299)
    def rows(k,y0,y1,cut):
        active=np.flatnonzero(im[y0:y1,k]<cut)+y0
        return np.array([t.mean() for t in np.split(active,np.flatnonzero(np.diff(active)>1)+1) if t.size])
    vals=x['tpm'][labels.index.get_loc(MID)].reshape(6,2)
    obs=[]
    for cond,cc,axis,centers in [('vehicle',1,185,[210,251,291,330,370,409]),('DHT',0,551,[575,612,650,686,724,760])]:
        v=vals[[3,4,5,0,1,2],cc]
        for threshold in (100,125,170):
            y=rows(axis,380,660,threshold)
            assert len(y)==7
            a,b=np.polyfit(y,np.arange(30,-1,-5),1)
            r=np.array([rows(k,400,647,threshold)[-1] for k in centers])
            estimated=r*a+b
            # Give each bar its nearest GEO value in the same condition and arm.
            matches=[np.argmin(abs(estimated[j]-v[i:i+3]))==j-i for i in (0,3) for j in range(i,i+3)]
            obs.append(dict(condition=cond,n=len(v),threshold=threshold,axis_tpm_per_pixel=abs(a),
                 tick_abs_max=abs(a*y+b-np.arange(30,-1,-5)).max(),max_abs=abs(estimated-v).max(),
                 mae=abs(estimated-v).mean(),same_in_class=sum(matches),
                 ratio_image=estimated[3:].mean()/estimated[:3].mean(),ratio_TPM=v[3:].mean()/v[:3].mean()))
    save(out,'ipsc_figure',obs)

def main(folder,cache,out):
    labels,x,s,tx=load(cache)
    inputs(labels,x,s,out)
    graphic(folder,labels,x,out)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    main(*sys.argv[1:])
