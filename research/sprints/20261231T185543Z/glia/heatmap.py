"""Read relative heatmap scales and compare deposited array probe sets.
Values extracted from the published figure are approximate.
"""
from pathlib import Path
import io,sys,tarfile
import numpy as np
import pandas as pd
from PIL import Image
import fitz
from nuclei import checked,save
from cord_array import status,groups
from platform_check import SIX,DATA
from chip_reader import coords,cel,polish,correction,quantiles
from array_signals import matrix,TAGS

def colors(folder):
    with fitz.open(checked(folder,'jciinsight-10-182123-s030.pdf')) as book:
        page=book[11]
        ref,=page.get_images()
        im=Image.open(io.BytesIO(book.extract_image(ref[0])['image'])).convert('RGB')
        assert im.size==(1298,1463)
        data=np.asarray(im,dtype=float)[600:,814:,:]
    result=[]
    for j,(genes,span,cx,grid) in enumerate([
        (SIX[:3],(47,295),393,(247,65,39,42.4)),
        (SIX[3:],(496,747),399,(249,516,40,42.2))]):
        a,b=span
        t=np.arange(a,b)
        scale=1+(260-t)/1396 if j==0 else 1+(707-t)/376
        palette=np.median(data[a:b,cx-5:cx+6],axis=1)
        x,y,dx,dy=grid
        for i,g in enumerate(genes):
            for k,tag in enumerate(TAGS[:3]+TAGS[9:12]):
                u=x+i*dx;v=round(y+k*dy)
                estimates=[]
                for h in [4,9,13]:
                    col=np.median(data[v-h:v+h+1,u-h:u+h+1],axis=(0,1))
                    d=np.sqrt(((palette-col)**2).sum(axis=1))
                    inds=d<=d.min()+.5
                    estimates.append(scale[inds].mean())
                result.append(dict(gene=g,tag=tag,value=np.median(estimates),
                    patch_min=min(estimates),patch_max=max(estimates),color_error=d.min(),
                    at_scale_edge=min(abs(d.argmin()-s) for s in [0,len(d)-1])<=3))
    return pd.DataFrame(result)

def measures(folder,cache,t,y):
    a,b,w=groups('P');idx=np.r_[b,a]
    yield 'deposited','all',y[:,idx]
    z=np.concatenate([np.arange(s,s+n) for s,n in zip(t.start,t.oligos)])
    flags=np.load(Path(cache)/'chip_best.npy',allow_pickle=False)[z]
    xy,names=coords(checked(folder,DATA))
    names=names[z]
    assert list(dict.fromkeys(names))==list(t.probe)
    pm=[]
    with tarfile.open(checked(folder,'GSE39865_RAW.tar')) as ar:
        m,files=matrix(folder)
        for i in idx:pm.append(cel(ar,files[0][i],xy))
    for scale in ['uncorrected','adjusted']:
        orig=np.load(Path(cache)/('chip_'+scale+'.npy'),allow_pickle=False,mmap_mode='r')
        all21=orig[z].astype(float)
        raw=pm if scale=='uncorrected' else [correction(v)[0] for v in pm]
        six=np.log2(quantiles(np.stack(raw,axis=1),z))
        for group,x in [('21arrays',all21),('21norm6fit',all21[:,idx]),('6arrays',six)]:
            for rule,valid in [('all',np.ones(len(z),bool)),('unique',flags)]:
                payload=[]
                for name in t.probe:
                    r=x[(names==name)&valid]
                    assert len(r)>=3
                    values=polish(r)
                    payload.append(values[idx] if len(values)==21 else values)
                yield scale+'_'+group,rule,np.stack(payload)

def match(folder,cache,out):
    tab=colors(folder)
    save(out,'heatmap_values',tab)
    t,y,_=status(cache)
    use=t.gene.isin(SIX)|t.platform.isin(SIX)
    z=t[use].reset_index(drop=True)
    ref=tab.pivot(index='gene',columns='tag',values='value')
    order=TAGS[:3]+TAGS[9:12]
    allrows=[]
    for measure,rule,x in measures(folder,cache,z,y[use]):
        for norm in ['arithmetic','geometric']:
            m=np.exp2(x-x[:,:3].mean(1,keepdims=True))
            if norm=='arithmetic':m=m/m[:,:3].mean(1,keepdims=True)
            for i,r in z.iterrows():
                vector=ref.loc[r.gene,order].to_numpy(float)
                error=np.abs(m[i]-vector)
                allrows.append(dict(gene=r.gene,probe=r.probe,measure=measure,rule=rule,
                    denominator=norm,mean_abs=error.mean(),worst=error.max(),
                    figure_ratio=vector[3:].mean()/vector[:3].mean(),
                    ratio=m[i,3:].mean()/m[i,:3].mean(),control_error=error[:3].mean(),
                    expanded_error=error[3:].mean()))
    answers=pd.DataFrame(allrows)
    save(out,'heatmap_checks',answers)
    best=answers.sort_values('mean_abs').drop_duplicates(['gene','measure','rule','denominator'])
    controls=best[best.gene.isin(['Asic2','Fam155a'])]
    by=['measure','rule','denominator']
    summary=controls.groupby(by).mean_abs.mean().to_frame('single_set_error')
    summary['best_each_error']=best.groupby(by).mean_abs.mean()
    summary=summary.sort_values('single_set_error')
    save(out,'heatmap_methods',summary.reset_index())
    print(summary.head(6))
    print(answers.sort_values('mean_abs').drop_duplicates('gene').round(3).to_string(index=False))

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    match(*sys.argv[1:])
