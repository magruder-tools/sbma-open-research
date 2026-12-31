"""GSE247374. Compare the cell-line and nucleus datasets using multiple explicit rules.
Reuses the published bulk estimates, with no new cell-line hypothesis test.
"""
from pathlib import Path
import itertools,sys
import numpy as np
import pandas as pd
import openpyxl
from effects import published,annotation,effects,rho
from nuclei import WEEKS,CAND,save,source_sheets,checked,BULK
from line_qc import READS,TPM,TITLES
# Symbol, Gene ID and Ensembl key checked against the NCBI mouse gene_info snapshot.
IDS={'Asic2':(11418,'ENSMUSG00000020704'),'Fam155a':(270028,'ENSMUSG00000079157'),
     'Cntnap2':(66797,'ENSMUSG00000039419'),'Grip1':(74053,'ENSMUSG00000034813'),
     'Nrxn3':(18191,'ENSMUSG00000066392')}

def bulk(cache):
    r=pd.read_csv(Path(cache)/'cell_table.tsv.gz',sep='\t')
    assert not r.Gene_Symbol.duplicated().any() and r.Gene_Symbol.notna().all()
    f=r['Test/Control.fc']
    assert abs(f).min()>=1
    lfc=np.sign(f)*np.log2(abs(f))
    assert np.max(abs(lfc-r['Test/Control.stat']*r['Test/Control.lfcSE']))<1e-10
    y=r[READS].to_numpy(float)
    assert (y>0).all()
    g=np.log(y)
    size=np.exp(np.median(g-g.mean(axis=1,keepdims=True),axis=0))
    norm=y/size
    tpm=r[TPM].to_numpy(float)
    ratio=lambda a:np.log2(a[:,4:].mean(axis=1)/a[:,:4].mean(axis=1))
    qr=r['Test/Control.bh.pval']
    out=pd.DataFrame(dict(key=r.Gene_Symbol,entrez=r.Gene_ID,lfc=lfc,se=r['Test/Control.lfcSE'],
       rawP=r['Test/Control.raw.pval'],BH=qr,base_mean=r['Test/Control.baseMean'],tpm_lfc=ratio(tpm),
       scaled_lfc=ratio(norm),min_count=y.min(axis=1),max_count=y.max(axis=1)))
    keep=[]
    for i,j in itertools.product(range(4),range(4,8)):
        x=norm[:,[k for k in range(8) if k not in [i,j]]]
        keep.append(np.log2(x[:,3:].mean(axis=1)/x[:,:3].mean(axis=1)))
    out['omit_low']=np.min(keep,axis=0)
    out['omit_high']=np.max(keep,axis=0)
    out['lower95']=out.lfc-1.96*out.se
    out['upper95']=out.lfc+1.96*out.se
    return out

def summary28(folder):
    w=source_sheets(folder)
    z=list(w['S.Fig.28A'].values)
    w.close()
    result={}
    for k,week in enumerate(WEEKS):
        j=4+5*k
        assert z[j][0]==str(week)+'w' and z[j][4]==str(week)+'w'
        up,down,total=[z[j+h][5] for h in (1,2,3)]
        assert np.isclose((up+down)/total,z[j+3][6])
        result[week]=dict(source_total=z[j+3][1],source_common=total,source_up=up,source_down=down,
                          source_ratio=(up+down)/total)
    return result

def agreement(g,col='lfc',animal='published'):
    up=g[animal]>0;v=g[col]>0
    live=(g[animal]!=0)&(g[col]!=0)
    assert live.all()
    same=np.mean(up==v)
    expected=up.mean()*v.mean()+(1-up.mean())*(1-v.mean())
    return dict(n=len(g),nuclear_up=up.sum(),cell_up=v.sum(),both_up=(up&v).sum(),both_down=(~up&~v).sum(),
                fraction=same,chance_margins=expected,kappa=(same-expected)/(1-expected),
                rank_association=rho(g[animal],g[col]))

def compare(folder,cache,out):
    w=published(folder)
    a=bulk(cache)
    s28=summary28(folder)
    # Both tabs are checked for coverage of missing IDs.
    bd=openpyxl.load_workbook(checked(folder,BULK),read_only=True,data_only=True)
    other=bd.worksheets[1]
    ids=set(int(z[0]) for z in list(other.values)[1:] if z[0] is not None)
    bd.close()
    assert ids==set(a.entrez)
    feat=annotation(folder)
    for k,(gid,eid) in IDS.items():
        assert feat.loc[feat.key==k,'id'].item()==eid
        assert (gid in ids)==(k in set(a.key))
    masks=[('nominal',a.rawP.lt(.05)),('BH',a.BH.lt(.05))]
    qc=[]
    for f,sel in masks:
        for cut in [0,.1,1]:
            qc.append(dict(threshold=f,abs_lfc=cut,n=len(a),missing_adj=a.BH.isna().sum(),
                      up=((a.lfc>cut)&sel).sum(),down=((a.lfc< -cut)&sel).sum()))
    assert qc[2]['up']==11 and qc[2]['down']==86
    save(out,'line_thresholds',qc)
    groups={}
    for week,p in w.items():
        clean=p[p.key.map(lambda g:isinstance(g,str))].copy()
        groups[week]=clean.merge(a,on='key',validate='1:1')
    common=set.intersection(*(set(s.key) for s in groups.values()))
    current=set(a.key)
    joint=[]
    signs=[]
    raw={}
    chosen=set(w[6].key[:20])|set(CAND)|{'B2m','Gapdh','Mbp','Mog','Sox10','Olig2'}
    for week,t in groups.items():
        row=dict(week=week,workbook_n=len(w[week]),**s28[week],**agreement(t))
        for k,flag in [('effect',t.lfc.abs()>.1),('nominal',(t.lfc.abs()>.1)&(t.rawP<.05)),('adjusted',(t.lfc.abs()>.1)&(t.BH<.05))]:
            row[k+'_either_direction']=flag.sum()
            row[k+'_both_up']=((t.published>0)&(t.lfc>0)&flag).sum()
            row[k+'_both_down']=((t.published<0)&(t.lfc<0)&flag).sum()
        joint.append(row)
        for name,subset in [('all_selected',t),('fixed_intersection',t[t.key.isin(common)]),('both_thresholds',t[(abs(t.lfc)>.1)&(t.BH<.05)])]:
            for col in ['lfc','scaled_lfc','tpm_lfc']:
                if len(subset)>1:signs.append(dict(week=week,subset=name,cell_metric=col,**agreement(subset,col)))
        # Use the same independently classified nuclear genes at every age.
        y=effects(cache,week,'ol',feat)
        raw[week]=y[y['unique']&(y.raw_A+y.raw_W>=50)].merge(a,on='key',validate='1:1')
    common_all=set.intersection(*(set(s.key) for s in raw.values()))
    for week,t in raw.items():
        for name,sel in [('fixed_detected',t.key.isin(common_all)),
                         ('fixed_detected_bulk_q',t.key.isin(common_all)&(t.BH<.05)&(t.lfc.abs()>.1))]:
            part=t[sel&(t.cell!=0)&(t.lfc!=0)]
            signs.append(dict(week=week,subset=name,cell_metric='lfc',**agreement(part,'lfc','cell')))
    save(out,'model_overlap',joint)
    save(out,'agreement',signs)
    score=pd.DataFrame({'key':sorted(chosen)}).merge(a,how='left',on='key',validate='1:1')
    score['nuclear_top20']=score.key.isin(w[6].key[:20])
    score['supplied']=score.key.isin(current)
    score['target_ID']=score.key.map({k:v[0] for k,v in IDS.items()})
    score['ref_B2m']=score.lfc-a.loc[a.key=='B2m','lfc'].item()
    save(out,'cell_selected',score)

if __name__=='__main__':
    assert __debug__
    compare(*sys.argv[1:])
