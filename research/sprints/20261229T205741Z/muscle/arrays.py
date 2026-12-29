"""Audit the two platform matrices against their raw images' numeric summaries.
Reads the submitted tables and compressed spot files directly, without extracting archives.
"""
from shared import *
import re,tarfile,sys
from urllib.parse import unquote
from scipy.stats import spearmanr
from itertools import product

def groups(md,gse):
    if gse=='GSE61886':
        assert md.label_ch1.eq('Cy3').all() and md.label_ch2.eq('Cy5').all()
        assert md.ch2_gender.eq('Female').all()
        grp=md.title.str.extract(r'^(Tg|WT) (?:with ([37]) days T-treatment|untreated) Replicate [123]$')
        y=grp[0]+grp[1].fillna('0')
        assert y.value_counts().to_dict()=={k:3 for k in ['WT0','WT3','Tg3','WT7','Tg7']}
        assert md.source_name_ch1.str.contains('reference').all()
    else:
        assert md.label_ch1.eq('Cy3').all()
        y=md['ch1_genotype/variation'].map({'wild type':'WT','AR113Q':'KI'}) + md.ch1_diet.map({'normal':'N','high fat':'H'})
        assert y.value_counts().to_dict()=={'WTN':5,'KIN':5,'WTH':4,'KIH':5}
        assert md.title.str.contains('AR113Q').equals(y.str.startswith('KI'))
        assert md.title.str.contains('high fat').equals(y.str.endswith('H'))
    return y

def read_archive(files,md,s):
    paths=md['supplementary_file'].apply(lambda t:unquote(t.rsplit('/',1)[-1]))
    assert paths.is_unique
    with tarfile.open(files[s+'_RAW.tar']) as a:
        members=a.getmembers()
        assert len(members)==len(md) and set(paths)=={v.name for v in members}
        for sample,path in paths.items():
            assert path.startswith(sample+'_')
            with gzip.open(a.extractfile(path),'rt',errors='replace') as f:
                for i in range(150):
                    line=next(f)
                    if line.startswith('"Block"') or line.startswith('FEATURES'):break
                else:raise ValueError(path)
                yield sample,pd.read_csv(io.StringIO(line+f.read()),sep='\t',keep_default_na=False,low_memory=False)

def gpr(raw,plat):
    # Align the spot coordinates, independently check the manufacturer's probe name.
    ix=['Block','Column','Row']
    z=raw.set_index(ix)
    assert z.index.is_unique
    ir=pd.MultiIndex.from_frame(plat[[x.upper() for x in ix]].astype(int))
    assert ir.is_unique and len(ir.difference(z.index))==len(z.index.difference(ir))==0
    z=z.reindex(ir)
    z.index=plat.index
    name_ok=(z.Name==plat.PROBE_NAME)
    assert name_ok.loc[plat.GENE_SYMBOL.isin(TARGETS)].all()
    g=lambda k:z[k].astype(float)
    sig1=g('F635 Median')-g('B635 Median')
    sig0=g('F532 Median')-g('B532 Median')
    sat=(g('F635 % Sat.')>0)|(g('F532 % Sat.')>0)
    flag=g('Flags')<0
    net=(sig1>0)&(sig0>0)
    strong1=sig1>2*g('B635 SD')
    strong0=sig0>2*g('B532 SD')
    ok=net&(~flag)&name_ok
    strong=ok&strong1&strong0
    def lo(v,p):return np.log2(v.clip(lower=0)+p)
    df=pd.DataFrame(dict(name_ok=name_ok,unflagged=~flag,unsaturated=~sat,positive=net,above=strong,
           sample_above=strong1,reference_above=strong0,
           median=g('F635 Median'),net=sig1,reference=sig0,
           raw_offset=lo(sig1,50)-lo(sig0,50),
           raw_offset5=lo(sig1,5)-lo(sig0,5),
           raw_net=np.log2(sig1.where(ok))-np.log2(sig0.where(ok)),
           foreground=lo(g('F635 Median'),1)-lo(g('F532 Median'),1),
           raw_sample=lo(sig1,50),raw_reference=lo(sig0,50)))
    return df,ok

def agilent(raw,plat):
    z=raw.loc[raw.ControlType==0].copy()
    onplat=z.ProbeName.isin(plat.index)
    z=z.loc[onplat].set_index('ProbeName')
    g=lambda k:z[k].astype(float)
    unflag=(g('IsManualFlag')==0)&(g('gIsFeatNonUnifOL')==0)&(g('gIsFeatPopnOL')==0)
    name_ok=z.Sequence.str.upper()==plat.SEQUENCE.reindex(z.index).str.upper()
    pos=g('gIsPosAndSignif')==1
    net=g('gMedianSignal')-g('gBGMedianSignal')
    well=g('gIsWellAboveBG')==1
    sat=g('gIsSaturated')==1
    found=g('gIsFound')==1
    ok=unflag&found&well&(~sat)
    df=pd.DataFrame(dict(name_ok=name_ok,unflagged=unflag,unsaturated=~sat,positive=pos,above=ok,
          sample_above=well,reference_above=np.nan,found=found,median=g('gMedianSignal'),
          net=net,reference=np.nan,raw_offset=np.log2(net.clip(lower=0)+50),
          raw_offset5=np.log2(net.clip(lower=0)+5),
          raw_net=np.log2(net.where(ok&(net>0))),
          foreground=np.log2(g('gMedianSignal').clip(lower=0)+1),processed=np.log2(g('gProcessedSignal').where(g('gProcessedSignal')>0))))
    # Replicated feature positions are technical. Summarize signal by the probe median
    # and require a strict majority of positions for each binary flag.
    bools=df.select_dtypes(include=bool).columns
    count=df.groupby(level=0,sort=False).size()
    df=df.groupby(level=0,sort=False).median()
    df[bools]=df[bools]>.5
    df['positions']=count
    return df,df.above

def matrix(files,gse,plat,m,x):
    gene_index=plat.index[plat.GENE_SYMBOL.isin(TARGETS)]
    ys=groups(m,gse)
    mapqc=[];values=[];orient={}
    label=plat.GENE_SYMBOL
    for i,(sample,raw) in enumerate(read_archive(files,m,gse)):
        obs,ok=(gpr if gse=='GSE61886' else agilent)(raw,plat)
        assert x.index.isin(obs.index).all()
        eligible=ok.reindex(x.index)&x[sample].notna()&obs.raw_net.reindex(x.index).notna()
        yy=obs.raw_net.reindex(x.index)[eligible]
        xx=x[sample][eligible]
        assert len(xx)>1000
        cor=spearmanr(xx,yy).statistic
        orient[sample]=obs.raw_net.reindex(x.index).where(eligible)
        mapqc.append(dict(series=gse,sample=sample,arm=ys[sample],matrix_n=len(x),
                 available=x[sample].notna().sum(),strong=obs.above.reindex(x.index).sum(),
                 orientation_n=len(xx),rho_raw=cor,checked_names=obs.name_ok.sum(),all_names=len(obs)))
        tab=obs.reindex(gene_index).copy()
        tab.insert(0,'matrix',x[sample].reindex(gene_index))
        tab.insert(0,'gene',label.reindex(gene_index))
        tab.insert(0,'probe',gene_index)
        tab.insert(0,'arm',ys[sample])
        tab.insert(0,'sample',sample)
        tab.insert(0,'series',gse)
        values.append(tab.reset_index(drop=True))
        print(sample,round(cor,3),int(obs.name_ok.sum()),flush=True)
    extra=[];a=pd.DataFrame(orient)
    assert list(a.columns)==list(x.columns)
    # Within-gene centering is a more demanding check than cross-gene abundance.
    # Only probes with multiple raw observations contribute.
    q=a.notna().sum(axis=1)>=max(3,len(m)//2)
    xx=x[q].where(a[q].notna());yy=a[q]
    xx=xx.sub(xx.mean(axis=1),axis=0)
    yy=yy.sub(yy.mean(axis=1),axis=0)
    for col in x:
        k=yy[col].notna()
        corrs={}
        for other in x:
            both=k&xx[other].notna()
            if both.sum()>50:corrs[other]=spearmanr(yy.loc[both,col],xx.loc[both,other]).statistic
        best=max(corrs,key=corrs.get)
        bg=[v for key,v in corrs.items() if key!=col]
        extra.append(dict(series=gse,sample=col,arm=ys[col],n=int(k.sum()),rho_centered=corrs[col],
                     best_sample=best,best_match=best==col,next_other=max(bg),margin=corrs[col]-max(bg)))
    return pd.concat(values),mapqc,extra,ys

def run(folder,out):
    files=source(folder,set(PLATFORMS.keys())|set(PLATFORMS.values()))
    obs=[];qc=[];center=[]
    for s,g in PLATFORMS.items():
        m,x=table(files,s);plat=platform(files,g)
        v,b,c,y=matrix(files,s,plat,m,x)
        obs.append(v);qc.extend(b);center.extend(c)
    t=pd.concat(obs,ignore_index=True)
    write(out,'array_values',t)
    write(out,'array_map',qc)
    write(out,'array_centered',center)
    print(t.shape)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
