"""P65h. Count exon body coverage, competing splice motifs and annotation paths."""
from channel import *
from itertools import product
import re
COLS={'e5':(42291625,42291758),'e6':(42292941,42293018),'e7a':(42293444,42293522),
      'e7':(42294078,42294156),'e7plus':(42294075,42294156),'e8':(42298799,42298924)}


def body(d,c,s):
    md,gs=prior(c,s)
    want={f'chr6|{a}|{b}|+':k for k,(a,b) in COLS.items()}
    keys={}
    with gzip.open(d/f'sra.exon_sums.{s}.M023.gz','rt') as h:
        for line in h:
            if line.startswith('chromosome|'):idx=line.strip().split('\t')[1:]
            if not line.startswith('chr6|4229'):continue
            key,data=line.strip().split('\t',1)
            if key in want:
                arr=np.fromstring(data,sep='\t',dtype=np.int64)
                if want[key] in keys:assert np.array_equal(keys[want[key]],arr)
                keys[want[key]]=arr
    assert list(md.index)==idx and set(keys)==set(COLS)
    x=pd.DataFrame(keys,index=idx)
    x['b3']=x.e7plus-x.e7
    assert min(x.b3)>=0
    widths={k:b-a+1 for k,(a,b) in COLS.items()}
    widths['b3']=3
    for k,names in [('adj',['e6','e7']),('outer',['e5','e8']),('total',['e5','e6','e7','e8'])]:
        x[k]=x[names].sum(axis=1)
        widths[k]=sum(widths[t] for t in names)
    norm=x.div(pd.Series(widths),axis=1).div(gs,axis=0)*1e9
    ratios=pd.DataFrame({k:100*norm.e7a/norm[k].replace(0,np.nan) for k in ['adj','outer','total','e6','e7']})
    ratios['three']=100*norm.b3/norm.e7.replace(0,np.nan)
    allval=pd.concat([norm.add_prefix('coverage_'),ratios.add_prefix('ratio_')],axis=1)
    rows=[];tests=[]
    for k,ix in groups(md):
        if k=='all':continue
        z=allval.loc[ix]
        for g in z:
            v=z[g]
            rows.append([s,k,g,len(v),v.count(),v.mean(),v.median(),v.min(),v.max()])
    pairs=([(f'DN_{k}',f'CTL_{k}') for k in (0,1,3,7,14,30,90)] if s==SEP[0] else
           [('WT_VEH_DEN','WT_VEH_CON'),('WT_NVS-HD1_DEN','WT_VEH_DEN'),('iRKO_VEH_DEN','WT_VEH_DEN')])
    for a,b in pairs:
        def sub(t):
            ix=md.loc[md.arm==t]
            if 'pair' in md:ix=ix.sort_values('pair')
            return allval.loc[ix.index,g].to_numpy()
        for g in allval:
            u,y=sub(a),sub(b)
            if not np.isfinite(np.r_[u,y]).all():continue
            l=(u.sum()-u)/(len(u)-1)
            h=(y.sum()-y)/(len(y)-1)
            if 'pair' in md:o=l-h;e=u-y
            else:o=np.r_[l-y.mean(),u.mean()-h];e=(u[:,None]-y).ravel()
            tests.append([s,g,a,b,u.mean()-y.mean(),int((e>0).sum()),len(e),o.min(),o.max(),u.mean()/y.mean() if y.mean() else None])
    rr=pd.read_csv(d/f'sra.junctions.{s}.ALL.RR.gz',sep='\t',usecols=range(8),low_memory=False)
    v=rr[(rr.chromosome=='chr6')&((rr.start-42293523).abs()<20)&((rr.end-42294077).abs()<20)]
    assert len(v)==0
    motifs=[s,len(rr),int(((rr.iloc[:,6]=='GC')&(rr.iloc[:,7]=='AG')).sum()),len(v)]
    return rows,tests,motifs


if __name__=='__main__':
    d,c,out=map(Path,sys.argv[1:4])
    out.mkdir(parents=True,exist_ok=True)
    sources(d,False)
    rr=[body(d,c,s) for s in SEP]
    for i,(fn,col) in enumerate([
      ('body','study group measure n defined mean median min max'),
      ('body_differences','study measure arm control difference positive n low high fold'),
      ('motif','study junctions GC_AG near')]):
        rows=sum([x[i] for x in rr],[]) if i<2 else [x[i] for x in rr]
        pd.DataFrame(rows,columns=col.split()).to_csv(out/(fn+'.csv'),index=False,float_format='%.9g')
