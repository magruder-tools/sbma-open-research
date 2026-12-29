"""Keep 24Q means, WT pools and the reported reference distinct."""
from common import *
from itertools import combinations

def contrast(x,y):
    d=x.mean()-y.mean();a=np.r_[x,y]
    d0=[a[list(h)].mean()-np.delete(a,h).mean() for h in combinations(range(6),3)]
    b=(x.sum()-x[:,None])/2-(y.sum()-y[None,:])/2
    return dict(mean_case=x.mean(),mean_ctrl=y.mean(),log2=d,fold=2**d,
              arithmetic=np.exp2(x).mean()/np.exp2(y).mean(),higher=(x[:,None]>y).sum(),
              omit_min=2**b.min(),omit_max=2**b.max(),alloc_ge=int((np.asarray(d0)>=d-1.e-9).sum()))
def run(out):
    calls=pd.read_csv(out/'mouse_calls.csv')
    v=calls[['probe','gene','tag']].copy()
    v['measure']='submitted';v['subset']='all';v['log2']=np.log2(calls.value)
    cel=pd.read_csv(out/'cel_summary.csv')
    book=pd.read_csv(out/'workbook_array.csv').set_index('gene')
    rows=[];diff=[];other=[];probes=[]
    for (p,g,m,s),t in pd.concat([v,cel]).groupby(['probe','gene','measure','subset']):
        x=t.set_index('tag').log2
        c=calls[calls.probe==p].set_index('tag').det
        h=dict(probe=p,gene=g,measure=m,subset=s)
        wt=x.loc[['WP','WE','WA']].mean()
        base=x[x.index.str.startswith('24')].mean()
        if g in book.index:other.append(h|dict(key='24Q_all',source=book.loc[g,'Q24'],observed=base-wt))
        yr={};ct={}
        for tag in 'PEA':
            a=x[x.index.str.startswith('97'+tag)];b=x[x.index.str.startswith('24'+tag)]
            assert len(a)==len(b)==3
            v0=contrast(a.to_numpy(),b.to_numpy())
            rows.append(h|dict(stage=tag,**v0,nP_case=(c[a.index]=='P').sum(),nP_ctrl=(c[b.index]=='P').sum(),
                         vs_24all=2.**(a.mean()-base),vs_Wpool=2.**(a.mean()-x['W'+tag]),vs_Wall=2.**(a.mean()-wt)))
            if g in book.index:other.append(h|dict(key='97Q_'+tag,source=book.loc[g,'Q97'+tag],observed=a.mean()-wt))
            yr[tag]=a.to_numpy();ct[tag]=b.to_numpy()
        for i,j in [('E','P'),('A','P'),('A','E')]:
            b0=contrast(yr[i],yr[j]);b1=contrast(ct[i],ct[j])
            diff.append(h|dict(later=i,earlier=j,case_change=b0['fold'],control_change=b1['fold'],
                    ratio=b0['fold']/b1['fold'],ratio_min=b0['omit_min']/b1['omit_max'],
                    ratio_max=b0['omit_max']/b1['omit_min']))
    for scale in ['approx_RMA','PM']:
        df=pd.read_csv(out/('cel_probes_'+scale+'.csv'))
        w=df[df.gene=='Uts2'].pivot(index=['number','exact'],columns='tag',values='value')
        for tag in 'PEA':
            d=w.filter(regex='^97'+tag).mean(1)-w.filter(regex='^24'+tag).mean(1)
            for (i,valid),s in d.items():
                probes.append(dict(measure=scale,stage=tag,number=i,exact=valid,log2=s,fold=2.**s))
    write(out,'age_matched',rows);write(out,'age_shift',diff)
    write(out,'heatmap_check',other);write(out,'individual_probe',probes)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'results')
