"""P65j. Local coverage checks around the alternative Clcn1 exon. No read output."""
from tracks import *
import csv
HERE=Path(__file__).resolve().parent


def sample(vals):
    def avg(a,b):
        assert LO<a<=b<=HI
        return vals[a-1-LO:b-LO].mean()
    def exon(a,b,k):
        v=avg(a,b)
        l=avg(a-k,a-1)
        r=avg(b+1,b+k)
        return v,l,r
    a,b=COLS['e7a']
    target=avg(a,b)
    adj=(78*avg(*COLS['e6'])+79*avg(*COLS['e7']))/157
    out={'target':target,'adjacent':adj,'raw':100*target/adj}
    for k in [20,79,158]:
        e,l,r=exon(a,b,k)
        y,x,z=exon(*COLS['e6'],k)
        w,j,m=exon(*COLS['e7plus'],k)
        alt=e-(l+r)/2
        fl=((y-(x+z)/2)*78+(w-(j+m)/2)*82)/160
        out.update({f'left{k}':l,f'right{k}':r,f'excess{k}':alt,
                    f'relative{k}':100*alt/adj,
                    f'leftOnly{k}':100*(target-l)/adj,f'rightOnly{k}':100*(target-r)/adj,
                    f'corrected{k}':100*alt/fl if fl>0 else np.nan})
    out['background79']=out['raw']-out['relative79']
    for j in [-4,-3,-2,-1,0,1,2,3,4]:
        out[f'tile{j}']=100*avg(a+79*j,b+79*j)/adj
    return out


def process(d,c,p,out):
    manifest={}
    for r in csv.DictReader((HERE/'tracks.csv').open()):
        manifest[r['run']]=[r['study'],r['run'],int(r['size']),r['etag'],r['sha256']]
    assert len(manifest)==90
    assert len(fetch(d,c,p,False,manifest))==90
    from itertools import permutations
    rows=[];tests=[];curves=[];pairsensitivity=[]
    prior_e=pd.read_csv(out/'body.csv')
    for s in SEP:
        md,gs=prior(c,s)
        data={}
        detail={}
        for k in md.index:
            with np.load(p/(k+'.npz')) as f:
                arr=f['coverage'].astype(float)
            rel=arr*1e9/gs.loc[k]
            data[k]=sample(rel)
            start=42293444-1-LO
            detail[k]=100*rel[start-316:start+395]/data[k]['adjacent']
        z=pd.DataFrame(data).T
        t=pd.DataFrame(detail).T
        for key,ix in groups(md):
            if key=='all':continue
            for g in z:
                u=z.loc[ix,g]
                rows.append([s,key,g,len(u),u.count(),u.mean(),u.median(),u.min(),u.max(),sum(u>0)])
                if g=='raw':
                    x=prior_e.query('study==@s and group==@key and measure=="ratio_adj"')
                    assert len(x)==1 and np.isclose(u.mean(),x['mean'].iloc[0],rtol=1e-8)
            for j in range(-316,395,9):
                v=t.loc[ix].iloc[:,j+316:j+325].mean(axis=1)
                curves.append([s,key,j,min(j+8,394),v.mean(),v.median()])
        pairs=([(f'DN_{k}',f'CTL_{k}') for k in (0,1,3,7,14,30,90)] if s==SEP[0] else
               [('WT_VEH_DEN','WT_VEH_CON'),('WT_NVS-HD1_DEN','WT_VEH_DEN'),('iRKO_VEH_DEN','WT_VEH_DEN')])
        for a,b in pairs:
            def sub(t):
                ix=md.loc[md.arm==t]
                if 'pair' in md:ix=ix.sort_values('pair')
                return z.loc[ix.index,g].to_numpy()
            for g in z:
                u,y=sub(a),sub(b)
                if not np.isfinite(np.r_[u,y]).all():continue
                l=(u.sum()-u)/(len(u)-1)
                h=(y.sum()-y)/(len(y)-1)
                if 'pair' in md:o=l-h;e=u-y
                else:o=np.r_[l-y.mean(),u.mean()-h];e=(u[:,None]-y).ravel()
                if 'pair' in md:
                    orders=np.array([u-np.array(t) for t in permutations(y)])
                    count=(orders>0).sum(axis=1)
                    omit=(orders.sum(axis=1,keepdims=True)-orders)/3
                    pairsensitivity.append([s,g,a,b,count.min(),count.max(),omit.min(),omit.max(),int(count.sum()/6)])
                tests.append([s,g,a,b,u.mean()-y.mean(),int((e>0).sum()),len(e),o.min(),o.max()])
    for fn,w,col in [
           ('pairings',pairsensitivity,'study measure arm reference minPositive maxPositive omitLow omitHigh positiveOf16'),
           ('neighbors',rows,'study group measure n defined mean median min max positive'),
           ('deltas',tests,'study measure arm reference effect positive comparisons low high'),
           ('profile',curves,'study group offsetStart offsetEnd mean median')]:
        pd.DataFrame(w,columns=col.split()).to_csv(out/(fn+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':
    d,c,p,out=map(Path,sys.argv[1:5]);sources(d,False);process(d,c,p,out)
