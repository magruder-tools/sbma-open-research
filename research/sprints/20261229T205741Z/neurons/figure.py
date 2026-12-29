"""Narrow provenance check for Fig. 8d. Manual pixel readings, no redistribution of the image."""
from common import *
from bulk import table
import openpyxl,fitz
from scipy.stats import ttest_ind
from itertools import permutations

# Original figure raster page 14. Origins at native x=0,y=1882. Ticks and dot centers read before numeric comparison.
points={
 'Uts2':(348.5,46,10,[(153,89),(163,40),(173,80)],[(258,79),(258,96),(258,164)]),
 'Calca':(348.5,63,80,[(436,89),(456,97),(446,141)],[(538,39),(538,90),(538,109)]),
 'Vip':(349.5,16,3,[(701,101),(721,105),(711,168)],[(807,30),(817,101),(797,106)])}

def run(folder,out):
    f=files(folder,{'paper','figure','published261519','published286003'})
    d=fitz.open(f['PMC13031292.1.pdf'])
    assert d[13].get_images()[0][0]==385
    p=fitz.Pixmap(d,385)
    assert (p.height,p.width,p.n)==(2368,2000,3)
    image=np.frombuffer(p.samples,np.uint8).reshape(2368,2000,3)[1882:2250,:885]
    w=openpyxl.load_workbook(f['41467_2026_70244_MOESM4_ESM.xlsx'],read_only=True,data_only=True)
    tab=list(w['Fig. 8'].values)
    data=pd.read_csv(out/'bulk_samples.csv')
    get=lambda name,key:data.loc[(data.arm==key)&(data.gene==name),['a','b','c']].values[0]
    cols=[13,16,19]
    src=[]
    for file in sorted(set(pd.read_csv(out/'bulk_map.csv').file)):
        v=table(f,file).to_numpy(float)
        src.append(v[np.isfinite(v)])
    allv=np.sort(np.concatenate(src))
    nearest=lambda a:min(abs(allv[j]-a) for j in [np.searchsorted(allv,a)-1,np.searchsorted(allv,a)])
    results=[];diag=[];stats=[]
    for i in cols:
        g=tab[4][i]
        y0,y1,t,wt,mut=points[g]
        px=(y0-y1)/t
        pair={}
        for key,marks,j in [('WT',wt,5),('Q',mut,8)]:
            book=np.array([r[i] for r in tab[j:j+3]],float)
            plots=[]
            for x,y in marks:
                # The center neighborhood must be dark. The printed point is several pixels wide.
                assert image[y-1:y+2,x-1:x+2,:].mean()<90
                plots.append((y0-y)/px)
            b=get(g,'A_'+key)
            for ix,n in enumerate(book):
                results.append(dict(gene=g,arm=key,order=ix+1,source=n,geo_A=b[ix],geo_B=get(g,'B_'+key)[ix],
                          nearest_same_gene=min(abs(data.loc[data.gene==g,['a','b','c']].to_numpy().ravel()-n)),
                          nearest_any=nearest(n)))
            for name,val in [('source',book),('A',b),('B',get(g,'B_'+key))]:
                s=np.sort(plots);r=np.sort(val)
                diag.append(dict(gene=g,arm=key,comparison=name,bar_mean=np.mean(val),dot_mean=np.mean(s),
                   max_pixel_error=np.abs(s-r).max()*px,low_y=min(p[1] for p in marks),high_y=max(p[1] for p in marks)))
                pair[name,key]=val
        for n in ['source','A','B']:
            a,b=pair[n,'WT'],pair[n,'Q']
            stats.append(dict(gene=g,source=n,wt=a.mean(),mut=b.mean(),ratio=b.mean()/a.mean(),
                        p_pooled=ttest_ind(b,a,equal_var=True).pvalue,p_welch=ttest_ind(b,a,equal_var=False).pvalue))
    cross=[]
    for sheet,groups in [('Fig. 6',['A_WT','A_Q']),('Fig. 7',['A_scr','A_R2']),('Suppl.Fig.15',['B_scr','B_R3'])]:
        q=list(w[sheet].values)
        assert 'TPM' in q[4][1]
        for i,key in enumerate(groups):
            v=[r[1] for r in q[5+3*i:8+3*i]]
            e=np.abs(get('Rest',key)-v)
            cross.append(dict(sheet=sheet,gene='Rest',arm=key,matched=(e<1.e-6).sum(),max_error=e.max()))
    write(out,'p7_values',results);write(out,'p7_dots',diag);write(out,'p7_comparisons',stats)
    write(out,'p7_crosscheck',cross)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
