"""R06d–e. Secondary aggregate checks. No source rows or image coordinates written."""
from imaging import *
from scipy.optimize import linear_sum_assignment


def endpoints(img,c):
    # Horizontal-axis ticks, 10 U/L apart. Omit the background text.
    where=np.where((img[339:351,:]<c).sum(axis=0)>=6)[0]
    cols=where[((where>=145)&(where<=526))|((where>=676)&(where<=1055))]
    vals=[g.mean() for g in np.split(cols,np.where(np.diff(cols)>2)[0]+1)]
    assert len(vals)==12
    return np.asarray(vals).reshape(2,6)[:,[0,-1]]


def compare(img,data):
    out=[]
    for w,name in enumerate(['2A','2B']):
        tab=data[:,[1,2 if w==0 else 0]]
        tab=tab[np.isfinite(tab).all(axis=1)]
        for tc,pc,rad in itertools.product([50,90,130,170,210],[60,95,125,155,180],[2.5,3,3.5,4]):
            v,n=marks(img,name,rad,pc,'peaks')
            assert n==len(tab)
            low,high=endpoints(img,tc)[w]
            x=(v[:,0]-low)*50/(high-low)
            # For a chart-reading error d pixels at every tick and symbol,
            # each x can move at most 100d / (high-low) U/L. This follows
            # by moving both ticks one way and the symbol the other way.
            err=100/(high-low)
            diff=tab[:,0].mean()-x.mean()
            # Compare unordered marginal distributions only. Maximum
            # possible agreement in the two frequency distributions under
            # ±0.5 table rounding and the stated chart error.
            def lower_bound(d):
                bad=(abs(tab[:,0,None]-x)>.5+d*err+1e-9).astype(int)
                i,j=linear_sum_assignment(bad)
                return int(bad[i,j].sum())
            out.append(dict(panel=name,axis_threshold=tc,symbol_threshold=pc,radius=rad,
                       table_minus_figure_mean=diff,UL_per_pixel_bound=err,
                       min_discrepancies_1px=lower_bound(1),min_discrepancies_3px=lower_bound(3),
                       min_discrepancies_6px=lower_bound(6),min_discrepancies_10px=lower_bound(10)))
        rows=[r for r in out if r['panel']==name]
        print(name,'aggregate checks')
        for key in list(rows[0])[4:]:
            print(key,min(r[key] for r in rows),max(r[key] for r in rows))
    save('scale.csv',out)


def reported():
    res=[]
    for source,n,v,d,dy in [('2017 B',13,.43,.01,.005),('2017 B',14,.43,.01,.005),
            ('2022 A',11,.58,.0063,.00005),('2022 B',13,.41,.018,.0005)]:
        for squared in (False,True):
            power=.5 if squared else 1.
            a=prob((v+.005)**power,n)
            b=prob((v-.005)**power,n)
            res.append(dict(panel=source,n=n,hypothesis='R2' if squared else 'r',
                p=prob(v**power,n),min_p=a,max_p=b,
                fits_rounding=bool(max(a,d-dy)<min(b,d+dy))))
    save('report.csv',res)


if __name__=='__main__':
    reported()
    assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()==FILENAMES[1]
    assert hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest()==FILENAMES[2]
    compare(read_pdf(sys.argv[1],4,(440,1201)),lab_data(sys.argv[2]))
