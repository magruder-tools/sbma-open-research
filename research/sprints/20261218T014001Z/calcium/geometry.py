"""P61k,l. Second dot reader and comparison with the vector extraction."""
from report import *
import pdfplumber


def check(path):
    inputs(path)
    with pdfplumber.open(path/'march.pdf')as d:
        c=d.pages[12].curves
        dots=[v for v in c if len(v['pts'])==5 and 1.1<v['width']<1.28
                  and 1.1<v['height']<1.28 and 250<v['top']<306]
    assert len(dots)==46
    z=np.array([np.mean(v['pts'][:4],axis=0) for v in dots])
    high=[]
    for name,a,b,geo in graphical(path):
        axis=XBASE[name]
        upper,lower=(251.27,305.07) if name in ('serca1','casq') else (251.265,305.046)
        for off,v in [(12.13,a),(26.14,b)]:
            read=z[abs(z[:,0]-axis-off)<4,1]
            h=(lower-read)*2.5/(lower-upper)
            assert len(h)==len(v)
            high.append(max(abs(np.sort(h)-np.sort(v))))
    print('Alternative vector reader and rounded axes, largest difference',max(high))
    assert max(high)<.0002
    records=list(workbook(path))
    assert sum(len(a)+len(b)for k,a,b,*_ in records)==45
    g=pd.read_csv(sys.argv[2]+'/geometry.csv')
    ratios=g.cap_half_width/g.sem_dots
    assert 1.98<ratios.max()<2.02 and np.allclose(ratios.drop(index=ratios.idxmax()),1,atol=.006)
    assert (g.loc[ratios.idxmax(),['marker','group']].values==['sln','control']).all()


if __name__=='__main__':check(Path(sys.argv[1]))
