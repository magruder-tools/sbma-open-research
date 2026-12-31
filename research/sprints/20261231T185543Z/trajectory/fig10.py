"""Supplementary Fig. 10d–f. Read native raster points, source workbook and both GEO series.
Coordinates in the source image. Only summary checks and newly computed estimates are released.
"""
from itertools import permutations
import csv,gzip,math,sys
from collections import defaultdict
import openpyxl
import fitz
import numpy as np
import pandas as pd
from scipy.stats import tukey_hsd,ttest_ind,f_oneway
from source import save,checked
from cord import bulk,prior_checked
from contrasts import contrast,program

BASE='41467_2026_70244_'
GENES=['Kcng4','Rab37','Tmod1']
COLS=[19,22,25]
HEAT='Gria1 Scn4b Kcng4 Kcnj14 Aox1 Gls2 Rab37 Tmod1 Dmp1 Col5a3 Spp1 Thrsp Thrb'.split()
def book(folder):
    f=prior_checked(folder,BASE+'MOESM4_ESM.xlsx')
    x=openpyxl.load_workbook(f,read_only=True,data_only=False)
    t=list(x['Suppl. Fig. 10'].values);x.close()
    assert t[5][11:15]==('Gene','WT','AR-97Q','AR-ASO')
    assert 'testosterone' in t[3][11]
    assert [r[11] for r in t[6:19]]==HEAT[:-1]+['Thrsb']
    for j in COLS:
        assert t[5][j]==GENES[COLS.index(j)]==t[18][j]
        assert all(isinstance(t[i][j],(int,float)) for i in list(range(6,15))+list(range(19,25)))
    fc=np.array([r[12:15] for r in t[6:19]],float)
    assert (fc[:,0]==1).all()
    qpcr={}
    for panel,groups,i in [('e',['WT','97Q','T'],6),('f',['WT_vehicle','WT_T'],19)]:
        for j,g in zip(COLS,GENES):
            for a,label in enumerate(groups):
                qpcr[panel,g,label]=np.array([t[k][j] for k in range(i+3*a,i+3*a+3)],float)
    return fc,qpcr

def raster(folder):
    doc=fitz.open(checked(folder,BASE+'MOESM1_ESM.pdf'))
    p=doc[12]
    assert len(p.get_images())==1 and p.get_images()[0][0]==83
    image=fitz.Pixmap(doc,83)
    assert (image.width,image.height,image.n)==(2916,3290,3)
    return np.frombuffer(image.samples,dtype=np.uint8).reshape(image.height,image.width,3).copy()

# x offset 1440, y offsets 1900 (e) and 2690 (f). Values read on the original 2916x3290 raster.
DOTS={
 ('e','Kcng4'):(536,161.5,4,[[(198,203),(198,290),(198,447)],[(273,405),(283,427),(262,430)],[(348,447),(348,464),(348,485)]]),
 ('e','Rab37'):(550,196.5,2,[[(579,289),(579,316),(579,413)],[(650,357),(661,405),(639,411)],[(720,455),(731,483),(710,488)]]),
 ('e','Tmod1'):(559,227,4,[[(982,264),(982,302),(982,420)],[(1038,383),(1058,392),(1048,417)],[(1114,466),(1114,479),(1114,489)]]),
 ('f','Kcng4'):(445.5,106.5,1.5,[[(221,220),(221,289),(221,363)],[(318,299),(318,327),(318,384)]]),
 ('f','Rab37'):(448.5,113.5,1.5,[[(605,225),(605,294),(605,317)],[(701,231),(711,310),(691,317)]]),
 ('f','Tmod1'):(444.5,102.5,1.5,[[(997,235),(1007,283),(987,292)],[(1095,217),(1095,289),(1095,334)]])}
def points(image,table,result):
    for (panel,gene),(bottom,top,value,dots) in DOTS.items():
        n=1900 if panel=='e' else 2690
        groups=['WT','97Q','T'] if panel=='e' else ['WT_vehicle','WT_T']
        pp=(bottom-top)/value
        for key,marks in zip(groups,dots,strict=True):
            for x,y in marks:
                assert image[n+y-1:n+y+2,1440+x-1:1440+x+2].mean()<90,(panel,gene,key,x,y)
            obs=np.sort([(bottom-y)/pp for x,y in marks])
            src=np.sort(table[panel,gene,key])
            errors=np.abs(src-obs)*pp
            val=sorted((gene1,gr1) for (p1,gene1,gr1),z in table.items()
               if p1==panel and gene1!=gene and np.array_equal(z,table[panel,gene,key]))
            # Quantify uncertainty conservatively when matching points, axes and labels.
            trial=[]
            for z,u in [(bottom+i,top+j) for i in [-1,1] for j in [-1,1]]:
                predicted=z-src*(z-u)/value
                observed=np.array(sorted([y for x,y in marks],reverse=True))
                trial.append(np.max(np.maximum(0,abs(predicted-observed)-2)))
            result['fig10_points'].append(dict(panel=panel,gene=gene,group=key,mice=len(src),
              workbook_mean=src.mean(),raster_mean=obs.mean(),raster_min=obs.min(),raster_max=obs.max(),
              pixels_per_unit=pp,largest_pixel_difference=errors.max(),within_two_pixels=(errors<=2).sum(),
              residual_at_best_corner=min(trial),lower_bound_after_axis_and_dot_error=max(0,errors.max()-3),
              identical_other_triplet=' '.join(a+'_'+b for a,b in val)))
def heat(folder,fc,result):
    for key,arm in [('GSE286003','T'),('GSE261519','ARASO')]:
        data,_,_=bulk(folder,key)
        groups=['WT','AR97Q',arm]
        z=[data['P7',name][0] for name in groups]
        assert all(set(HEAT)<=set(a.index) and 'Thrsb' not in a.index for a in z)
        by=np.array([a.loc[HEAT].to_numpy() for a in z])
        for scale in ['means','log_0.5','log_0.1','log_1.0','means_round_3','means_round_2','geometric']:
            if scale=='means':m=by.mean(-1)
            elif scale.startswith('means_round'):m=by.mean(-1).round(int(scale[-1]))
            elif scale=='geometric':m=by.prod(-1)**(1/3)
            else:m=2**np.log2(by+float(scale.split('_')[-1])).mean(-1)
            ratios=m/m[0]
            for j in [1,2]:
                v=ratios[j];b=fc[:,j]
                diff=abs(v-b)
                result['fig10_match'].append(dict(series=key,metric=scale,column='NO'[j-1],group=groups[j],total=len(b),
                    to_six_places=(diff<=.5e-6).sum(),to_eight_places=(diff<=.5e-8+1e-14).sum(),
                    median_error=np.median(diff),max_error=diff.max(),rho=pd.Series(v).corr(pd.Series(b),method='spearman')))
                if scale=='means':
                    for i,g in enumerate(HEAT):
                        result['fig10_ratios'].append(dict(series=key,column='NO'[j-1],group=groups[j],excel_row=i+7,
                          gene=g,header_match=j==1 or arm=='ARASO',printed_symbol='Thrsb' if g=='Thrb' else g,
                          arithmetic_fold=v[i],workbook_difference=v[i]-b[i],geo_wt=m[0,i],geo_other=m[j,i]))

def statistics(q,result):
    for g in GENES:
        wt,m,t=[q['e',g,k] for k in ['WT','97Q','T']]
        v,d=[q['f',g,k] for k in ['WT_vehicle','WT_T']]
        groups=[wt,m,t]
        omnibus=f_oneway(*groups)
        post=tukey_hsd(*groups)
        ci=post.confidence_interval()
        for i,j in [(1,0),(2,0),(2,1)]:
            u,h=groups[i],groups[j]
            r=contrast(np.log2(u),np.log2(h))
            result['fig10_tests'].append(dict(panel='e',gene=g,comparison={(1,0):'97Q_vs_WT',(2,0):'T_vs_WT',(2,1):'T_vs_97Q'}[i,j],
                arithmetic_ratio=u.mean()/h.mean(),mean_difference=u.mean()-h.mean(),p_anova=omnibus.pvalue,
                tukey_low=ci.low[i,j],tukey_high=ci.high[i,j],p_tukey=post.pvalue[i,j],**r))
        result['fig10_tests'].append(dict(panel='f',gene=g,comparison='WT_T_vs_WT_vehicle',
            arithmetic_ratio=d.mean()/v.mean(),mean_difference=d.mean()-v.mean(),
            p_t=ttest_ind(d,v,equal_var=True).pvalue,p_welch=ttest_ind(d,v,equal_var=False).pvalue,
            **contrast(np.log2(d),np.log2(v))))
def run(glia,other,out):
    fc,q=book(glia)
    result=defaultdict(list)
    points(raster(other),q,result)
    heat(glia,fc,result)
    statistics(q,result)
    for k,v in result.items():save(out,k,v)
if __name__=='__main__':
    run(*sys.argv[1:])
