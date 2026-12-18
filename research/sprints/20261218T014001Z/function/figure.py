"""Read the three week-9–11 mutant weight contrasts and draw a new summary of Fig. 8A."""
import hashlib,io,sys
from pathlib import Path
import pymupdf
from PIL import Image
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

base='https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/PMC9902531.1.pdf'
def digitize(src,d):
    assert hashlib.sha256(src.read_bytes()).hexdigest()=='9736bf54caf0d46c0015ce91d6feae45f819baee276ade985602409af111f147'
    doc=pymupdf.open(src)
    img,=doc[11].get_images()
    assert img[2:4]==(2050,2101)
    a=np.asarray(Image.open(io.BytesIO(doc.extract_image(img[0])['image'])).convert('RGB')).astype(int)
    # Axis y=525 at 10g and y=211 at 30g, from tick centers. Use week positions from x ticks.
    fit=[]
    for w,x in zip((9,10,11),(339,398,456)):
        for half in (5,6,7):
            p=a[340:402,x-half:x+half+1,:]
            for label,mask in [('C',p.max(-1)<62),('T',p[:,:,1]-p[:,:,0]>51)]:
                y=340+np.flatnonzero(mask.mean(1)>.72)
                assert 12<=len(y)<=19
                estimate=10+(525-y.mean())/15.7
                source=d.loc[(d.week==w)&(d.endpoint=='weight'),'mean_'+label].item()
                fit.append(dict(week=w,arm=label,half_width=half,x=x,y=y.mean(),readout=estimate,
                       source=source,absolute_error=abs(estimate-source)))
    return pd.DataFrame(fit)

def plot(d,out):
    plt.rcParams.update({'font.size':10,'axes.edgecolor':'#BBCCD5','font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'SBMA-X06'})
    fig,aa=plt.subplots(1,3,figsize=(12.8,4.45))
    fig.subplots_adjust(left=.055,right=.98,bottom=.26,top=.73,wspace=.22)
    ink='#112F42'; muted='#496272'
    fig.text(.045,.92,'Mouse performance depends on the test and the week',weight='bold',color=ink,fontsize=17)
    fig.text(.045,.85,'AR100Q mice  •  group means with one standard error  •  all measurements after dosing',fontsize=10.5,color=muted)
    for j,(ax,name,title,ylim) in enumerate(zip(aa,['weight','wire','rotarod'],['Weight (g)','Hanging wire (s)','Rotating rod (s)'],[(10,24),(0,67),(40,190)])):
        df=d[d.endpoint==name]
        ax.set_title(title,loc='left',fontweight='bold',color=ink,fontsize=11,pad=10)
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.75,color='#dfe9ee')
        ax.spines[['top','right']].set_visible(False)
        if j==2:ax.axvline(8.5,color='#A3B6BF',linestyle='--',lw=1)
        for k,c,m,ls,lab in [('C','#4D6079','o','--','Saline'),('T','#00796D','s','-','Treated')]:
            ax.errorbar(df.week,df['mean_'+k],yerr=df['sd_'+k]/np.sqrt(df['n_'+k]),
                        color=c,fmt=m,ls=ls,lw=2,elinewidth=1,capsize=2,markersize=4.5,
                        markerfacecolor='white' if k=='C' else c,label=lab)
        if j==1:ax.text(5.1,50,'All at 60 s, weeks 5–8',color=muted,fontsize=9)
        ax.set_ylim(*ylim);ax.set_xticks(range(5,14));ax.set_xlim(4.7,13.3)
        ax.tick_params(axis='both',labelsize=9,labelcolor=muted,length=0,pad=5)
        ax.set_xlabel('Age in weeks',fontsize=9,labelpad=6,color=muted)
    aa[0].legend(frameon=False,ncol=2,loc='lower right',fontsize=9,handlelength=2,columnspacing=1.4)
    fig.text(.045,.092,'Up to 8 treated and 9 saline mice. Missing one treated weight at week 12 and three motor tests at week 13.',color=ink,fontsize=9.6)
    fig.text(.045,.04,'Dashed divider marks an exploratory time split. Data from Prakasam et al. (2023), Fig. 8A source data. SBMA Open Research • X06–07',color=muted,fontsize=9)
    fig.savefig(out/'outcomes.svg',metadata={'Date':None})
    if len(sys.argv)>3:fig.savefig(sys.argv[3],dpi=125)
if __name__=='__main__':
    out=Path(sys.argv[2])
    d=pd.read_csv(out/'weeks.csv')
    t=digitize(Path(sys.argv[1]),d)
    print(t.groupby('half_width').absolute_error.max())
    t.to_csv(out/'digitized.csv',index=False,float_format='%.8g')
    plot(d,out)
