"""P61g. Original summary of joint bounds. Also report calibration diagnostics."""
from margins import *


def sweep(folder,output):
    files(folder)
    raw=original(folder)
    data=[]
    for threshold in range(15,90,5):
        for panel in GRID:
            for arm in range(2):
                v,p=estimate(raw,panel,arm,threshold,0)
                data.append([threshold,panel,arm,v[0]])
    tab=pd.DataFrame(data,columns=['color','panel','arm','sum'])
    tab.to_csv(output/'calibration.csv',index=False,float_format='%.7f')
    print(tab.groupby('color')['sum'].agg(['min','max',lambda s:abs(s-100).mean()]).round(3))


def draw(output,dst):
    a=pd.read_csv(output/'paired.csv')
    labels={'GA':'Gastrocnemius','TA':'Tibialis anterior','SOL':'Soleus'}
    ink='#152f42';mut='#445e70';light='#d4dfe4';blue='#067367';orange='#aa4b20'
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="680" viewBox="0 0 1100 680" role="img">',
         '<title>Figure 8 bounds for simultaneous smaller fiber area and higher staining</title>',
         '<desc>Only the two faster muscles in the transgenic group have bounds entirely above a majority. In the knock-in model every interval includes one half.</desc>',
         '<rect width="1100" height="680" fill="white"/>','<g font-family="DejaVu Sans,Arial,sans-serif">']
    def txt(x,y,s,size=17,col=ink,bold=False,anchor='start'):
        weight=700 if bold else 400
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{col}">{s}</text>')
    def line(x,y,u,v,col,w=1):
        out.append(f'<line x1="{x:.2f}" x2="{u:.2f}" y1="{y}" y2="{v}" stroke="{col}" stroke-width="{w}"/>')
    def axis(p):return 358+530*p
    txt(38,43,'A smaller fiber with higher NADH staining',31,ink,True)
    txt(38,79,'Probability that both hold for a random model fiber compared with an independent control fiber',18,mut)
    line(40,118,87,118,blue,11);txt(100,124,'All pairings and bin orders',16)
    line(366,118,421,118,'#8499a7',3);txt(435,124,'With 3 percentage points of extra uncertainty per cumulative proportion',16)
    for f in [0,.25,.5,.75,1]:
        line(axis(f),179,axis(f),531,mut if f==.5 else light,1.8 if f==.5 else 1)
        txt(axis(f),166,f'{f:.0%}',16,mut,f==.5,'middle')
    txt(38,166,'MOUSE MODEL',14,mut,True);txt(174,166,'MUSCLE',14,mut,True)
    txt(990,166,'RANGE',14,mut,True,'middle')
    for i,model in enumerate(['Tg','KI']):
        for j,muscle in enumerate(['GA','TA','SOL']):
            y=209+184*i+53*j
            if not j:txt(38,y+6,['Transgenic','Knock-in'][i],17,ink,True)
            txt(174,y+6,labels[muscle],17)
            q=a[(a.muscle==muscle)&(a.model==model)]
            for d in [.03,0.]:
                v=q[q.cdf_slack==d]
                l=v.lower.min();h=v.upper.max()
                color=blue if l>.5 else orange if h<.5 else mut
                if d:
                    line(axis(l),y,axis(h),y,'#8499a7',3)
                    for k in [l,h]:line(axis(k),y-6,axis(k),y+6,'#8499a7',2)
                else:
                    line(axis(l),y,axis(h),y,color,13)
                    txt(990,y+6,f'{100*l:.1f}–{100*h:.1f}%',17,color,True,'middle')
    line(38,354,1060,354,light)
    line(38,546,1060,546,light)
    txt(38,579,'Ranges describe the plotted fibers under common weighting. They do not measure uncertainty across mice.',17,ink,True)
    txt(38,610,'The 50% line marks a majority. It is not a null model. The two strains were evaluated at different ages.',16,mut)
    txt(38,649,'P61g   /   Derived from Molotsky et al. (2022), Fig. 8B–O   /   Nine graph calibrations   /   Preliminary',15,mut)
    out.append('</g></svg>')
    dst.write_text('\n'.join(out)+'\n')


if __name__=='__main__':
    folder,output,dst=map(Path,sys.argv[1:4])
    sweep(folder,output)
    draw(output,dst)
