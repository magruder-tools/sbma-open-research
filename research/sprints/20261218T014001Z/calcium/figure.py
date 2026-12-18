"""P61r. Derived identification thresholds only."""
from report import *


def draw(path,dst):
    x=pd.read_csv(path/'ordering.csv')
    g=x.pivot(index='controls',columns='cases',values='factor')
    q=pd.read_csv(path/'panel.csv')
    p=q[(q.source=='workbook')&(q.overlap=='maximum')]
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="653" viewBox="0 0 1080 653" role="img">',
         '<title>How much variation would allow SLN and SERCA1 to share an ordering?</title>',
         '<desc>Under maximal overlap the least common multiplicative tolerance is 2.30 versus 1.54 if one control and three cases overlap. All entries are conditional.</desc>',
         '<rect width="1080" height="653" fill="white"/>','<g font-family="DejaVu Sans,Arial,sans-serif">']
    ink='#142f44';teal='#075c60';mut='#435d6a'
    def label(x,y,text,sz=17,color=ink,b=False,align='start'):
        wt=700 if b else 400
        out.append(f'<text x="{x}" y="{y}" font-weight="{wt}" fill="{color}" font-size="{sz}" text-anchor="{align}">{text}</text>')
    def rect(x,y,w,h,c):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
    label(40,47,'Can SLN and SERCA1 put the same biopsies in the same order?',27,ink,True)
    label(40,82,'Smallest factor by which each measurement may need to move up or down to permit agreement',18,mut)
    label(317,143,'SBMA biopsies in both assays',18,ink,True,'middle')
    label(42,175,'Controls',16,mut,True)
    for j in range(4):
        label(179+94*j,175,str(j+1),17,mut,True,'middle')
        label(75,221+68*j,str(j+1),18,mut,True,'middle')
    for i,j in itertools.product(range(4),range(4)):
        v=g.iloc[i,j]
        c='#e7eef0' if v<1.01 else '#c4e1df' if v<1.5 else '#87c8c3' if v<1.65 else '#177675' if v<2 else '#0c464e'
        rect(134+94*j,188+68*i,90,64,c)
        label(179+94*j,228+68*i,f'{v:.2f}×',20,'white' if v>=1.65 else ink,True,'middle')
    label(565,143,'If as many biopsies overlap as possible',18,ink,True)
    def choose(k,l):
        a=p[p['first'].isin([k,l])&p['second'].isin([k,l])]
        return a.multiplicative.item()
    for i,(k,t)in enumerate([('ryr1','RYR1'),('pv','PV'),('sln','SLN')]):
        v=choose('serca1',k)
        y=188+i*85
        label(565,y+8,'SERCA1 with '+t,17,mut,True)
        rect(565,y+25,344,16,'#edf2f4')
        rect(565,y+25,344*(v-1)/1.5,16,teal)
        label(972,y+40,f'{v:.2f}×',18,ink,True,'end')
    label(565,440,'1×',14,mut)
    label(909,440,'2.5×',14,mut,False,'end')
    rect(40,491,996,2,'#d7e2e6')
    label(40,529,'The actual overlap is unknown. The two assays used different loading controls.',20,ink,True)
    label(40,565,'A factor of 1.54 permits any value to lie between its reported value divided by 1.54 and multiplied by 1.54.',16,mut)
    label(40,590,'Variation can include assay error or biology outside the model. Cells show bounds, not estimated error rates.',16,mut)
    label(40,629,'P61r   /   Derived from Marchioretti et al. (2023), Figure 8a source workbook   /   Exploratory',15,mut)
    out.append('</g></svg>')
    dst.write_text('\n'.join(out)+'\n')


if __name__=='__main__':draw(*map(Path,sys.argv[1:3]))
