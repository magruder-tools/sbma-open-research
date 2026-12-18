"""R16. Selected joint hits and comparison against the rest of the screen."""
from independent import *
from xml.sax.saxutils import escape


def make(pool):
    paper='#ffffff'
    ink='#132e43'
    grey='#435c6f'
    pale='#d1dfe5'
    teal='#007b74'
    orange='#b54718'
    marks=[x for x in pool if x['sig_n']and x['sig_u']and x['det']]
    same=[x for x in marks if x['same']]
    diff=[x for x in marks if not x['same']]
    assert (len(same),len(diff))==(40,6)
    V=['<svg xmlns="http://www.w3.org/2000/svg" width="1130" height="822" viewBox="0 0 1130 822">',
       '<title>Blood-cell sensitivity in the selected SBMA proteins</title>',
       '<desc>All six joint hits of opposite sign scored higher than all forty of the same sign. This separation breaks down for hits in one screen.</desc>',
       '<rect width="1130" height="822" fill="white"/>']
    def text(x,y,msg,size=18,c=grey,anchor='start',w=400):
        V.append(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" font-weight="{w}" fill="{c}" text-anchor="{anchor}">{escape(msg)}</text>')
    def line(x,y,a,b,c=pale,w=1):
        V.append(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{w}"/>')
    def dot(x,y,c,name):
        V.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.2" fill="{c}" stroke="white" stroke-width=".75"><title>{escape(name)}</title></circle>')
    text(50,42,'R16   /   BLOOD PROTEINS   ·   SBMA OPEN RESEARCH',15,teal,w=700)
    text(48,88,'Blood-cell variation separates the 46 joint hits',34,ink,w=700)
    text(50,124,'Each dot shows how much more of a protein’s variation UK Biobank could explain',20)
    text(50,151,'by adding blood-cell measures to a demographic model.',20)
    X=lambda v:260+5100*float(v)
    for i in [0,3,6,9,12,15]:
        x=X(i/100)
        line(x,200,x,418)
        text(x,446,str(i)+'%',16,grey,'middle')
    line(260,418,X(.15),418,grey)
    for group,y,color,cap in [(same,298,teal,'Same direction'),(diff,375,orange,'Opposite directions')]:
        text(50,y-5,cap,18,ink,w=700)
        text(50,y+22,str(len(group))+' proteins',17,color)
        line(260,y,1025,y)
        marks=[]
        for item in sorted(group,key=lambda a:a['cells']):
            x=X(item['cells'])
            row=next(k for k in range(20)if not any(x-ox<11.4 and row==k for ox,row in marks))
            marks.append((x,row))
            dot(x,y-row*11.6,color,item['name']+'  '+format(float(item['cells'])*100,'.2f')+'%')
    x=X(max(a['cells']for a in same))
    text(x,267,'Maximum 7.96%',17,teal,'middle',700)
    x=X(min(a['cells']for a in diff))
    text(x,329,'Minimum 10.13%',17,orange,'middle',700)
    text(50,504,'Does the separation extend beyond the 46?',25,ink,w=700)
    text(50,536,'How often signs differed after a split at 10%, chosen after seeing these data',18)
    text(50,580,'Pass adjusted P < .05',17,ink,w=700)
    for x,msg in [(600,'10% or below'),(883,'Above 10%')]:
        text(x,580,msg,17,ink,'middle',700)
    line(50,593,1072,593)
    for i,(n,u,label) in enumerate([(True,True,'Both screens'),(True,False,'NIH only'),(False,True,'UCL only'),(False,False,'Neither')]):
        y=623+34*i
        text(50,y,label,17)
        for x,flag in [(600,False),(883,True)]:
            g=[a for a in pool if a['sig_n']==n and a['sig_u']==u and a['det']and(a['cells']>D('.1'))==flag]
            k=sum(not a['same']for a in g)
            text(x,y,f'{k} / {len(g):,}   ({100*k/len(g):.0f}%)',17,ink,'middle',700 if i==0 else 400)
    line(50,743,1072,743)
    text(50,773,'All groups require >50% above the detection limit at both sites. The threshold has no clinical interpretation.',15)
    text(50,799,'Tebbenkamp et al. Fig2 B.D+Fig3    ·    Sun et al. ST25    ·    AI-assisted exploratory analysis    ·    18 December 2026',14)
    V.append('</svg>')
    (HERE/'separation.svg').write_text('\n'.join(V)+'\n')


if __name__=='__main__':make(pairs(*read(*sys.argv[1:3])))
