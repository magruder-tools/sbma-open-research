"""Blood compartment and processing challenges for R15."""
from sources import *
from scipy.stats import rankdata
FIELDS=['vortex','cold2','cold24','cold72','room2','room24','thaw2','thaw3','thaw11']


def exposures(t,d):
    rows=[]
    for ix,n,labels in [(18,2,['vortex']),(20,3,FIELDS[1:6]),(24,3,FIELDS[6:])]:
        table=list(book(d,'13383461_'+str(ix)).worksheets[0].values)[n:]
        for j,k in enumerate(labels):
            X=pd.DataFrame([dict(protein=r[3],seq=r[0],r=i,fc=r[5+j*3],p=r[6+j*3],q=r[7+j*3])
                            for i,r in enumerate(table,n+1) if r[0]])
            assert (X.fc>0).all()
            X['l']=np.log2(X.fc)
            c=X.groupby('protein')['l'].median()
            t[k]=t.protein.map(c)
            for thresh,suffix in [(1,'large'),(.5,'moderate')]:
                label=k+'_'+suffix
                pos=X[(X.p<.05)&(X.l>thresh)]
                neg=X[(X.p<.05)&(X.l < -thresh)]
                high=t.protein.isin(pos.protein)
                low=t.protein.isin(neg.protein)
                # Four states, including neutral and conflicting. Blank if unlisted.
                t[label]=np.select([high&low,high,low,t[k].notna()],[2,1,-1,0],default=np.nan)
                rows.append(dict(group=label,rows=len(X),up=len(pos),down=len(neg),total=len(pos)+len(neg),
                          q_gt1=sum(X.q>1),unique_up=pos.protein.nunique(),unique_down=neg.protein.nunique(),
                          matched_up=sum(high&t.eligible),matched_down=sum(low&t.eligible),
                          conflict=sum(high&low&t.eligible)))
    save('audit',rows)
    return t


def cells(t,d):
    f=book(d,'12992542_2')
    for k,sheet in [('mem','Membrane extract'),('cyto','Cytoplasmic extract')]:
        tab=pd.DataFrame([dict(protein=r[0],psm=r[11],peps=r[10],status=r[2],conf=r[7])
                            for r in list(f[sheet].values)[1:]if r[0]])
        x=tab[(tab.status=='reviewed')&(tab.conf=='High')&(tab.peps>=1)]
        t[k]=t.protein.map(x.groupby('protein').psm.max())
        t[k+'_all']=t.protein.map(tab.groupby('protein').psm.max())
    f=list(book(d,'8196183_2').worksheets[0].values)
    tab=pd.DataFrame([dict(protein=r[0],subjects=r[13],glob=r[14])for r in f[2:] if r[0]])
    t['platelet']=t.protein.map(tab.groupby('protein').subjects.max())
    t['plt_global']=t.protein.map(tab.groupby('protein').glob.max())
    f=list(book(d,'6835559_3').worksheets[0].values)
    for k,lo,hi in [('rc',10,39),('pt',48,77),('co',89,119)]:
        t[k]=t.name.map({r[2]:r[8 if k!='co' else 6] for r in f[lo-1:hi]})
    return t


def report(t):
    out=[]
    for g,y in [('all',t),('orig',t[t.hem.notna()]),('new',t[t.new])]:
        def add(a,l):
            out.append(summary(a,g+'_'+l))
        add(y,'reference')
        for k in FIELDS:
            add(y[y[k].notna()],k+'_listed')
            for sub in ['large','moderate']:
                p=y[k+'_'+sub]
                for j,label in [(1,'up'),(-1,'down'),(0,'neutral')]:
                    add(y[p==j],k+'_'+sub+'_'+label)
        for k in ['mem','cyto','platelet','mem_all','cyto_all','plt_global']:
            a=y[y[k].notna()]
            add(a,k+'_all_rows')
            if len(a):
                cut=a[k].quantile(2/3,interpolation='higher')
                add(a[a[k]>=cut],k+'_upper')
                add(a[a[k]<cut],k+'_rest')
            add(y[y[k].isna()],k+'_unmatched')
        for k in ['rc','pt','co']:
            add(y[y[k].notna()],k)
        add(y[y.co>0],'plasma')
        add(y[y.co<0],'serum')
    save('groups',out)
    hits=t[t.discord | (t.rep&~t.discord)]
    save('shortlist',hits[['name','protein','nih','ucl','new','discord','rep','hem_row','hem','ix','aps','soma',
        'red','soma_ft','cyto','mem','platelet','rc','pt','co','vortex_large','room24_large','cold24_large','thaw11_large']])
    return pd.DataFrame(out)


def shared(t):
    g=t[t.hem.notna()&t.soma.notna()]
    checks=[]
    for k,a in [('first',g),('first_rbc',g[g.blood=='Y']),('single',g[g.single]),
                ('single_rbc',g[g.single&(g.blood=='Y')]),('other',g[g.blood!='Y'])]:
        checks.append(dict(group=k,n=len(a),soma_rbc=a.red.sum(),**dict(a[['hem','soma','soma_ft','freeze','diffd']].corr('spearman').loc['hem'])))
    save('overlap',checks)


def gather(sbma,sun,hem,d):
    t=baseline(sbma,sun,hem,d)
    a=cells(exposures(t,d),d)
    return a[a.eligible].copy()


if __name__=='__main__':
    t=gather(*sys.argv[1:5])
    out=report(t)
    shared(t)
    v=out[out.group.str.fullmatch('all_(reference|.*large_up|cyto_upper|mem_upper|platelet_upper|rc|pt|plasma|serum)')]
    print(v[['group','n','both','larger','gap','larger_prop','hem_med','soma_med']].round(3).to_string(index=False))
