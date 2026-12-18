"""P63k,l. Compare sample composition proxies and held-out denervation responses.
GSE253469 tables and tracks share biological material. No strain inference.
"""
from denominators import data,init,MOUSE,PIN,PIN2,check,Path,sys,stats,np,pd
from tracks import TARGETS
from reference import bulk,tissues
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'aldehyde'/'uchl1'))
from panels import panels

SETS={
 'slow':'Myh7 Tnnc1 Tnni1',
 'fast':'Myh4 Tnnc2 Tnni2',
 'stress':'Ankrd1 Gadd45a Gadd45g Runx1 Hdac4 Xirp1',
 'mtj':'Col22a1 Tigd4 Adamts20 Col24a1 Ebf1',
 'cardiac':'Myh6 Tnni3 Mybpc3 Nppa Nppb Myl7 Myl4 Tnnt2',
 'damage':'Myh3 Myh8 Myog Myod1 Mymk Mymx',
 'stroma':'Pdgfra Fap Postn Dcn Col1a1 Col3a1',
 'muscle':'Ttn Acta1 Neb Ryr1 Obscn Myom1',
 'neural':'Sox10 Mpz S100b Ngfr Gfap',
 'leukocyte':'Ptprc Lyz2 Cd68 Aif1 Csf1r Adgre1',
 'response':'Chrng Eda2r Myog Scn5a Aldh3a1',
 'other':'Myl2 Myl3 Myl1 Tnnt1 Tnnt3 Actn3 Actc1 Cacna1s Chrna7'
}
HAND={k:v.split() for k,v in SETS.items()}
HOLD=set(TARGETS)|set(sum(HAND.values(),[]))


def ref(d,c,out):
    q={k:(y,mask) for k,y,mask in tissues(d,c)}
    u=[]
    for name in ['fiber_C_CPM','muscle_3m']:
        z,t=q[name]
        # pooled arithmetic mean CPM or TPM of at least one
        keep=(2**z-.5).mean(axis=1).ge(1)&~z.index.isin(HOLD)
        y=z.loc[keep]
        u.append((y.loc[:,t].mean(axis=1)-y.loc[:,~t].mean(axis=1)).rename(name))
    a=pd.concat(u,axis=1,join='inner').sort_index()
    print('Reference pool',len(a))
    tail={}
    for h,j in [('slower',1),('faster',-1)]:
        score=(j*a).min(axis=1)
        tail[h]=score.nlargest(50).index.tolist()
        assert score.nlargest(50).min()>0
        print(h,score.nlargest(50).min())
    selected=a.loc[sum(tail.values(),[])].copy()
    selected['direction']=['slower']*50+['faster']*50
    selected.to_csv(out/'training.csv',float_format='%.9g')
    b=[]
    for name,y,t in bulk(d):
        row={k:y.loc[y.index.intersection(tail[k])] for k in tail}
        w=row['slower'].mean()-row['faster'].mean()
        b.append([name,len(row['slower']),len(row['faster']),*stats(w.to_numpy(),t,False)])
    return tail,b


def contrasts(y):
    l,r,t=[np.tile(np.arange(6)<3,2),np.tile(np.arange(6)>=3,2),np.arange(12)>=6]
    for name,keep,case in [('left_BvsC',l,t),('right_BvsC',r,t),('C_RvsL',~t,r),('B_RvsL',t,r)]:
        yield name,y.iloc[:,keep],case[keep]


def analyze(name,y,extern,method,allrows,scores):
    groups={**HAND,**extern}
    target=y.index.intersection(sorted(HOLD))
    missing=HOLD-set(y.index)
    print(name,method,'absent',sorted(missing))
    for contrast,z,t in contrasts(y):
        delta=z.iloc[:,t].mean(axis=1)-z.iloc[:,~t].mean(axis=1)
        rank=delta.rank(method='min')
        for g in target:
            a=z.loc[g].to_numpy()
            allrows.append([name,method,contrast,g,len(delta),int(rank[g]),*stats(a,t,False)])
        sc={}
        for k,genes in groups.items():
            v=z.loc[z.index.intersection(genes)]
            if v.empty:continue
            if k in extern:assert not (set(v.index)&HOLD)
            sc[k]=v.mean().to_numpy()
            scores.append([name,method,contrast,k,len(v),np.median(delta.loc[v.index]),*stats(sc[k],t,False)])
        for a,b in [('slow','fast'),('slower','faster')]:
            scores.append([name,method,contrast,a+'-'+b,np.nan,np.nan,*stats(sc[a]-sc[b],t,False)])


if __name__=='__main__':
    d,c,j,out=map(Path,sys.argv[1:5])
    out.mkdir(exist_ok=True,parents=True)
    init(d,False,False)
    check(d,{k:v for k,v in {**PIN,**PIN2}.items() if k.startswith(('GSE244547','GSE287451','GSE198266'))})
    tail,b=ref(d,c,out)
    ext=panels(j,'--fetch' in sys.argv)
    ext={k:sorted(set(v)-HOLD) for k,v in ext.items() if k!='human'}
    ext.update(tail)
    x,urls=data(d)
    a=x.iloc[:,8:]
    rows=[];scores=[]
    for offset in [.05,.5,1.]:
        analyze('released',np.log2(a+offset),ext,offset,rows,scores)
    z=pd.concat([pd.read_csv(out/('tr'+str(i)+'.csv'),index_col=0)['mm9'] for i in range(12)],axis=1)
    assert not z.isna().any().any()
    z[z<1.e-9]=0
    analyze('track',np.log2(z+.01),ext,.01,rows,scores)
    fields='base exposed delta lo hi positive total omitMin omitMax'
    for fname,tab,head in [('markers',rows,'type offset contrast gene count rankAscending'),
                          ('sets',scores,'type offset contrast panel genes medianChange'),
                          ('heldout',b,'comparison slower faster')]:
        table=pd.DataFrame(tab,columns=(head+' '+fields).split())
        table.to_csv(out/(fname+'.csv'),index=False,float_format='%.10g')
        print(fname,len(table))
