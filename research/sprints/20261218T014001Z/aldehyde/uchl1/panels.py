"""P59j. First check what an MTJ label captures with external panels.
Source data are not redistributed. Coordinates in the specimen are unknown.
"""
from neighbors import *
from overlap import differences,together
from scipy.spatial import cKDTree
from matched import standardized, upper
import urllib.request,hashlib
REF={
 '41467_2020_20064_MOESM4_ESM.xlsx':('PMC7732842.1','b91d79ae4dd7b25e6e16d4efd00bcee2e44f100d385cb897b50355e4eb067552'),
 '41467_2020_20063_MOESM3_ESM.xlsx':('PMC7733460.1','1ac726bd9b7041d9623bcfd18c74dea16d8c83a74eeec179b68ca6e0181f7d73')}
LOOK='''Myomaker Mymx Myomixer Mymk Myod1 Myog AChR AChE Tcf4 Rapsn Bmp2 Sox9 Dysf Fos
Gadd45a Gadd45g Hdac4 Obscn Sdc4 Dclk1 Cryab Gpx3 Myl9 Des Acta2 Col22a1 Foxo1
Sox10 Fn1 Bgn Postn Fap Egr1 Cd34 Tagln Tnc Sox2 Mkx Scx Tnmd Myl3 Itga7 Itgb1
Mmp2 Aurka Mki67 Myh8 Myh3 Acta1 Celf1 Igf1 Ryr1 Slc6a8 Timp1 Scn5a Pln Gfap'''.split()
HUMAN='Abi3bp Ablim1 Adamtsl1 Bicd1 Cpm Fhod3 Fras1 Frem2'.split()
DISPLAY='''Col22a1 Tigd4 Adamts20 Col24a1 Ebf1 Flnc Xirp1 Fhl1 Klhl40 Ahnak Myh3 Mymk
Gadd45a Runx1 Scn5a Uchl1 Eda2r Sln Chrng Ankrd1 Nfkb2 Map3k14 Myog'''.split()


def panels(folder,fetch=False):
    books=[]
    for name,(loc,sha) in REF.items():
        f=folder/name
        if not f.exists() and fetch:
            u='https://pmc-oa-opendata.s3.amazonaws.com/'+loc+'/'+name
            with urllib.request.urlopen(u,timeout=120) as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==sha
            f.write_bytes(data)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        books.append(f)
    w,v=books
    k0,k1=pd.read_excel(w,sheet_name=[0,1]).values()
    p=pd.read_excel(v,sheet_name=1)
    assert set(k0.loc[k0.gene_name.map(type)!=str,'gene_id'])=={'ENSMUSG00000020486'}
    # Skip the spreadsheet date. Do not guess a symbol in the main analysis.
    select=lambda tab,label:[g for g in tab.loc[tab.clusters_labeled==label,'gene_name'] if isinstance(g,str)]
    assert p.cluster.nunique()==1
    return {'A':select(k0,'MTJ-A'),'B':select(k0,'MTJ-B'),
            'repair':select(k1,'Fiber repair'),'dying':select(k1,'Dying fiber'),
            'P':list(p.gene),'human':HUMAN}


def extend(z,folder,groups):
    want=set(sum(groups.values(),[])+LOOK+DISPLAY)
    needed=sorted(want-set(z.columns))
    more=[]
    for i,arm,x,ann in matrices(folder):
        y,g,meta=qc(x,ann)
        assert np.array_equal(meta.umi.values,z.umi[z.i==i])
        unique=ann.gene.drop_duplicates(keep=False)
        valid=set(unique)
        use=[j for j in needed if j in valid]
        ix=pd.Series(g.index,index=g)
        found=[j for j in use if j in ix]
        v=pd.DataFrame(y[ix.loc[found].values].T.toarray(),columns=found,dtype=np.int32)
        more.append(v.reindex(columns=use,fill_value=0))
    m=pd.concat(more,ignore_index=True)
    assert not m.isna().any().any()
    return pd.concat([z,m],axis=1)


def scorepanels(z,groups,reserved,out):
    # The per-mouse reference is all structural nuclei passing the main rule.
    # Leave every target, marker and structural gate gene out of panel scores.
    scores={};keep={};stat=[]
    inside=eligible(z)&z.struct
    for key,panel in groups.items():
        genes=sorted(set(panel)&set(z.columns)-reserved)
        stable=[g for g in genes if (z.loc[inside,g]>0).sum()>=25]
        stat.append(dict(name=key,unique=len(set(panel)),present=len(genes),stable=len(stable),
                         observed=' '.join(stable),missing=' '.join(sorted(set(panel)-set(z.columns)))))
        if not stable:continue
        keep[key]=stable
        x=np.log1p(z[stable].div(z.umi,axis=0)*10000)
        mu=x[inside].groupby(z.i).mean().reindex(z.i).set_axis(z.index)
        sd=x[inside].groupby(z.i).std(ddof=0).reindex(z.i).set_axis(z.index).clip(lower=.2)
        scores[key]=(x-mu).div(sd).clip(lower=-4,upper=4).mean(axis=1)
    s=pd.DataFrame(stat)
    s.drop(columns='observed').to_csv(out/'coverage.csv',index=False)
    print(s[['name','unique','present','stable']].to_string(index=False))
    return pd.DataFrame(scores),keep


def match(z,target,ref,remove):
    cols=z[remove]
    u=z.umi.values-cols.sum(axis=1).to_numpy()
    g=z.genes.values-cols.gt(0).sum(axis=1).to_numpy()
    h=z.mito.values
    assert min(u)>0 and min(g)>0
    v=np.c_[np.log2(u)/.5,np.log2(g)/.35,np.arcsinh(h/u/.01)]
    keys=np.flatnonzero(target);cand=np.flatnonzero(ref)
    dist,ordr=cKDTree(v[cand]).query(v[keys],k=1)
    a=keys[dist<=1.0];b=cand[ordr[dist<=1.0]]
    assert (z.i.values[a]==z.i.values[b]).all()
    return a,b,dict(eligible=len(keys),matched=len(a),used=len(np.unique(b)),pool=len(cand),
        log2_umi=np.log2(u[a]/u[b]).mean() if len(a) else np.nan,
        log2_genes=np.log2(g[a]/g[b]).mean() if len(a) else np.nan)


def spatial(z,groups,reserved,main,alt,g,out):
    scores,keep=scorepanels(z,groups,reserved,out)
    upper(z,scores,main,alt,out)
    remove=sorted(set(sum(keep.values(),[])+['Col22a1']))
    ref=eligible(z)&z.struct
    calls=[];rows=[]
    for method,labels in [('mean',main),('binary',alt),('graph',g.graph)]:
        for i in range(6):
            ix=ref&z.i.eq(i)
            assigned=labels.eq('MTJ')
            positive=z.Col22a1.gt(0)
            ordinary=ix&labels.isin(clusters.myo-{'MTJ','NMJ'})
            for pos in [True,False]:
                subset=z.i.eq(i)&assigned&positive.eq(pos)&eligible(z)
                s=z[subset]
                if len(s):
                    ds=s[DISPLAY]
                    t=pd.DataFrame(dict(umis=ds.sum(),detected=ds.gt(0).sum())).rename_axis('gene').reset_index()
                    calls.append(t.assign(method=method,i=i,positive=pos,n=len(s),total=s.umi.sum(),
                                         med=s.umi.median(),also_graph=g.graph[subset].eq('MTJ').sum(),
                                         graph_Q=g.graph[subset].eq('113Q-myo').sum()))
            for desc,x,y in [('negative_vs_other',ix&assigned&~positive,ordinary),
                             ('positive_vs_other',ix&assigned&positive,ordinary),
                             ('positive_vs_negative',ix&assigned&positive,ix&assigned&~positive)]:
                if not x.any() or not y.any():continue
                a,b,quality=match(z,x,y,remove)
                if len(a)==0:continue
                for key,genes in keep.items():
                    sa=scores[key].to_numpy()[a];sb=scores[key].to_numpy()[b]
                    dena=z.umi.values[a].sum();denb=z.umi.values[b].sum()
                    ca=z[genes].values[a].sum(axis=0)*1e6/dena
                    cb=z[genes].values[b].sum(axis=0)*1e6/denb
                    rows.append(dict(method=method,i=i,contrast=desc,panel=key,A=sa.mean(),B=sb.mean(),
                                     effect=(sa-sb).mean(),median=np.median(sa-sb),wins=(sa>sb).mean(),
                                     higher=(ca>cb).sum(),lower=(ca<cb).sum(),n_genes=len(genes),**quality))
    pd.concat(calls,ignore_index=True).to_csv(out/'mtj_markers.csv',index=False,float_format='%.9g')
    r=pd.DataFrame(rows)
    r.to_csv(out/'mtj_panels.csv',index=False,float_format='%.9g')
    return r


def run(folder,cache,out,fetch):
    z,lists,d,act=read(folder,cache,out)
    q,b,c,main,alt,marks=classify(z,lists,act,out)
    groups=panels(folder,fetch)
    reserved=set(z.columns)
    z=extend(z,folder,groups)
    # Keep the original pilot graph definition fixed. The human markers
    # were identified later. Three may enter this sensitivity analysis.
    banned=reserved|set(sum([v for k,v in groups.items() if k!='human'],[]))|(set(LOOK)&set(z.columns))
    pcs=components(folder,z,banned)
    g=graph_summary(pcs,z,main,act,out)
    differences(z,main,alt,d,out)
    together(z,main,alt,g.graph,out)
    standardized(z,main,alt,out)
    spatial(z,groups,reserved,main,alt,g,out)


if __name__=='__main__':
    with threadpool_limits(limits=1):
        run(*map(Path,sys.argv[1:4]),'--fetch' in sys.argv)
