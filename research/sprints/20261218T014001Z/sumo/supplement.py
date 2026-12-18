"""H10d. Audit JCI73214sd Table 3 pp.15-22 against GSE60691. Local source PDFs only."""
from check import *
from itertools import permutations
import pymupdf
def table(root):
    p=root/'suppc.pdf'
    assert md5less(p)=='85d3d9b9b2e3e3d87e90a5f0dd83bf17cfa32e8f33b181c1fc28aaf9de874923'
    d=pymupdf.open(p)
    z=[]
    for page in range(14,22):
        a=' '.join(d[page].get_text().replace('-\xad‐','-').split())
        if page==14:a=a[a.index('Odc1'):]
        pat=re.compile(r'(\S+) (\d+) '+r'(-?\d+\.\d+) '*6+r'((?:113Q(?:_KRKR)? only|shared) \((?:up|down|113Q down, 113Q_KRKR up|113Q up, 113Q_KRKR down)\)?)')
        gap=pat.sub('',a).strip()
        assert not gap,(page+1,gap[:120])
        for nm,g,d1,p1,q1,d2,p2,q2,cat in pat.findall(a):
            z.append(dict(symbol=nm,page=page+1,id=g,d=float(d1),k=float(d2),q_d=float(q1),q_k=float(q2),p_d=float(p1),p_k=float(p2),category=cat.split()[0]))
    docs=pd.DataFrame(z).set_index('symbol')
    assert docs.index.is_unique
    return docs
def data(root):
    a=[];m=[]
    for f in FILES:
        d=pd.read_csv(root/f,sep='\t',index_col=0)
        d=d[~d.index.duplicated(keep=False)]
        g=d.sample_1.iloc[0];h=d.sample_2.iloc[0]
        a.append(d[['FPKM_value_1','FPKM_value_2','status','q_value','log2_fold_change']].rename(columns={'FPKM_value_1':g,'FPKM_value_2':h,'status':'status_'+g,'q_value':'q_'+g,'log2_fold_change':'lfc_'+g}))
        m.append(d.filter(regex='^FPKM_(WT|MUT|ASO|KRKR)_'))
    return (pd.concat(a,axis=1,join='inner'),pd.concat(m,axis=1,join='inner'))
def compare(a,b):
    f=pd.DataFrame(dict(a=a,b=b)).replace([np.inf,-np.inf],np.nan).dropna()
    x,y=f.a,f.b
    diff=y-x
    return dict(n=len(f),corr=x.corr(y),rank=x.corr(y,method='spearman'),median_diff=diff.median(),mad=diff.abs().median(),
        q90=diff.abs().quantile(.90),within01=(diff.abs()<=.01).sum(),within05=(diff.abs()<=.05).sum(),within1=(diff.abs()<=.1).sum(),same=(x*y>0).sum())
def run(root,out):
    st=table(root);a,m=data(root)
    print(len(st),len(st.index.intersection(a.index)),len(a))
    print('unmatched',st.index.difference(a.index).to_list()[:12])
    print(st.groupby('category').size(), 'reversed',sum(st.k*st.d<0))
    print('flag and threshold checks')
    for x in ['d','k']:
        v=st[x].abs()
        expect=st.category.isin(['shared','113Q'if x=='d'else '113Q_KRKR'])
        status=st['q_'+x]<.05
        included=(v+.005>=np.log2(1.5)) & status
        certain=(v-.005>=np.log2(1.5)) & status
        print(x,expect.sum(),included.sum(),certain.sum(),'missing',st.index[expect&~included].tolist()[:12],'extra',st.index[~expect&certain].tolist()[:12])
    a=a.reindex(st.index)
    print('HIDATA',a.index[(a.status_ASO=='HIDATA')|(a.status_KRKR=='HIDATA')].to_list())
    results=[]
    for status in ['noHigh','bothOK']:
        ok=((a.status_ASO!='HIDATA')&(a.status_KRKR!='HIDATA')) if status=='noHigh'else ((a.status_ASO=='OK')&(a.status_KRKR=='OK'))
        for i,j in permutations(['WT','MUT','ASO','KRKR'],2):
            y=np.log2(a.loc[ok,i].replace(0,np.nan)/a.loc[ok,j].replace(0,np.nan))
            for target,x in [('113Q',st.d),('113Q_KRKR',st.k),('increment',st.k-st.d)]:
                results.append(dict(filter=status,contrast=i+'-'+j,target=target,**compare(x,y)))
    r=pd.DataFrame(results)
    r.to_csv(out/'table3.csv',index=False)
    print(r[r['filter']=='noHigh'].sort_values('mad').groupby('target').head(2).round(5).to_string(index=False))
    a=a[~((a.status_ASO=='HIDATA')|(a.status_KRKR=='HIDATA'))].dropna()
    pred=st.loc[a.index,'k']-st.loc[a.index,'d']
    print('direct increments',compare(pred,-a.lfc_KRKR))
    print('compare both changes across runs',compare(-a.lfc_KRKR,-a.lfc_ASO))
    print('KRKR alone median',st.loc[st.category=='113Q_KRKR','k'].median())
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
