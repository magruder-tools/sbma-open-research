"""Reconstruct only comparisons and group-level diagnostics."""
from supplement import *
def run(root,out):
    a,m=data(root)
    st=table(root)
    z=a.loc[st.index]
    v=(z.status_ASO!='HIDATA')&(z.status_KRKR!='HIDATA')
    z=z[v]
    s=st[v]
    rows=[]
    for x,target in [('MUT','d'),('KRKR','k')]:
        ratio=np.log2(z[x]/z.WT)
        residual=ratio-s[target]
        rows.append(dict(group=x,n=len(z),correlation=ratio.corr(s[target]),average=residual.mean(),median=residual.median(),
            minimum=residual.min(),maximum=residual.max(),maximum_error_around_common_shift=abs(residual-.508).max()))
    pd.DataFrame(rows).to_csv(out/'offset.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    selected='Gapdh Cox7c Tpt1 Pgk1 Rps29 Eda2r Sln Uchl1 Chrna1 Pln Trim63 Fbxo32 Ar'.split()
    t=a.loc[selected]
    f=t[['WT','MUT','ASO','KRKR','status_ASO','status_KRKR']].copy()
    f['KRKR_over_MUT_log2']=-t.lfc_KRKR
    f['ASO_over_WT_log2']=-t.lfc_ASO
    f.to_csv(out/'selected.csv')
    print('direct sign agreement',np.sum(z.lfc_KRKR*z.lfc_ASO>0),len(z))
    print('shared changes of direction',sum((st.category=='shared')&(st.d*st.k<0)))
    print('high',[(col,sum(a[col]=='HIDATA'))for col in ['status_ASO','status_KRKR']])
    print('rank correlation',z.lfc_KRKR.corr(z.lfc_ASO,method='spearman'))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
