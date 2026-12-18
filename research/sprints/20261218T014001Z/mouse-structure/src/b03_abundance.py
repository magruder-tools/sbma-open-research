"""B03. Quantify high-abundance feature influence on the untransformed CPM sensitivity."""
from b03_core import *
def gene_contributions(z,nw):
    n,w=nw
    mu=w@z
    # Cross products for the old mutant, old WT and treatment split by gene.
    diag=mu**2+(mu**2-w@(z**2))/(n[:,None]-1)
    gain=diag[M]-diag[T]-2*(mu[M]-mu[T])*mu[W]
    common=(mu[M]-mu[T])*(mu[W]-mu[V])
    return gain,common
def main(a):
    d,genes=readmeta(a);p=a.inputs/'b03'
    rows=[]
    for typ in sorted(d.type.unique()):
        f=p/(typ+'.npz')
        if not f.exists():continue
        q=np.load(f);g=q['groups'];nw=weight(g);depth=np.load(p/'per'/f.name)
        for tr,z in [('linear_CPM_cell',depth['linear']),('sqrt_cell',q['cell'].astype(float)),('detection500',depth['detection'])]:
            gain,com=gene_contributions(z,nw)
            mask=(z.sum(0)>0)
            assert np.allclose(gain[mask].mean(),summary(gram(z[:,mask]),nw)['G_U'])
            abundance=np.argsort(-z.mean(0))
            first=abundance[0]
            j=np.argmax(np.abs(gain))
            out=dict(cell=typ,transform=tr,highest_mean_gene=genes[first],maximum_absolute_contribution_gene=genes[j],
                 maximum_contribution_share_absolute=abs(gain[j])/np.abs(gain).sum(),
                 maximum_absolute_contribution_signed=gain[j]/mask.sum(),gain=gain[mask].mean(),
                 gain_without_highest=(gain[mask].sum()-gain[first])/(mask.sum()-1),
                 gain_without_Malat1=gain[mask&(genes!='Malat1')].mean(),
                 common_alignment=com[mask].mean())
            for n in [1,5,20]:
                yes=mask.copy();yes[abundance[:n]]=False
                out['gain_omit_top'+str(n)]=gain[yes].mean()
                out['common_omit_top'+str(n)]=com[yes].mean()
                if tr=='linear_CPM_cell':
                    # Reclose each animal's mean composition after removal, not each individual nucleus.
                    alt=normalize(z[:,yes]);s=summary(gram(alt),nw)
                    out['gain_reclose_top'+str(n)]=s['G_U']
                    out['common_reclose_top'+str(n)]=gene_contributions(alt,nw)[1].mean()
            rows.append(out)
    write(a,'B03_abundance',rows)
if __name__=='__main__':main(args())
