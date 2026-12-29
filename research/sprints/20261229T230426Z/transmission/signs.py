"""Split a rank association into the direction of a response and its size.
Use rank midpoints with ties, reporting the small normalization factor separately.
"""
from common import *
from external import scan,cal
from conditional import inputs_from_doc
from rank_bounds import length
from scipy.stats import rankdata,spearmanr
from PIL import Image
from io import BytesIO

def decompose(x,y):
    # x and y are the displayed order and the percentage lost.
    n=len(x)
    assert (x>0).all() and (y!=0).all()
    pos=y>0
    rank=rankdata(x)-(n+1)/2
    direction=n/2*rank[pos].sum()/length(n)
    parts=dict(n=n,n_loss=pos.sum(),n_rise=(~pos).sum(),direction=direction)
    for name,w in [('pct',y),('mv',x*y)]:
        s=rankdata(w)-(n+1)/2
        total=rank@s/length(n)
        pieces=[]
        for grp,mask in [('loss',pos),('rise',~pos)]:
            within=rank[mask]@(s[mask]-s[mask].mean())/length(n) if mask.sum() else 0.
            parts[name+'_within_'+grp]=within
            pieces.append(within)
        assert abs(direction+sum(pieces)-total)<1e-10
        parts[name+'_total']=total
        factor=length(n)/np.linalg.norm(rank)/np.linalg.norm(s)
        parts[name+'_tie_factor']=factor
        parts[name+'_rho']=total*factor
        assert abs(total*factor-spearmanr(x,w).statistic)<1e-12
    # For exact x or y ties the monotonic statement is about strict ranks.
    return parts

def robust(x,y,tol):
    ranks=rankdata(x)-(len(x)+1)/2
    definite=ranks[y>tol];ambig=ranks[abs(y)<=tol]
    # Fixed baseline midranks, any assignment of the near-zero response signs.
    low=definite.sum()+ambig[ambig<0].sum()
    high=definite.sum()+ambig[ambig>0].sum()
    return dict(tolerance_pp=tol,ambiguous=len(ambig),direction_min=low*len(x)/2/length(len(x)),
                direction_max=high*len(x)/2/length(len(x)))

def run(root,out):
    data=[];sens=[]
    def add(paper,muscle,reading,x,y):
        keys=dict(paper=paper,muscle=muscle,reading=reading)
        data.append({**keys,**decompose(x,y)})
        for tol in [.05,.2,.5,1,2]:
            sens.append({**keys,**robust(x,y,tol)})
    a,b=inputs_from_doc(root)
    add('Kim','Trap','visible',a,b)
    # Loss at the additional baseline is negative under the sign convention.
    # Its exact magnitude never enters these ranks.
    for j,v in enumerate(np.r_[a[0]/2,(a[1:]+a[:-1])/2,a[-1]+1]):
        add('Kim','Trap','rise_rank_'+str(j+1),np.r_[a,v],np.r_[b,-3.6])
    doc=article(root,5430284)
    for k,m in enumerate(['ADM','Trap']):
        im=np.array(Image.open(BytesIO(doc.extract_image((22,24)[k])['image'])).convert('L'))
        for cut in [78,95,115,140,160]:
            x,y=cal(k,scan(im,k,cut))
            add('Wang',m,cut,x,y)
    save(out,'rank_components',data);save(out,'sign_sensitivity',sens)
if __name__=='__main__':run(*inputs())
