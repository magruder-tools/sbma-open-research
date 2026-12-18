"""L04/L04b. Distribution-free deletion sensitivities from group summaries only.
Run with Python 3.12, scipy, numpy, pandas, openpyxl. See README.
"""
import hashlib
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t, false_discovery_control
from scipy.optimize import minimize_scalar

N=15
DF=2*(N-1)

def constants(i,j):
    # Influence norm A in units of the original standard error.
    A2=(N-1)*(i/(N-i)+j/(N-j))
    B=DF/(DF-i-j)*N/2*(1/(N-i)+1/(N-j))
    return A2,B

def check(i,j,stat):
    a2,b=constants(i,j)
    # Independent calculation as the norm of a signed change in group weights.
    w=np.repeat([1/(N-i),0.,-1/(N-j),0.],[N-i,i,N-j,j])
    base=np.repeat([1/N,-1/N],N)
    assert np.isclose(np.dot(w-base,w-base)*DF*N/2,a2)
    assert np.isclose(np.dot(w,w)*N/2*DF/(DF-i-j),b)
    if stat**2>a2:
        # x is the fraction of the pooled residual norm devoted to the contrast.
        val=lambda x:(stat-x*np.sqrt(a2))/np.sqrt(b*(1-x*x))
        num=minimize_scalar(val,bounds=(0,1),method='bounded',options={'xatol':1e-13})
        assert abs(num.fun-np.sqrt((stat**2-a2)/b))<2e-8

def load(file):
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest()=='d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703'
    x=pd.read_excel(file,sheet_name='Fig2 B.D+Fig3',header=1)
    x['row']=x.index+3
    # Same 2,925 proteins as P05. The 14 lab t/P pairs use different df.
    n=x[x.Study.eq('NIH') & (abs(2*t.sf(abs(x.t),DF)-x.P)<1e-13)].copy()
    u=x[x.Study.eq('UCL')].set_index('Protein')
    assert len(n)==2925 and n.Protein.is_unique
    n['selected']=(n.padj<.05)&(n.AboveLOD>50)&(n.Protein.map(u.padj)<.05)&(n.Protein.map(u.AboveLOD)>50)&(n.t*n.Protein.map(u.t)>0)
    assert n.selected.sum()==40 and abs(n.Log2FoldChange/n.se-n.t).max()<1e-12
    return n.reset_index(drop=True)

def run(file,out):
    x=load(file)
    out.mkdir(exist_ok=True,parents=True)
    selected=x.selected.to_numpy()
    abs_t=x.t.abs().to_numpy()
    focus=x.index[x.Protein=='EDA2R'][0]
    rows=[]; panel=[]; table=[]
    for k in range(15):
        # Either arm can lose any selected subset. Test all allocations for each total k.
        const=np.array([constants(i,k-i) for i in range(k+1)])
        a2,b=const.max(axis=0)
        assert np.allclose([a2,b],constants(k,0))
        denom=np.sqrt(a2)
        margin=(abs_t-denom)*x.se.to_numpy()
        tmin=np.sqrt(np.maximum((abs_t**2-a2)/b,0))
        for i in range(k+1):
            check(i,k-i,abs_t[focus])
            ai,bi=constants(i,k-i)
            assert np.all(tmin<=np.sqrt(np.maximum((abs_t**2-ai)/bi,0))+1e-10)
        pmax=2*t.sf(tmin,DF-k)
        qmax=false_discovery_control(pmax)
        if k==0:
            assert np.max(abs(qmax-x.padj))<1e-10
        for h in np.nonzero(selected)[0]:
            panel.append(dict(protein=x.Protein[h],row=x.row[h],deleted_total=k,
                original_difference=x.Log2FoldChange[h],t=x.t[h],min_oriented_difference=margin[h],
                guaranteed_abs_t=tmin[h],p_upper=pmax[h],BH_upper=qmax[h]))
        rows.append(dict(deleted_total=k,SE_multiplier=denom,EDA2R_min_difference=margin[focus],
            EDA2R_t_lower=tmin[focus],EDA2R_p_upper=pmax[focus],EDA2R_BH_upper=qmax[focus],
            selected_same_direction=sum(selected&(margin>0)),selected_nominal=sum(selected&(pmax<.05)),
            selected_BH=sum(selected&(qmax<.05)),all_BH=sum(qmax<.05)))
    for i in range(15):
        for j in range(i+1):
            if i+j>=DF: continue  # one per arm leaves zero residual degrees of freedom
            a2,b=constants(i,j)
            tm=np.sqrt(max((abs_t[focus]**2-a2)/b,0))
            table.append(dict(larger_deletion=i,smaller_deletion=j,
                EDA2R_min_difference=(abs_t[focus]-np.sqrt(a2))*x.se[focus],min_abs_t=tm,
                nominal_p_upper=2*t.sf(tm,DF-i-j)))
    for label,vals in [('limits',rows),('panel',panel),('splits',table)]:
        pd.DataFrame(vals).to_csv(out/(label+'.csv'),index=False,float_format='%.10g')
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).parent/'results')
