"""P65g,i. Compare independent age groups. Require every library before analysis."""
from score import *
import timepoints,replicate

def run(root,p,out,stage):
    if stage=='earlier':
        md=timepoints.early(root,False)
        ages=['5w','26w'];N=1000000;mutant='AR113Q'
    elif stage=='second':
        md=replicate.study2(root/"testpath")
        ages=['1m','2m'];N=2000000;mutant='AR100Q'
    else:
        assert stage=='later'
        md=study(root,False)
        N=3000000;ages=[''];mutant='AR113Q'
    widths=[12,16,20,24]
    a=automaton(root,widths)
    refs=None if stage=='later'else json.loads((HERE/(stage+'.json')).read_text())
    data={}
    for arm,i,row in md:
        r=row['run_accession']
        h,stat,hits,n=json.loads((p/(r+'.info.json')).read_text())
        assert n==N and (refs is None or h==refs[r])
        skip=1000000 if stage=='later'else 0
        data.setdefault(arm,[]).append(sample(r,p,a,skip,n-skip))
    gr=[];cm=[]
    raw='S J23 J21 union both conflict distal prox common U Ualt Udel C0 C1 C2 coding down'.split()
    for k,Q,part in product(widths,[0,20],['whole','early','late','unique']):
        x=[k,Q,part]
        tables={}
        for arm,cc in data.items():
            rows=[{name:f[k,Q,part,name] for name in raw}for f in cc]
            y=pd.DataFrame([{**v,**values(v)} for v in rows])
            tables[arm]=y
            for name,u in y.items():gr.append([*x,arm,name,u.count(),u.mean(),u.median() if u.count() else np.nan,u.min(),u.max(),u.sum() if u.count() else np.nan])
        contrasts=[(age+'_'+mutant,age+'_WT')for age in ages]if stage!='later'else [('AR113Q','WT'),('ASO','AR113Q'),('ASO','WT')]
        for u,v in contrasts:
            for name in y:
                l=tables[u][name].values;r=tables[v][name].values
                if np.isfinite(np.r_[l,r]).all():cm.append([*x,u,v,name,*compare(l,r)])
    out.mkdir(exist_ok=True,parents=True)
    for label,vals,cols in [('groups',gr,'group measure n mean median min max sum'),('diff',cm,'test reference measure delta omitMin omitMax bothMin bothMax positive equal permTail possible')]:
        tab=pd.DataFrame(vals,columns=('flank minQ subset '+cols).split())
        tab.to_csv(out/(stage+'-'+label+'.csv'),index=False)
        print(tab[(tab.flank==16)&(tab.minQ==0)&(tab.subset=='whole')&(tab.measure=='mean')].round(6).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:4]),sys.argv[4])
