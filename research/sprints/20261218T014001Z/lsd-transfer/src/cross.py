from x8 import *
from state_inputs import all_cohorts
from state_axis import pairs
def score(st,pair,u,pos,neg):
    hi,lo=pair
    a,b=(st.x.index.intersection(u.symbol.loc[i]) for i in [pos,neg])
    if min(len(a)/len(pos),len(b)/len(neg))<.80:
        return dict(status='too_few',up=len(a),down=len(b))
    y=np.log2(st.x+.5)
    s=log_panel(y,a,b)
    d=s[st.group==hi].mean()-s[st.group==lo].mean()
    return dict(status='ok',up=len(a),down=len(b),delta=d,high_min=s[st.group==hi].min(),high_max=s[st.group==hi].max(),low_min=s[st.group==lo].min(),low_max=s[st.group==lo].max())
def panels(u):
    for n,f in [(100,1.3),(50,1.3),(200,1.3),(100,1.15),(100,1.6),(100,np.inf)]:
        yield f'top{n}_fc{f}',select(u,n,np.log2(f))
def cross(u,cohorts,out):
    rows=[]
    selected=list(panels(u))
    for st in cohorts:
        for hi,lo in pairs(st):
            for k,(a,b) in selected:
                d=score(st,(hi,lo),u,a,b)
                rows.append(dict(study=st.study,key=st.key,high=hi,low=lo,kind=st.kind,panel=k,**d))
    q=pd.DataFrame(rows)
    print(q[q.panel=='top100_fc1.3'][['study','key','high','low','up','down','delta']].round(3).to_string(index=False))
    q.to_csv(out/'external.csv',index=False,float_format='%.9g')
