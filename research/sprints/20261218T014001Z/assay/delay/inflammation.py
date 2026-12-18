"""R18d. Published model parameters from a distinct, small Olink study."""
from delay import *
import math


def effect(model,a,b,h):
    x=float(a)*(h-1)
    if model=='Linear':return x
    if model=='Exponential':return float(b)*math.expm1(x)
    assert model=='Gompertz'
    return float(b)*math.exp(-math.log(float(b))*math.exp(-x))-1


def model(d,which):
    table=read(d,'delay2.xlsx',1)[4:76]
    entries=[]
    for j,row in enumerate(table,5):
        ix=3 if which=='healthy'else 6
        args=row[ix:ix+3]
        entries.append(dict(name=row[1].replace('*',''),i=j,low='*'in row[1],model=row[ix],
                         **{'h'+str(h):effect(*args,h)for h in [4,6,18,24]}))
    return pd.DataFrame(entries)


def check(t,d):
    rows=[]
    coverage=[]
    for w in ['healthy','MS']:
        m=model(d,w)
        for rule in ['exact','norm']:
            v=match(t,m,rule)
            if w=='healthy'and rule=='norm':coverage=v[['name','external','i','nih','ucl','low','model']].copy()
            for lab,u in [('all',v),('linear',v[v.model=='Linear']),('higher_call',v[~v.low])]:
                for h in [4,6,18,24]:
                    r=report(u,w+'_'+lab,'h'+str(h),rule)
                    rows.append({k:r.get(k)for k in ['method','group','term','n','positive','median','both','larger',
                        'gap','rank0_gap','rank0_NIH','rank0_UCL','rank0_cells','rank0_AZ','rank3_gap']})
    save('inflammation',rows)
    save('coverage',coverage)
    g=pd.DataFrame(rows)
    print(g[(g.term=='h18')][['method','group','n','rank0_gap','rank0_NIH','rank0_UCL','rank0_cells']].round(3).to_string(index=False))


if __name__=='__main__':check(background(*sys.argv[1:3]),sys.argv[3])
