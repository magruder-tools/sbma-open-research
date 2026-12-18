"""B01a. Deterministic bounds. No function values or survivor assignments are used."""
from common import args, src_table, write

def main(a):
    w=src_table(a)['Fig. 3D'].iloc[2:,:5].copy()
    w.columns=['mouse','week','WT','vehicle','treated']
    assert (w[['WT','vehicle','treated']].count(axis=1)==1).all()
    def obs(g):
        return [(x,int(y)) for x,y in zip(w.week,w[g]) if y==y]
    x=obs('treated'); y=obs('vehicle')
    assert len(x)==15 and len(y)==11
    assert all((s==0 and t==52) or (s==1 and 26<t<52) for t,s in x+y)
    res=[]
    for label in ('tie_deaths','order_deaths','one_more_vehicle_survivor','one_fewer_treated_survivor'):
        # The final two rows are sensitivity scenarios, with deaths tied.
        tx,vy=x.copy(),y.copy()
        if label=='one_more_vehicle_survivor':
            vy[vy.index(min(vy))]=(52,0)
        if label=='one_fewer_treated_survivor':
            tx[tx.index(max(tx))]=(51,1)
        known=0; unresolved=0
        for t,td in tx:
            for v,vd in vy:
                if not td and not vd:
                    unresolved+=1
                elif td and vd and label!='order_deaths':
                    known+=.5
                else:
                    known+=(t>v)+.5*(t==v)
        n=len(tx)*len(vy)
        res.append(dict(rule=label,pairs=n,known_win_equivalents=known,
                        joint_survivors=unresolved,low=known/n,high=(known+unresolved)/n))
    assert [r['known_win_equivalents'] for r in res]==[87,85,72.5,84]
    assert [r['joint_survivors'] for r in res]==[70,70,84,65]
    write(a,'B01a_survival_first',res)
if __name__=='__main__':
    main(args())
