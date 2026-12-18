"""B08e. Aggregate finite-population allocation checks on the UK survey.
Exact integer weights. No participant-level information or reconstructed records.
"""
import csv,itertools,math
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

def designs(n,hist):
    # Number of fallers with 0, 1, 2 or 3 completed reports. Capacity alone constrains outcomes.
    assert sum(hist)==n
    for empty in range(hist[0]+1):
        for single in range(n-empty+1):
            for double in range(n-empty-single+1):
                triple=n-empty-single-double
                a=(empty,single,double,triple)
                if slots(a)<3*n-12:continue
                if all(sum(a[j:])>=sum(hist[j:]) for j in range(4)):yield a
def slots(a):return sum(i*n for i,n in enumerate(a))
def choose(n,k):return math.comb(n,k) if 0<=k<=n else 0
@lru_cache(None)
def weights(a,k):
    # Polynomial product. x counts injuries and z counts people with no reported injury.
    state={(0,0):1}
    for d,n in enumerate(a):
        for _ in range(n):
            new=defaultdict(int)
            for (u,v),ways in state.items():
                for i in range(d+1):
                    if u+i<=k and v+(i==0)<=2:
                        new[u+i,v+(i==0)]+=ways*choose(d,i)
            state=new
    out=tuple(state.get((k,j),0) for j in range(3))
    assert sum(out)<=choose(slots(a),k)
    return out
def atmost(a,k,z):
    return Q(sum(weights(a,k)[:z+1]),choose(slots(a),k))
def strat(a,b,ka,kb,z):
    wa,wb=weights(a,ka),weights(b,kb)
    return Q(sum(wa[i]*wb[j] for i in range(z+1) for j in range(z-i+1)),
         choose(slots(a),ka)*choose(slots(b),kb))
def doublecheck(a,k):
    # Inclusion-exclusion using binomial moments of number of people with no injury.
    n=slots(a)
    v0=0;v1=0
    for q in itertools.product(*(range(j+1) for j in a)):
        r=sum(q)
        term=math.prod(choose(u,v) for u,v in zip(a,q))*choose(n-slots(q),k)
        v0+=(-1)**r*term
        v1+=(-1)**(r+1)*r*term
    assert (v0,v1)==weights(a,k)[:2]
def main():
    rows=[]
    hf=[0,17,22,3];hi=[1,10,2,0]
    assert sum(x*j for j,x in enumerate(hf))==70 and sum(x*j for j,x in enumerate(hi))==14
    for a,b in itertools.product(designs(42,hf),designs(13,hi)):
        t=tuple(x+y for x,y in zip(a,b))
        if slots(t)!=153:continue
        f,i=slots(a),slots(b)
        rows.append(dict(F_slots=f,I_slots=i,F_no_response=a[0],I_no_response=b[0],
          F_one=a[1],I_one=b[1],F_two=a[2],I_two=b[2],F_three=a[3],I_three=b[3],
          F_injury_share=70/f,I_injury_share=14/i,difference=70/f-14/i,
          expected_any=sum(t[d]*(1-choose(153-d,84)/choose(153,84)) for d in range(4)),
          pooled_ge54=atmost(t,84,1),stratified_ge54=strat(a,b,70,14,1),
          F_all=atmost(a,70,0),I_ge12=atmost(b,14,1),
          pooled_ge53=atmost(t,84,2),stratified_ge53=strat(a,b,70,14,2),
          pooled_ge53_removed=atmost(t,83,2),stratified_ge53_removed_F=strat(a,b,69,14,2),
          stratified_ge53_removed_I=strat(a,b,70,13,2)))
        doublecheck(t,84)
    def write(name,data):
        out=Path(__file__).resolve().parents[1]/'results'
        out.mkdir(exist_ok=True,parents=True)
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
            w.writeheader()
            for row in data:w.writerow({k:format(float(v),'.10g') if isinstance(v,(float,Q)) else v for k,v in row.items()})
    write('occupancy',rows)
    summary=[]
    for subset,which in [('all',rows),('each_answered',[x for x in rows if not x['I_no_response']]),
                          ('all_frequent_filled_three',[x for x in rows if x['F_slots']==126])]:
        for field in ['F_slots','I_slots']+list(rows[0])[10:]:
            v=[r[field] for r in which]
            summary.append(dict(subset=subset,designs=len(v),metric=field,lower=min(v),upper=max(v)))
    write('occupancy_bounds',summary)
    # 30.1 stable, 8.5 person, 19.6 aid, 21.6 independent, 6.5 controlled, 9.8 unclear, 3.9 recall.
    counts=[46,13,30,33,10,15,6]
    assert sum(counts)==153 and [round(j*100/153,1) for j in counts]==[30.1,8.5,19.6,21.6,6.5,9.8,3.9]
    support=[]
    for kind,n in [('grabbed_or_held',59),('grabbed_or_held_or_aid',89),('independent',33)]:
        for k in [1,2,3]:
            lower=max(0,math.ceil((n-(k-1)*51)/(4-k)))
            upper=min(51,n//k)
            support.append(dict(type=kind,events=n,at_least=k,min_people=lower,max_people=upper))
    write('support_bounds',support)
if __name__=='__main__':main()
