"""R03c. Can a scrambled item pairing fit any common retention?"""
import sys
from test import windows,data,ratios,save,ROOT


def search(u,v,q2,tol,sign):
    # Sweep all angular intervals. Maintain the graph of allowed pairs.
    edges=[]
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            for l,r in windows(x,sign*y,q2,tol):
                edges.append((l,0,i,j))
                edges.append((r,1,i,j))
    edges.sort() # start before end at a tie
    n=len(u)
    alive=[0]*n
    column=[0]*n
    solutions=set()
    tested=0
    covered=0
    with_match=0
    def match(visit,mask,key):
        if not visit:
            solutions.add(key)
            return True
        i=min(visit,key=lambda k:(mask&alive[k]).bit_count())
        cand=mask&alive[i]
        found=False
        while cand:
            option=cand&-cand
            if match(visit-{i},mask-option,key+((option.bit_length()-1)<<(4*i))):
                found=True
            cand-=option
        return found
    for t,end,i,j in edges:
        if end:
            assert alive[i]&(1<<j)
            alive[i]-=1<<j
            column[j]-=1
        else:
            assert not (alive[i]&(1<<j))
            alive[i]+=1<<j
            column[j]+=1
            tested+=1
            if all(alive) and all(column):
                covered+=1
                if match(set(range(n)),(1<<n)-1,0):with_match+=1
    correct=sum(i<<(4*i) for i in range(n))
    return dict(tolerance=tol,orientation=sign,intervals=tested,
            full_coverage=covered,successful_starts=with_match,
            distinct_permutations=len(solutions),includes_correct_pairing=int(correct in solutions))


if __name__=="__main__":
    u,v=data(sys.argv[1])
    q=ratios()
    rows=[]
    for tol in [2.1e-8,1e-7,1e-6,1e-5]:
        for s in [1,-1]:
            r=search(u,v,q,tol,s)
            print(*r.values(),flush=True)
            rows.append(r)
    save(rows,ROOT/"pairings.csv")
