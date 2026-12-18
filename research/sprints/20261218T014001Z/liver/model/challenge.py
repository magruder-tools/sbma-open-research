"""R08b. Attainable counterexamples under relaxed overlap. Aggregate checks."""
from omitted import *
from scipy.optimize import brentq


def main(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==FILENAMES[0]
    img=read_pdf(path,5,(2261,1612))
    z,_=marks(img,'B',5,125,'erosion')
    limit=brentq(lambda u:scenario(z,1,2,2,(0.,u),None,None)-A,30,99)
    print('Upper endpoint on [0,b] at which the two-pixel proof ends',limit)
    # Use repeated, wholly hypothetical high values. No attempt to estimate
    # anyone's unreported measurements. Scan all possible exclusions in bulk.
    rows=[]
    for m in [1,2]:
        for x,y in itertools.product([35,40,44,60,70,80,90,100],[65,75,85,95,100]):
            vals=[]
            for ids in itertools.combinations(range(len(z)),m-1):
                obs=units(np.delete(z,ids,axis=0),'B')
                n=len(obs)
                S=(obs-obs.mean(axis=0)).T @ (obs-obs.mean(axis=0))
                change=np.array([x,y])-obs.mean(axis=0)
                T=S+m*n/(n+m)*np.outer(change,change)
                vals.append(T[0,1]/sqrt(T[0,0]*T[1,1]))
            rows.append(dict(common=14-m,added_liver=x,added_thigh=y,
                     possible_subsets=len(vals),maximum=max(vals),minimum=min(vals),
                     count_at_least_rgma=sum(v>=.803455 for v in vals)))
    with open(ROOT/'hypothetical.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    for m in [12,13]:
        print('shared',m,'at 44 liver')
        for r in rows:
            if r['common']==m and r['added_liver']==44:
                print(r['added_thigh'],r['maximum'],r['count_at_least_rgma'])
        print('max of grid',max(r['maximum'] for r in rows if r['common']==m))


if __name__=='__main__':
    main(sys.argv[1])
