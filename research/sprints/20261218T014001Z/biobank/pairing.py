"""G01, G02, G04. Read public summary workbooks directly. Python 3.10+, openpyxl."""
from pathlib import Path
import math, csv, io, sys, zipfile, re, hashlib
from openpyxl import load_workbook

SRC='https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip'
SHA='abf711dab77428e2c640983035a89c58c2fa022dcf77f69aa6937bf6b220848b'

def write(folder,name,data):
    with (folder/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader()
        for row in data:w.writerow({k:('%.11g'%v if type(v)==float else v) for k,v in row.items()})

def count(s):
    return int(re.search(r'\(([\d,]+)\)',s)[1].replace(',',''))

def logzero(n,h):
    # Sequentially mark h of 2n slots. Given no pair yet, i slots would complete a pair.
    return math.fsum(math.log1p(-i/(2*n-i)) for i in range(h))

def mom(n,h):return h*(h-1)/(4*n-2)

def pmf(n,h,d):
    # coefficient for d doublets, h-2d singletons, n-h+d negatives
    p=math.exp(logzero(n,h))
    for i in range(d):p*=((h-2*i)*(h-2*i-1))/(4*(i+1)*(n-h+i+1))
    return p

def lz_parent(n,h,z):
    # z of one parent of origin, h-z of the other, independent uniform subsets
    return math.fsum(math.log1p(-(h-z)/(n-i)) for i in range(z))

def largest_ok(fun,hi):
    lo=0
    while lo<hi:
        m=(lo+hi+1)//2
        if fun(m)>=math.log(.05):lo=m
        else:hi=m-1
    return lo

def check():
    # independent enumeration of the distribution in small examples
    import itertools
    for n in range(2,9):
        for h in range(n+1):
            bins=[0]*(h//2+1)
            for marked in itertools.combinations(range(2*n),h):
                bins[h-len({i//2 for i in marked})]+=1
            assert all(abs(c/sum(bins)-pmf(n,h,d))<1e-12 for d,c in enumerate(bins))
            assert abs(sum(d*c for d,c in enumerate(bins))/sum(bins)-mom(n,h))<1e-12
            for z in range(h//2+1):
                assert abs(math.exp(lz_parent(n,h,z))-math.comb(n-z,h-z)/math.comb(n,h-z))<1e-12

def main(src,dest):
    check()
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    z=zipfile.ZipFile(src)
    def book(i):
        return load_workbook(io.BytesIO(z.read(f'Supplementary_Table_{i}.xlsx')),read_only=True,data_only=True)
    def table(i):return {a:r for a,r in enumerate(book(i).active.values,1)}
    s1,s2,s3,s4,s11=[table(i) for i in [1,2,3,4,11]]
    dest.mkdir(exist_ok=True,parents=True)
    assert s1[4][0]=='AR' and s2[4][0]=='AR' and s11[5][0]=='AR'
    total,matched=s11[5][2],s11[5][3]
    ukb=[]
    for w in book(12):
        hits=[(j,r) for j,r in enumerate(w.values,1) if j<10 and r[0]=='UKB']
        assert len(hits)==1
        j,r=hits[0]
        ukb.append(dict(sheet=w.title,row=j,samples=r[1],count=count(r[3])))
    write(dest,'ukb',ukb)
    margin=sum(v['count'] for v in ukb)
    tempting=margin-(s11[5][1]-matched)-count(s1[4][13])
    assert margin==5836 and tempting==962
    print('G01 nominal subtraction only',tempting,'WGS denominator gap',total-s1[4][7])
    # These comparisons assume common thresholds and comparable sample definitions.
    for x in [s3,s4]:
        print('Ancestry rows',sum(map(int,x[5][1:6])),sum(x[5][8:13]),sum(x[6][8:13]))
    pairs=[]
    for a,source in enumerate(['WES','WGS']):
        for j,th in enumerate([38,36]):
            n=s2[4+a][5]; men=s2[6+a][5]; miss=s1[4][6+a]-n-men
            t=count(s1[4][12+a-2*j]); male=s2[6+a][7-j]; d=s2[4+a][7-j]
            # S1 counts each person no more than once, either with or without S2 doublets.
            low=t-male-miss+d; high=t+2*d
            for scenario,h in [('inclusive_min',low),('exclusive_max',high)]:
                p0=math.exp(logzero(n,h))
                pge=1-math.fsum(pmf(n,h,i) for i in range(d)) if d else 1.
                pairs.append(dict(source=source,threshold=th,scenario=scenario,women=n,men=men,
                    sex_gap=miss,S1=t,S2_male=male,S2_female=d,H=h,E_double=mom(n,h),P_zero=p0,
                    P_at_least_observed=pge,max_H_zero_at_05=largest_ok(lambda k:logzero(n,k),20000),
                    max_smaller_parent_zero_at_05=largest_ok(lambda k:lz_parent(n,h,k),h//2)))
    write(dest,'pairing',pairs)
    levels=[]
    for i in [4,8,10,12,14,16,18]:
        k=s2[i][0]; j=i+(k=='AR')
        f=s2[j][5]; m=s2[j+1 if k!='AR' else j+2][5]
        s1n=next(r[7] for r in s1.values() if r[0]==k)
        levels.append(dict(locus=k,S1=s1n,female=f,male=m,S2_sum=f+m,S1_minus_S2=s1n-f-m,
                           U_min_missing_male=s2[13][5]-m,U_min_missing_female=s2[12][5]-f))
    write(dest,'genome_qc',levels)
    assert levels[0]['U_min_missing_male']==13435 and levels[0]['U_min_missing_female']==9
    assert total-s2[12][5]-s2[13][5]==1
    # FXN is autosomal. A comparison only, with the same denominator assumptions.
    n=s1[24][7]; s=count(s1[24][13]); d=s2[10][7]+s2[11][7]
    assert s1[24][0]=='FXN' and n==s2[10][5]+s2[11][5]
    print('FXN at 66',n,s,d,[mom(n,s+x*d) for x in (1,2)])
    assert count(s1[18][10])+count(s1[18][12])>s1[18][6]
    print('ATXN1 S1 K18 + M18 > G18',count(s1[18][10])+count(s1[18][12]),s1[18][6])
    return pairs
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
