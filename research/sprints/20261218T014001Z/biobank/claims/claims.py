"""G15. Exact arithmetic on public abstract rates and artificial aggregate counts only."""
from fractions import Fraction as Q
from math import ceil, comb
from pathlib import Path
import sys

U = 294
TOTAL = [51217803,51361911,51585058,51764822]
FEMALE = [25559742,25648624,25776777,25883574]
M = [x-y for x,y in zip(TOTAL,FEMALE)]
H = 100000
PLOW,PHIGH = Q(455,1000),Q(465,1000)
ILOW,IHIGH = Q(355,1000),Q(365,1000)
LLOW,LHIGH = Q(75,100),Q(85,100)


def interval(rate_low,rate_high,n):
    return ceil(rate_low*n/H),ceil(rate_high*n/H)-1


def comorbidity_hits(limit):
    # Exact integer check, percentages rounded to the nearest 0.1%.
    for n in range(1,limit+1):
        candidates=[]
        for t in (997,905,884):
            lo=ceil(Q((2*t-1)*n,2000))
            if lo*2000 >= (2*t+1)*n:
                break
            candidates.append(lo)
        if len(candidates)==3:
            yield n, candidates


def avg(n,m):
    return sum(Q(a*H,b) for a,b in zip(n,m,strict=True))/len(n)


def check(profile):
    # Key positions indicate calendar years 2016 to 2019 containing the code.
    assert all(len(k)==4 and '1' in k and set(k)<=set('01') and v>=0 for k,v in profile.items())
    assert sum(profile.values())==U
    n=[sum(v for k,v in profile.items() if k[i]=='1') for i in range(4)]
    first=[sum(v for k,v in profile.items() if k.index('1')==i) for i in range(4)]
    wash=[sum(v for k,v in profile.items() if k[i-2:i+1]=='001') for i in (2,3)]
    one=sum(v for k,v in profile.items() if k.count('1')==1)
    a,b,c=avg(n,M),avg(wash,M[2:]),Q(n[3]*H,M[3])
    assert PLOW<=a<PHIGH and ILOW<=b<IHIGH and LLOW<=c<LHIGH
    return n,first,wash,one,[a,b,c]


def strlist(values):
    return ','.join(str(i) for i in values)


def main():
    assert sorted(M)==M
    print('Men by subtraction',M)
    hits=list(comorbidity_hits(327))
    assert hits==[(294,[293,266,260]),(327,[326,296,289])]
    print('Denominators up to 327',hits)
    low,high=interval(LLOW,LHIGH,M[3])
    print('2019 total-population and male denominators',interval(LLOW,LHIGH,TOTAL[3]),(low,high))
    print('Minimum omitted in 2019 and maximum omitted',U-high,U-low)
    print('Four-year union per 100,000 using final male denominator',U*H/M[3])

    # n_2019 is constrained, and each earlier denominator lies in [M0,M2].
    pmax=lambda s: avg([s-low,low,0,0],[M[0],M[3],1,1])
    pmin=lambda s: avg([s-high,high,0,0],[M[2],M[3],1,1])
    smin=min(s for s in range(U,4*U+1) if pmax(s)>=PLOW)
    smax=max(s for s in range(U,4*U+1) if pmin(s)<PHIGH)
    print('Outer bounds on sum of four annual counts',smin,smax)
    print('Impossible average endpoints',float(pmax(smin-1)),float(pmin(smax+1)))
    one_min,one_max=2*U-smax,(4*U-smin)//3
    print('Bounds on one-year codes',one_min,one_max)
    assert (smin,smax,one_min,one_max)==(469,480,108,235)

    lower={'0001':107,'0011':81,'0100':1,'0101':31,'0110':34,'1010':40}
    upper={'0001':136,'0010':49,'1000':50,'1111':59}
    a={'1000':20,'1100':38,'1111':15,'0111':1,'0101':9,'0100':7,
       '0110':19,'0011':68,'0010':5,'0001':112}
    b=a.copy()
    for k,delta in [('1100',-38),('0001',-38),('1001',38),('0100',38)]:
        b[k]=b.get(k,0)+delta
    profiles=[('fewest_single',lower),('most_single',upper),('A',a),('B',b)]
    assert check(lower)[3]==one_min and check(upper)[3]==one_max
    assert all(check(a)[i]==check(b)[i] for i in (0,2,4))
    assert check(a)[1]==[73,36,73,112] and check(b)[1]==[73,74,73,74]
    assert all(check(r)[1][2:]==check(r)[2] for r in (lower,upper,a))
    fields=['example','annual_counts','first_codes','after_two_clear_years','one_year_only',
            'mean_annual','mean_late_after_clear','final_2019','pattern_count']
    lines=['\t'.join(fields)]
    for name,example in profiles:
        n,first,wash,one,rates=check(example)
        lines.append('\t'.join([name,strlist(n),strlist(first),strlist(wash),str(one),
                                *[f'{float(r):.8f}' for r in rates],
                                ','.join(k+'='+str(v) for k,v in sorted(example.items()) if v)]))
    output='\n'.join(lines)+'\n'
    path=Path(__file__).with_name('examples.tsv')
    if '--write' in sys.argv:
        path.write_text(output)
    else:
        assert path.read_text()==output

    q=sum(M[2:])/sum(M)
    for margin in (0,2,5):
        u,v=Q(100-margin,100),Q(100+margin,100)
        minimum=ceil(4*PLOW*min(M)*u/H)
        maximum=ceil(4*PHIGH*max(M)*v/H)-1
        late_min=ceil(2*ILOW*min(M[2:])*u/H)
        late_max=ceil(2*IHIGH*max(M[2:])*v/H)-1
        print('Crude outer bounds, denominator tolerance %',margin,
              'late',late_min,late_max,'one-year',2*U-maximum,(4*U-minimum)//3)
        if margin==0:
            tail=sum(comb(U,i)*q**i*(1-q)**(U-i) for i in range(late_min,U+1))
            print('Hypothetical independent timing, q and upper tail',q,tail)


if __name__=='__main__':
    main()
