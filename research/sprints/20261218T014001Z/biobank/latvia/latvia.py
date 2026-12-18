"""Latvian publication checks. Only aggregate counts. Uses the standard library."""
import math
from pathlib import Path
import sys

# Eurostat demo_pjan, sex M, age TOTAL, geography LV, 1 January 2020 to 2025.
male = [880956,875225,869057,877212,870795,862924]
total_2020 = 1907675
printed_2025 = 860422
# Midyear proxies as averages of consecutive 1 January counts.
person_years = [(u+v)/2 for u,v in zip(male,male[1:])]


def cdf(k,mean):
    return math.exp(-mean)*sum(mean**i/math.factorial(i) for i in range(k+1))


def invert(k,prob):
    lo,hi = 0.,100.
    assert cdf(k,lo)>prob>cdf(k,hi)
    for _ in range(80):
        mid=(lo+hi)/2
        if cdf(k,mid)>prob:
            lo=mid
        else:
            hi=mid
    assert abs(cdf(k,lo)-prob)<1e-12
    return lo


def interval(k,D):
    scale=100000/D
    exact=(invert(k-1,.975),invert(k,.025))
    normal=(max(0,k-1.96*math.sqrt(k)),k+1.96*math.sqrt(k))
    return [scale*y for y in (k,*exact,*normal)]


def main():
    # 5*10000/D in [0.0515,0.0525) or [0.052,0.053).
    nearest = (500000000//525+1,500000000//515)
    truncated = (50000000//53+1,50000000//52)
    print('Male denominator, nearest',nearest,'truncated',truncated)
    assert nearest==(952381,970873) and truncated==(943397,961538)
    assert max(male)<min(nearest[0],truncated[0])
    assert nearest[0]<total_2020/2<nearest[1]
    rows=[
        ('half_total',5,total_2020/2),
        ('Jan2020_men',5,male[0]),
        ('Jan2021_men',5,male[1]),
        ('reported_2025_denominator',7,printed_2025),
        ('Jan2025_men',7,male[-1]),
        ('five_times_reported_2025',7,5*printed_2025),
        ('proxy_2020_to_2024',7,sum(person_years)),
        ('conditional_2021_to_2024',2,sum(person_years[1:])),
    ]
    lines=['reference\tcases\tdenominator\tper100k\texact_low\texact_high\tnormal_low\tnormal_high']
    for name,k,N in rows:
        rates=interval(k,N)
        lines.append('\t'.join([name,str(k),str(N),*[f'{v:.7f}' for v in rates]]))
    content='\n'.join(lines)+'\n'
    f=Path(__file__).with_name('rates.tsv')
    if '--write' in sys.argv:
        f.write_text(content)
    else:
        assert content==f.read_text()
    q=person_years[0]/sum(person_years)
    tail=sum(math.comb(7,k)*q**k*(1-q)**(7-k) for k in (5,6,7))
    assert abs(tail-.0048025768855)<1e-12
    print('2020 share of exposure',q,'conditional tail',tail)
    print('Age at diagnosis minus delay if same denominator',
          46.4-206.8/12,'years')
    print(content,end='')


if __name__=='__main__':
    main()
