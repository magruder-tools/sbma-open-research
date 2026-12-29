"""Write a separate row-to-hour key for Kurgan Supplementary Table 2g.
The input file is never changed. Usage: python time_key.py CACHE [NEW_KEY.csv]
This check aligns coefficients by value within a protein and an exercise arm.
It is independent of the row-order assignment used in exercise.py.
"""
from pathlib import Path
import csv,sys
import openpyxl
from collections import Counter
from crosswalk import source
w=openpyxl.load_workbook(source(sys.argv[1],'42255_2026_1621_MOESM5_ESM.xlsx'),read_only=True,data_only=True)
# Read f in its own order. Group A is reference.
def rows(s):
    it=w[s].values
    h=next(it)
    assert len(h)==len(set(h))
    for i,v in enumerate(it,2):
        yield i,dict(zip(h,v))
model={}
for i,r in rows('f'):
    for a in 'AHS':
        for hour in ['0','0.5']:
            b='beta.exposure'+hour
            model[r['outcome'],a,hour]=(i,r[b]+(r[b+':group'+a] if a!='A' else 0))
out=[];counts=Counter();differences=[];others=[];seen=set();times={}
for i,r in rows('g'):
    j,a,t=r['outcome'],r['group'],r['time_point']
    assert a in 'AHS'
    if t=='24h':
        z='24'
        diff=None
        src=model[j,a,'0'][0]
    else:
        assert t=='0h'
        candidates=sorted((abs(r['beta']-model[j,a,h][1]),h) for h in ['0','0.5'])
        (diff,z),(alt,_)=candidates
        assert diff<1e-11 and alt>1e-11
        src=model[j,a,z][0]
        differences.append(diff);others.append(alt)
    assert (j,a,z) not in seen
    seen.add((j,a,z));counts[t,z]+=1
    times.setdefault((j,a),[]).append(z)
    out.append([i,j,a,t,z,src,diff])
assert len(seen)==48744 and len(times)==16248 and len(model)==32496
assert all(u==['0','0.5','24'] for u in times.values())
print('printed to aligned hours',sorted(counts.items()),'largest alignment error',max(differences),'smallest alternative',min(others))
if len(sys.argv)>2:
    with Path(sys.argv[2]).open('x',newline='') as f:
        z=csv.writer(f,lineterminator='\n')
        z.writerow(['tab_g_row','outcome','group','time_printed','hours_inferred','tab_f_row','abs_early_alignment_error'])
        z.writerows(out)
