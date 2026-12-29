"""Offline arithmetic checks for the 29 December 2026 brief. Standard library only."""
from pathlib import Path
import csv,math
D=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Please enable assertions')
def get(module,t):
    with (D/module/'results'/(t+'.csv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f))
def one(module,t,**vals):
    r,=[v for v in get(module,t) if all(v[k]==str(y) for k,y in vals.items())]
    return r
def vals(d,*keys):
    return [int(d[k]) for k in keys]
def check(a,b):
    assert math.isclose(float(a),b,rel_tol=1e-7,abs_tol=1e-7),(a,b)
assert len(list(D.glob('*/results/*.csv')))==136
# Protein alias and transcript history
for key,n in [('P10275-2',388),('proposed_second_M',730),('P10275-1',920)]:
    assert int(one('short','references',identifier=key)['length'])==n
assert [int(r['residues']) for r in get('short','releases')]==[388,388,92,612,612]
ct=get('short','containment')
assert len(ct)==4 and all(r['contains_entire_v2']=='True' for r in ct)
assert [int(r['v2_starts_at']) for r in ct]==[2194,1,110,2796]
assert all(int(r['AR45_CDS_last'])-int(r['AR45_CDS_starts'])+1==1167 for r in ct)
assert sum(r['exact_22']=='True' for r in get('short','target_rows'))==3
assert one('short','s1_screen',dataset='either')['any_AR']=='0'
# Matched GTEx results
for key in ['SAMPID','Run']:
    for cut,p1,p2,both in [(1,66,16,16),(2,20,16,15),(5,2,1,1)]:
        v=one('short','matched',key=key,tissue='Muscle - Skeletal',junction='outgoing',min_reads=cut)
        assert vals(v,'n','pos1','pos2','yes_yes')==[474,p1,p2,both]
        assert vals(v,'yes_no','no_yes','no_no')==[p1-both,p2-both,474-p1-p2+both]
for shared,n,m in [(False,1143,410),(True,28,11)]:
    r=[q for q in get('short','floor_totals') if q['restricted_to_both']==str(shared)
       and int(q['above'])>0 and q['compilation']=='2']
    assert [sum(int(q[k]) for q in r) for k in ['nonzero','junctions','below_rule']]==[n,m,0]
for group,sizes in [('primary',[15,446,0,0]),('timecourse',[25,541,0,1])]:
    rows=[q for q in get('short','caps') if q['group']==group]
    assert [len(rows)]+[sum(int(q[k]) for q in rows) for k in ['canonical_region','v2_exon','margin']]==sizes
assert [int(one('short','caps',id=k)['v2_exon']) for k in ['CNhs11789','CNhs10621','CNhs10629','CNhs13454']]==[12,15,0,0]
assert all(q['within_margin']=='False' for q in get('short','peaks'))
# Post hoc comparison of positive samples at the two sides of exon 1b.
def sides(tissue,key='SAMPID',enter='incoming'):
    def pair(j,cut):
        a=one('short','matched',key=key,tissue=tissue,junction=j,min_reads=cut)
        return vals(a,'n','pos1','pos2')
    (n,i,j),(n2,k,l),(n3,m,o),(n4,p,q)=[pair(name,cut) for name in (enter,'outgoing') for cut in (1,2)]
    assert n==n2==n3==n4
    return [n,m-i,p-i,p-k,o-j,q-l],[i,i,k,j,l]
for key in ('SAMPID','Run'):
    assert sides('Muscle - Skeletal',key)==([474,45,-1,18,-9,14],[21,21,2,25,2])
    assert sides('Muscle - Skeletal',key,'any_in')==([474,30,-16,14,-24,9],[36,36,6,40,7])
assert sides('Heart - Left Ventricle')[0]==[270,166,124,131,129,137]
assert sides('Heart - Atrial Appendage')[0]==[217,115,60,68,62,72]
assert sides('Prostate')[0]==[118,3,-8,6,-10,3]
assert sides('Prostate',enter='any_in')[0][1:3]==[-4,-15]
assert sides('Brain - Spinal cord (cervical c-1)')[0]==[76,-1,-2,0,-2,0]
# Plasma
p=get('plasma','panel')
assert len(p)==len(set(r['Protein'] for r in p))==40
for m,col,n in [('0','m0_holm',23),('0.5','m50_holm',13),('1','m100_holm',4)]:
    assert sum(float(v[col])<.05 and float(v['min_LOD'])>50 for v in p)==n
    assert int(one('plasma','joint_counts',margin=m,correction='holm',min_LOD=50)['hits'])==n
q=[r for r in p if float(r['m100_holm'])<.05]
assert {r['Protein'] for r in q}=={'CSRP3','MYBPC1','MYL3','TTN'}
assert not any(r['separate_UCL_stars'] for r in q)
for key,lo,hi in [('UCL_CK_r',.797,.849),('UCL_6MWT_r',-.103,.042)]:
    v=[float(r[key]) for r in q]
    assert [round(min(v),3),round(max(v),3)]==[lo,hi]
assert sum(bool(v['separate_UCL_stars']) for v in p)==13
assert sum(float(v['UCL_6MWT_P'])<.05 for v in p)==3
assert not any(float(v['UCL_6MWT_p_Holm_40'])<.05 for v in p)
assert not any(float(v['cycling_0h_pooled_q'])<.05 for v in q)
s=get('plasma','replication_labels')
assert sum(int(r['size']) for r in s)==48744
assert sum(int(r['size']) for r in s if r['printed']=='0h' and r['h']=='0.5')==16248
assert max(float(r['max']) for r in s if r['printed']=='0h')<1e-14
# Muscle
for arm,expected in [('KO_WT',[.081,1.45,1.56,1.10]),('ASO_WT',[.084,18.84,23.11,13.87])]:
    for j,(gene,den) in enumerate([('Ar','none'),('Sln','none'),('Sln','Atp2a1'),('Sln','Atp2a2')]):
        f=one('muscle','matched',contrast=arm,scale='MR',definition='geometric',gene=gene,divisor=den)['fold']
        assert round(float(f),3 if j==0 else 2)==expected[j]
assert vals(one('muscle','rank_filters',mode='geometric',offset=0,filter='min10all20'),'n','positive_rank','abs_rank')==[12299,1,4]
assert vals(one('muscle','diet_reference',panel='selected',rule='half'),'n','common','matched','both')==[836,83,143,62]
assert sum(int(r['n']) for r in get('muscle','diet_sheet'))*2==1672
# Neurons
for name,fold,extreme in [('NT',2.50,3),('P4',1.38,22),('paired',.55,14)]:
    j=one('neurons','human_summary',gene='UTS2',grouping='donors',reference='none',endpoint=name)
    assert round(2**float(j['gap']),2)==fold and vals(j,'absolute','n')==[extreme,35]
assert sum(float(x['motor'])>0 for x in get('neurons','human_controls'))==2
for arm,ratio in [('L_Q',6.82),('L_ASO',4.98)]:
    x=one('neurons','bulk_comparisons',case=arm,base='L_WT',gene='Uts2')
    assert round(float(x['case_mean'])/float(x['base_mean']),2)==ratio
assert len(get('neurons','p7_values'))==18
for x in get('neurons','p7_values'):
    assert (x['arm']=='WT')==(float(x['source'])==float(x['geo_A']))
    if x['arm']=='Q':assert float(x['nearest_any'])>0
assert max(float(x['max_pixel_error']) for x in get('neurons','p7_dots') if x['comparison']=='source')<1
print('PASS | 29 Dec 2026 | AR identity, human junctions, cap data, plasma, timing, muscle and neurons')
