"""Check selected public table results without network access or third-party packages."""
import csv
from pathlib import Path
import re

here = Path(__file__).resolve().parent

def rows(topic, table):
    with (here / topic / 'results' / (table + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))

def one(data, **k):
    value, = [r for r in data if all(r[a] == str(v) for a, v in k.items())]
    return value

def check():
    assert __debug__
    lines = rows('lines','contrasts')
    assert len(lines) == len({r['gene'] for r in lines}) == 72
    fixed = {r['gene'] for r in lines if abs(float(r['case_vs_unexposed'])) <= abs(float(r['vehicle_gap']))/2}
    both = {r['gene'] for r in lines if abs(float(r['case_vs_exposed'])) <= abs(float(r['vehicle_gap']))/2}
    assert (len(fixed),len(both),len(fixed & both)) == (62,35,32)
    assert sum(r['rule']=='True' for r in lines) == 26
    ratios = rows('reversal','other_ratios')
    def val(a,b):
        return float(one(ratios,series='GSE297069',scale='CPM',condition=a,reference=b,divisor='ATP2A1')['fold'])
    exposed = val('case_drug','control_drug')
    mixed = val('case_drug','control_vehicle')
    assert [round(v,2) for v in (val('case_vehicle','control_vehicle'),mixed,exposed)] == [4.39,1.06,2.63]
    assert abs(mixed / val('control_drug','control_vehicle') - exposed) < 1e-6
    for a,b in [('28m','8m'),('flox_unloading_10days','flox_ctrl'),('flox_reloading_3days','flox_ctrl')]:
        x=[float(r['fold']) for r in ratios if (r['condition'],r['reference'],r['scale'])==(a,b,'CPM')]
        assert len(x)==3 and min(x)<10
    for gene, table, pct in [('Sln','half',14),('Atp2a1','quarter',75)]:
        r=one(rows('reversal',table),gene=gene)
        assert round(-100*float(r['T'])/float(r['D']))==pct
    bars=rows('biopsy','bars')
    pairs=rows('biopsy','pairs')
    for arm,n,k in [('treated',17,9),('placebo',6,1)]:
        r=one(bars,measure='mAR',group=arm)
        assert [int(r[a]) for a in ('plotted','favorable_side')]==[n,k]
    for marker,favorable,expected in [('CK',14,(4,7)),('mAR',9,(2,9))]:
        r=one(pairs,group='treated',marker=marker,function='SBMAFRS')
        s=one(bars,group='treated',measure='SBMAFRS')
        k=int(s['other_side' if marker=='CK' else 'favorable_side'])
        assert int(one(bars,measure=marker,group='treated')['favorable_side'])==favorable
        key='marker_fav_func_worse_' if marker=='CK' else 'both_'
        assert (max(0,favorable+k-17),min(favorable,k))==expected==tuple(int(r[key+t]) for t in ['min','max'])
    nerve=rows('nerve','reproduce')
    assert [round(float(one(nerve,outcome=n+'_SNAP')['attenuation_pct'])) for n in ('median','ulnar','sural')]==[48,37,37]
    r=one(rows('short','folds'),tissue='spinal_cord',pixels=0)
    assert [round(float(r[x+'_fold']),2) for x in 'ABR']==[0.64,0.20,3.36]
    for p,px,n,test in [('E','2',32,'False'),('F','3',8,'True')]:
        v=[r['excluded'] for r in rows('short','fourth') if r['panel']==p and r['pixels']==px]
        assert len(v)==n and set(v)=={test}
    r=one(rows('lineage','comparisons'),rule='primary',min_per_group=3,group='W')
    assert (r['sites'],r['genes_common'])==('3','2')
    for f in ('README.md','brief.md','reversal/holdout.md'):
        path=here/f
        for link in re.findall(r'\]\(([^)]+)\)',path.read_text(encoding='utf-8')):
            if not link.startswith(('https://','http://','#')):
                target=(path.parent/link.split('#')[0]).resolve()
                if here in target.parents or here==target:
                    assert target.exists(),(f,link)
    print('SBMA December 27 checkpoint verified against the saved tables.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertion checks enabled')
    check()
