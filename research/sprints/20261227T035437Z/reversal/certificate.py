"""Check the written inequality directly on saved totals. Standard Python only."""
from pathlib import Path
from csv import DictReader


def rows(name,folder):
    with (folder/(name+'.csv')).open() as f:
        yield from DictReader(f)


def check(folder):
    def score(r):
        return .00213*int(r['Atp2a1'])+.284*int(r['Chrng'])
    ref=[r for r in rows('ref_profiles',folder) if r['source']=='myosin_Chrng']
    assert len(ref)==21
    assert all(int(r['Sln'])<=score(r) for r in ref)
    assert sum(int(r['n']) for r in ref)==15732
    case=[r for r in rows('nuclear_sums',folder) if r['mouse'].startswith('AR113Q')
          and r['gate']=='structural' and r['fiber']=='all']
    assert len(case)==3
    for r in case:
        assert int(r['Sln'])>3*score(r)
        print(r['mouse'],'observed',r['Sln'],'allowed',round(score(r),2),
              'ratio',round(int(r['Sln'])/score(r),2))
    # State why a much more flexible partition escapes this argument.
    for rule in ['combined','myosin_depth']:
        rr=[r for r in rows('ref_profiles',folder) if r['source']==rule]
        fail=[r for r in rr if int(r['Sln'])>score(r)]
        print(rule,'exceptions',len(fail),'of',len(rr),'cells',sum(int(r['n']) for r in fail))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions')
    check(Path(__file__).with_name('results'))
