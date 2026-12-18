"""G12. Pure Python aggregate bound and score-profile check. Does not process reads."""
from math import exp, log
from pathlib import Path


def compare_labels():
    # Sasako Table 1. Counts in order SPANNING, FLANKING, INREPEAT.
    exome_cag=(114904,26864,39339)
    exome_ggc=(179667,1350,90)
    genome_cag=(75081,187,1)
    n=sum(exome_cag)
    assert n==sum(exome_ggc)==181107 and sum(genome_cag)==75269
    print('Sasako labels under identical exome eligibility')
    lower=max(0,exome_cag[2]+exome_ggc[0]-n)
    print('At least',lower,'INREPEAT at CAG and SPANNING at GGC')
    print('At least',lower-46,'also below the CAG cutoff')
    print('At most %.6f%% of CAG INREPEAT calls at or above 38' % (100*46/exome_cag[2]))
    print('At least',22-genome_cag[2],'of 22 genome positives outside INREPEAT')


def score(k, n, partial):
    # Log likelihood relative to the single initial candidate, k = 20.
    def origins(m):
        return (3*m+301)**2//2
    scale=log(origins(20)/origins(k))
    def term(loss):
        return log(.001+.999*exp(scale-loss*log(1.3)))
    group=15*max(18-k,0)
    single=5*partial*(k<20)+15*max(19-k,0)
    return (n-1)*term(group)+term(single)


def check():
    print('Integer score profiles')
    summaries = Path(__file__).with_name('compiled.txt').read_text().splitlines()[1:]
    print('N partial  relLL(18) relLL(19) relLL(20) relLL(21)  maximum  source')
    for line in summaries:
        n,p,k,lo,hi,source,flank,irr=line.split()
        n,p,k,lo,hi=map(int,(n,p,k,lo,hi))
        # Scores decrease beyond 20 because only the origin count changes.
        best=max(range(22),key=lambda t:score(t,n,p))
        expected='FLANKING' if best in (18,20) else 'INREPEAT'
        assert lo<=k==best<=hi and source==expected
        assert int(irr)==0 and int(flank)==(n-1)*(k>=18)+(k>=20)
        window=' '.join('%9.5f' % score(t,n,p) for t in range(18,22))
        print('%3d %d  %s  %d  %s' % (n,p,window,best,expected))
    assert len(summaries)==21


if __name__=='__main__':
    compare_labels()
    check()
