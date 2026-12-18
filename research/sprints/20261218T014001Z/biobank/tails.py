"""G03. Aggregate label sums from supplementary plots. See README for manual entries."""
from pathlib import Path
import sys
from pairing import write

# Printed 47–48 through 99–100 labels, followed by >100. Missing label = None.
# These are counts of visible labels, not assertions that unlabelled bins are true zeros.
strong={
('AR','WES'):[4,1,None,None,20,89,95,80,78,67,47,37,36,23,17,24,17,9,12,16,10,11,15,7,9,1,1,None],
('AR','WGS'):[2,1]+[None]*26,
('DMPK','WES'):[13,6,3,None,45,70,78,56,46,39,34,24,20,14,13,13,18,9,10,10,14,12,7,7,6,5,4,None],
('DMPK','WGS'):[64,40,35,23,20,22,24,14,17,15,19,10,3,4,7,10,5,4,5,1,4,4,2,5,4,4,3,33]}
# Figure number, gene, WES and WGS final >50 labels.
coarse=[(2,'ATN1',None,4),(3,'ATXN2',17,None),(4,'ATXN3',None,7),
        (5,'ATXN7',None,None),(6,'CACNA1A',None,None),(8,'HTT',25,None),(11,'JPH3',None,None)]

def main(dest):
    dest.mkdir(exist_ok=True,parents=True)
    rows=[]
    def lab(a):
        return sum(x for x in a if x is not None)
    for (gene,source),v in strong.items():
        assert len(v)==28
        a,b,c=[lab(v[j:j+4]) for j in range(0,12,4)]
        rows.append(dict(fig=1 if gene=='AR' else 10,gene=gene,source=source,
             labels_47_54=a,labels_55_62=b,labels_63_70=c,labels_55_100=lab(v[4:-1]),
             labels_over50=lab(v[2:]),peak_in_labels=b>=10 and b>max(a,c)))
        # Diagnostic only. A carrier count can exceed a complete allele count only if the
        # graph and table have incompatible bins, definitions, reporting or samples.
        if gene=='DMPK':
            print(source,'displayed labels 49 and above',lab(v[1:]),'S1 50+ people',599 if source=='WES' else 312)
    for n,g,x,y in coarse:
        for s,b in [('WES',x),('WGS',y)]:
            rows.append(dict(fig=n,gene=g,source=s,labels_over50=b if b else 'blank',peak_in_labels='unresolved'))
    assert sum(a['peak_in_labels'] is True for a in rows)==2
    print('CACNA1A calibration, Fig 6. WES 19+,20+:',306+204+109+2+4,204+109+2+4)
    print('CACNA1A calibration, Fig 6. WGS 19+,20+:',24+13+5+66+3,13+5+66+3)
    write(dest,'tail_sums',rows)

if __name__=='__main__':
    main(Path(sys.argv[1]))
