"""Check exact reporter peptide homology against the annotated mouse proteome."""
from archive import *
def fasta(file):
    seq=[]
    with gzip.open(file,'rt') as f:
        for line in f:
            if line.startswith('>'):
                if seq:yield ''.join(seq)
                seq=[]
            else:seq.append(line.strip())
    if seq:yield ''.join(seq)
def main(a):
    url=GENCODE.replace('transcripts','pc_translations')
    ref=a.inputs/'gencode.vM25.pc_translations.fa.gz'
    doc=fetch(url,ref)
    reporter=''.join((a.inputs/'P42212.fasta').read_text().splitlines()[1:])
    rows=[]
    for k in [12,18]:
        target={reporter[i:i+k] for i in range(len(reporter)-k+1)}
        matched=n=0
        for p in fasta(ref):
            n+=1
            matched+=int(any(p[i:i+k] in target for i in range(len(p)-k+1)))
        rows.append({**doc,'length':k,'unique_reference_windows':len(target),'proteins_checked':n,'proteins_matching':matched})
    write(a.out/'reporter_specificity.tsv',rows)
if __name__=='__main__':main(arguments())
