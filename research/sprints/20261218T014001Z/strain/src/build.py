"""Select coding-transcript SNPs distinguishing two reference mouse lines."""
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np,gzip,sys,re,itertools,csv
COMP=str.maketrans('ATCG','TAGC')
def fasta(f):
    key=None
    with gzip.open(f,'rt') as reader:
        for s in reader:
            if s[0]=='>':
                if key:yield key,''.join(letters)
                key=s[1:].strip()
                letters=[]
            else: letters.append(s.strip().upper())
        if key:yield key,''.join(letters)

def transcript(folder,gtf):
    best={}
    for k,v in fasta(folder/'Mus_musculus.GRCm38.cdna.all.fa.gz'):
        if 'transcript_biotype:protein_coding ' not in k or 'gene_biotype:protein_coding ' not in k:continue
        mode,build,chrom,left,right,strand=k.split()[2].split(':')
        if mode!='chromosome' or chrom not in map(str,range(1,20)):continue
        gene=k.split('gene:')[1].split('.')[0]
        tx=k.split('.')[0]
        if gene not in best or len(v)>len(best[gene][1]):
            best[gene]=(tx,v)
    ex=defaultdict(list)
    genes={t:g for g,(t,s) in best.items()}
    tx=re.compile(r'transcript_id "([^"]+)"')
    with gzip.open(gtf,'rt') as f:
        for s in f:
            if '\texon\t' not in s:continue
            t=tx.search(s)[1]
            if t not in genes: continue
            c,_,kind,l,r,_,strand,_,_=s.split('\t')
            ex[genes[t]].append((int(l),int(r),strand,c))
    table=defaultdict(list)
    assert len(best)==len(ex)
    for gene,(t,v) in best.items():
        p=0
        for l,r,strand,c in sorted(ex[gene],reverse=(ex[gene][0][2]=='-')):
            seq=v[p:p+r-l+1]
            p+=r-l+1
            if strand=='-': seq=seq.translate(COMP)[::-1]
            if len(seq)>=31: table[c].append((l,r,seq,gene))
        assert p==len(v),(gene,t,len(v),p)
    print(len(best),'genes;',sum(map(len,table.values())),'eligible exons',flush=True)
    return table

def pick(folder,strain,intervals):
    source=folder/(strain+'.mgp.v5.snps.dbSNP142.vcf.gz')
    lookup=defaultdict(lambda:defaultdict(list))
    for chr,items in intervals.items():
        for l,r,s,g in items:
            for k in range((l+15)//100,(r-15)//100+1): lookup[chr][k].append((l,r,s,g))
    q=[];stats=Counter()
    with gzip.open(source,'rt') as f:
        for line in f:
            if line[0]=='#':continue
            c,p,rs,ref,alt,qual,fl,rest=line.split('\t',7)
            if c not in intervals or fl!='PASS':continue
            pos=int(p)
            stats['pass']+=1
            cand=lookup[c].get(pos//100)
            if not cand:continue
            gts=rest.split('\t')[-1].strip().split(':')
            if len(ref)!=1 or len(alt)!=1 or ref==alt or gts[0]!='1/1' or int(gts[1])<30 or gts[-1]!='1':continue
            candidates=[(s[pos-l-15:pos-l+16],gene) for l,r,s,gene in cand if l+15<=pos<=r-15]
            if len(candidates)!=1:continue
            seq,gene=candidates[0]
            stats['singleton']+=1
            if seq[15]!=ref:
                stats['wrong_base']+=1;continue
            if sorted(set(seq))!=list('ACGT') or len(set(seq[:15]))<3 or len(set(seq[16:]))<3:continue
            q.append((c,pos,ref,alt,gene,seq))
    print(strain,len(q),dict(stats),flush=True)
    return q

def main(folder,gtf):
    intervals=transcript(folder,gtf)
    other=pick(folder,'C57BL_6NJ',intervals)
    query=pick(folder,'A_J',intervals)
    ban={(c,p) for c,p,*_ in other}
    entries=sorted((c,p,r,a,g,s) for c,p,r,a,g,s in query if (c,p) not in ban)
    # Remove closely spaced query sites, including SNP pairs in the same window.
    keep=[]
    for i,v in enumerate(entries):
        if any(entries[j][0]==v[0] and abs(entries[j][1]-v[1])<=15 for j in (i-1,i+1) if 0<=j<len(entries)):continue
        keep.append(v)
    print(len(keep),'sites for sequence check',flush=True)
    with (folder/'candidates.tsv').open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerows(keep)
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
