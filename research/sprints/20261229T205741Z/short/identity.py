"""Crosswalk by exact amino-acid identity and positional summaries. No sequence output.
Published reference protein comparisons only. Products are not assumed to exist in a tissue.
"""
from pathlib import Path
import sys,itertools,re,gzip
from collections import defaultdict
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'muscle'))
from shared import write,source,np,pd

def data(folder,series):
    return source(folder,series,HERE/'sources.tsv')

def fasta(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt') as f:
        name=None;lines=[]
        for s in f:
            if s.startswith('>'):
                if name:yield name,''.join(lines)
                name=s[1:].strip();lines=[]
            else:lines.append(s.strip())
        if name:yield name,''.join(lines)

def seq(p):
    (_,q),=fasta(p)
    return q
def common(x,y):
    return sum(1 for _ in itertools.takewhile(lambda z:z[0]==z[1],zip(x,y)))
def entry(f):
    a=f['P10275v311.txt'].read_text()
    assert '04-NOV-2026, entry version 311.' in a
    assert re.search(r'Name=2; Synonyms=AR-A, Variant AR45;\s+CC\s+IsoId=P10275-2;',a)
    assert 'NP_001011645.1; NM_001011645.3.' in a and 'NP_000035.2; NM_000044.6.' in a
    assert 'VSP_036889, VSP_036890;' in a
    assert 'Transcript Variant: This variant (2, also known as AR45' in f['NP_001011645.1.gp'].read_text()
    canonical=''.join(a.split('\nSQ   SEQUENCE')[1].split('//')[0].splitlines()[1:]).replace(' ','')
    z={h.split('|')[1]:s for h,s in fasta(f['uniprot_sprot_varsplic.fasta.gz']) if h.startswith('sp|P10275-')}
    full=seq(f['NP_000035.2.fa']);alt=seq(f['NP_001011645.1.fa'])
    assert z['P10275-2']==seq(f['P10275-2.fa'])==alt and len(alt)==388
    assert full==canonical and len(full)==920 and full[539:]==alt[7:]
    assert set(z)=={'P10275-2','P10275-3','P10275-4'}
    return {'P10275-1':full,**z}

def digest(a):
    return [q.end() for q in re.finditer('[KR](?!P)',a)]
def norm(a):
    return a.replace('I','L')

def run(folder,out):
    f=data(folder,{'ref','alternate'})
    z=entry(f)
    full=z['P10275-1']
    i=full.index('M',1)
    assert i==190
    seed=full[i:];assert len(seed)==730
    m=f['Mus_musculus.GRCm39.pep.all.fa.gz']
    mr,=[s for h,s in fasta(m) if h.startswith('ENSMUSP00000052648.8 ')]
    v=mr.index('M',1);assert v==169 and len(mr[v:])==730
    humans=f['Homo_sapiens.GRCh38.pep.all.fa.gz']
    ids={h.split()[0]:s for h,s in fasta(humans) if 'gene:ENSG00000169083.' in h}
    assert ids['ENSP00000363822.3']==full and len(ids)==7
    products=[]
    for key,s in list(z.items())+list(ids.items())+[('proposed_second_M',seed)]:
        loc=s.find(seed[:22])
        products.append(dict(identifier=key,length=len(s),shared_left=common(full,s),shared_right=common(full[::-1],s[::-1]),
                 candidate_22_at=loc+1 if loc>=0 else None,prefix_from_candidate=common(s[loc:],seed) if loc>=0 else None,
                 identical_proposed=s==seed,identical_AR45=s==z['P10275-2'],
                 canonical_C_terminal_50=s.endswith(full[-50:]),canonical_N_terminal_21=s.startswith(full[:21])))
    write(out,'references',products)
    ctx=[];detect=[]
    for label,p,x,j,locus in [('human',humans,full,i,'ENSG00000169083'),('mouse',m,mr,v,'ENSMUSG00000046532')]:
        y=x[j:]
        cuts=digest(y)
        ctx.append(dict(species=label,full_length=len(x),start=j+1,suffix=len(y),
                 after_tryptic_site=j in digest(x),first_cut=cuts[0],second_cut=cuts[1],third_cut=cuts[2],
                 small_second=y[1] in 'ACGPSTV'))
        queries={(end,drop):y[drop:end] for end in cuts[:3] for drop in range(2)}
        seen=defaultdict(set);genes=defaultdict(set);first=defaultdict(set);ordinary=defaultdict(set)
        for h,s in fasta(p):
            u=norm(s);g=re.search(r'gene:(\S+)',h)[1].split('.')[0]
            for key,w in queries.items():
                for il,q,ref in [(False,w,s),(True,norm(w),u)]:
                    if q not in ref:continue
                    k=key+(il,)
                    seen[k].add(h.split()[0]);genes[k].add(g)
                    if ref.startswith(q):first[k].add(h.split()[0])
                    for pos in (m.start() for m in re.finditer('(?='+q+')',ref)):
                        if pos==0 or pos in digest(ref):ordinary[k].add(h.split()[0])
        for (end,drop,il) in sorted(seen):
            k=end,drop,il
            detect.append(dict(species=label,end_relative=end,drop_M=drop,IL_collapsed=il,
                      matches=len(seen[k]),gene_count=len(genes[k]),all_intended=genes[k]=={locus},
                      at_annotated_start=len(first[k]),at_start_or_tryptic_boundary=len(ordinary[k])))
    write(out,'sites',ctx);write(out,'uniqueness',detect)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
