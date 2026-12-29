"""Compare archived human annotation releases without redistributing sequence.
All coordinates in outputs are 1-based and inclusive. No translation is inferred.
"""
from identity import *
import xlrd

def select(f,n):
    return {h.split()[0]:(h,s) for h,s in fasta(f[n]) if 'gene:ENSG00000169083.' in h}

def run(folder,out):
    f=data(folder,{'history','ref','alternate','PMC5529458'})
    z=entry(f);ref=seq(f['NM_001011645.3.fa']);gb=f['NM_001011645.3.gb'].read_text()
    assert '23 imperfect CAG repeats' in gb and 'CDS             2308..3474' in gb and 'exon            2141..2327' in gb
    assert 'misc_feature    696..764' in gb and 'exon            1..2140' in gb
    assert re.sub(r'[^a-z]','',gb.split('\nORIGIN')[1]).upper()==ref
    assert re.sub(r'\s+','',gb.split('/translation="')[1].split('"')[0])==z['P10275-2']
    records=[];molecules={'RefSeq':ref}
    for rel in [95,100,103,113,115]:
        prefix='' if rel==113 else str(rel)+'_'
        q=select(f,prefix+'Homo_sapiens.GRCh38.pep.all.fa.gz')
        (k,(h,s)),=[(k,v) for k,v in q.items() if 'transcript:ENST00000396043.' in v[0]]
        tid=re.search(r'transcript:(\S+)',h)[1]
        cat=re.search(r'transcript_biotype:(\S+)',h)[1]
        records.append(dict(release=rel,transcript=tid,peptide=k,type=cat,residues=len(s),same_as_NP_001011645_1=s==z['P10275-2'],
                 matches_canonical_N=common(s,z['P10275-1']),matches_canonical_C=common(s[::-1],z['P10275-1'][::-1])))
        name=str(rel)+'_Homo_sapiens.GRCh38.cdna.all.fa.gz'
        if name in f:
            cdna=select(f,name)
            if rel==113:cdna.update(select(f,'113_Homo_sapiens.GRCh38.ncrna.fa.gz'))
            molecules[str(rel)]=cdna[tid][1]
    write(out,'releases',records)
    old=molecules['95'];new=molecules['113']
    assert old in ref and old in new and len(old)==1728
    summary=[]
    for label,q in molecules.items():
        coding=q.find(ref[2307:3474])
        assert coding>=0
        summary.append(dict(source=label,nt=len(q),contains_entire_v2=(old in q),
                     v2_starts_at=q.find(old)+1 if old in q else None,
                     repeat_feature=q.find(ref[695:764])+1 or None,entire_first_exon=q.find(ref[:2140])+1 or None,
                     incoming_center=q.find(ref[2110:2170])+30 if ref[2110:2170] in q else None,
                     outgoing_center=q.find(ref[2297:2357])+30 if ref[2297:2357] in q else None,
                     AR45_CDS_starts=coding+1,AR45_CDS_last=coding+1167,
                     upstream_match=common(q[:coding][::-1],ref[:2307][::-1]),
                     from_CDS_match=common(q[coding:],ref[2307:])))
    write(out,'containment',summary)
    assert ref[:3921]==new[602:]
    # Orthogonal HEK293T tables. Retain summary counts of entries only.
    w=xlrd.open_workbook(f['41598_2017_6314_MOESM2_ESM.xls'])
    hits=[]
    for t,c in zip(w.sheets(),[4,3,1,0],strict=True):
        pat=('P10275','ENSG00000169083','ANDR_HUMAN')
        a=eq=short=n=0
        for j in range(2,t.nrows):
            r=t.row_values(j)
            if not r[c]:continue
            n+=1
            a+=any(str(k).strip()=='AR' or any(v in str(k) for v in pat) for k in r)
            words=[norm(s) for s in r[c].split(',') if s]
            assert all(s.isalpha() for s in words)
            eq+=any(len(s)>=8 and norm(z['P10275-1'][190:]).startswith(s) for s in words)
            short+=any(len(s)>=8 and norm(z['P10275-1'][191:]).startswith(s) for s in words)
        hits.append(dict(sheet=t.name,entries=n,AR_identifier=a,exact_prefix_at_least_eight=eq,without_first_M=short))
    write(out,'earlier_termini',hits)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
