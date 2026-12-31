"""Subset 42 public mouse libraries from two SBMA studies for locus checks.
The local working directory contains only the matched subset and per-block hashes.
No reads or sequences are distributed. Fresh directory for each reference or interval.
"""
from pathlib import Path
from collections import Counter,defaultdict
from marker_reads import GENES,records,K,rev,checked,prior_checked
from sra_blocks import File,check_runs,NUM,HERE
from read_union import joined
from source import save
import hashlib,itertools,tempfile,time,gzip,sys
import word_check

LOCUS='Mid1 Mid1-ps1 G530011O06Rik Gm15726 Gm15247 Erdr1 Gm47283 Gm21860 Asmt 4933400A11Rik'.split()
OTHER=('Alb Ahsg Apoa1 Apoa2 Gm53 Ttr Afp Fabp1 Fga Fgb Fgg Kng1 Igfbp1 Trf Kl Myoc '
       'Cldn11 Myrf Opalin Mbp Plp1 Mag Mog Upk3b Aqp1 Aqp4 Foxj1 '
       'Hba-a1 Hba-a2 Hbb-bs Hbb-bt Alas2 Slc4a1 Spp1 Thrb Thrsp Dmp1 Col5a3 Gls2 Aox1 Gria1 Kcnj14 Scn4b '
       'Kcnip4 Nrxn3 Arhgef4 Calca Calcb Vip Bcor').split()
NAMES=list(dict.fromkeys(GENES+LOCUS+OTHER))

def inputs(glia,ind):
    return [prior_checked(glia,'Mus_musculus.GRCm38.cdna.all.fa.gz'),checked(ind,'Mus_musculus.GRCm38.ncrna.fa.gz')]

def create(files):
    words=set();counts=Counter()
    for gid,sym,bio,s in records(files):
        if sym not in NAMES:continue
        counts[sym]+=1
        for i in range(len(s)-K+1):
            w=s[i:i+K]
            if 'N' not in w and len(set(w))>=3:
                words.add(w);words.add(rev(w))
    assert set(GENES+LOCUS)<=set(counts)
    machine=word_check.Automaton()
    digest=hashlib.sha256()
    for w in sorted(words):
        digest.update(w.encode('ascii'))
        machine.add_word(w,None)
    return machine,digest.hexdigest(),counts

def diskfile(folder,key,i):
    return Path(folder)/key/(str(i+1)+'.bin.gz')

def candidates(folder,key,i):
    with gzip.open(diskfile(folder,key,i),'rb') as f:
        for s in f:
            assert len(s)==203 and s[-1:]==b'\n'
            yield s[:-1]

def process(key,machine,digest,original,work,full):
    d=Path(work)/key
    d.mkdir(parents=True,exist_ok=True)
    rows=[]
    with tempfile.TemporaryDirectory() as tmp:
        f=File(key,tmp if full is None else full)
        if full is None:f.prepare()
        it=f.each()
        for i,(start,end) in enumerate(f.windows):
            baseline=original.loc[key,i+1]
            assert start==baseline.row_start and end==baseline.row_end and baseline.pairs==NUM
            seen=hashlib.sha256()
            cache=hashlib.sha256()
            n=found=0
            with gzip.open(diskfile(work,key,i),'wb',compresslevel=3) as stream:
                for pair in itertools.islice(it,NUM):
                    seen.update(pair)
                    n+=1
                    # The N separator is an invalid character in the exact word table.
                    if machine.iter(pair[:101].decode('ascii')+'N'+pair[101:].decode('ascii')):
                        stream.write(pair+b'\n')
                        cache.update(pair)
                        found+=1
            assert n==NUM and seen.hexdigest()==baseline.concatenated_read_sha256
            assert found>=baseline.one_target+baseline.multiple_target_genes
            rows.append(dict(run=key,gsm=baseline.gsm,block=i+1,total=n,chosen=found,words_sha256=digest,
                reads_sha256=seen.hexdigest(),selected_sha256=cache.hexdigest()))
        assert next(it,None) is None
        save(d,'selection',rows)
        if not full:save(d,'ranges',f.ranges)
        (d/'finished').write_text(digest+'\n')

def run(glia,ind,work,select='all',full=None):
    jobs=check_runs()
    keys=sorted(jobs) if select=='all' else select.split(',')
    assert set(keys)<=set(jobs)
    original=joined(HERE/'results','blocks').set_index(['run','block'])
    m,digest,n=create(inputs(glia,ind))
    print('target transcript counts',sum(n.values()),'absent',sorted(set(NAMES)-set(n)),len(m),digest,flush=True)
    fails=[]
    for key in keys:
        done=Path(work)/key/'finished'
        if done.is_file():
            assert done.read_text().strip()==digest
            continue
        t=time.monotonic()
        try:
            process(key,m,digest,original,work,full)
            print(key,'verified',round(time.monotonic()-t,2),flush=True)
        except Exception as e:
            print(key,type(e).__name__,str(e)[:100],flush=True)
            fails.append(key)
            if len(fails)>=3:break
    if fails:raise RuntimeError(fails)

if __name__=='__main__':run(*sys.argv[1:])
