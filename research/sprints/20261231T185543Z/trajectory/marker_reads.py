"""Targeted aggregate mouse RNA audit, fixed 31-base reference matches.
A positive pair requires complete transcriptome uniqueness by gene (not by isoform).
No sequence strings, read names, alignment data or individual bases are exported.
"""
from collections import defaultdict,Counter
from pathlib import Path
import csv,gzip,hashlib,itertools,re,sys,tempfile,time
import numpy as np
import pandas as pd
import os
if os.environ.get("RNA_LOOKUP")=="automaton":import ahocorasick
else:import word_check as ahocorasick
from source import save,checked
from related import prior_checked
from sra_blocks import File,check_runs,NUM

GENES=('Xist Ddx3y Eif2s3y Uty Kdm5d Kdm5c Ddx3x Eif2s3x Kdm6a '
       'Gapdh Actb Rplp0 B2m Mid1 Erdr1 Rest Ar Uts2 Uts2b Kcng4 Rab37 Tmod1 Prkg1 Fam135b '
       'Chat Slc18a3 Ppia Hprt Pvalb').split()
K=31
COMP=str.maketrans('ACGTN','TGCAN')
def rev(s):return s.translate(COMP)[::-1]
def records(files):
    for f in files:
        with gzip.open(f,'rt',encoding='utf-8') as t:
            for start,it in itertools.groupby(t,lambda s:s.startswith('>')):
                if start:
                    x,=list(it)
                    a=dict(h.split(':',1) for h in x.strip().split() if ':' in h)
                    gid=a['gene'].split('.')[0]
                    sym=a.get('gene_symbol','')
                    bio=a.get('transcript_biotype','')
                else:
                    yield gid,sym,bio,''.join(it).replace('\n','').upper()

def generate(files):
    regions=defaultdict(set);n=Counter();ids=defaultdict(set);counts=Counter()
    for gid,sym,bio,seq in records(files):
        counts['total_transcripts']+=1
        if sym not in GENES:continue
        ids[sym].add(gid)
        n[sym]+=1
        for i in range(len(seq)-K+1):
            word=seq[i:i+K]
            if len(set(word))<3 or 'N' in word:continue
            region='coding_tx' if bio=='protein_coding' else 'other_tx'
            regions[word].add((gid,sym,1,region))
            regions[rev(word)].add((gid,sym,-1,region))
    assert all(len(v)==1 for v in ids.values())
    assert set(GENES[:14])<=set(ids)
    potential=ahocorasick.Automaton()
    known={}
    for word,hits in regions.items():
        labels={(g,k,r) for g,k,r,_ in hits}
        if len(labels)!=1:continue
        (gene,sym,orient),=labels
        categories={k for _,_,_,k in hits}
        known[word]=(gene,sym,orient,next(iter(categories)) if len(categories)==1 else 'shared_tx')
        potential.add_word(word,(word,gene))
    potential.make_automaton()
    bad=set()
    for gid,s,bio,seq in records(files):
        for end,(w,g) in potential.iter(seq):
            if gid!=g:bad.add(w);bad.add(rev(w))
    del potential,regions
    usable=Counter();initial=Counter()
    automaton=ahocorasick.Automaton()
    for word,(gid,sym,orient,role) in known.items():
        if orient==1:initial[sym]+=1
        if word in bad:continue
        if orient==1:usable[sym,role]+=1
        # The canonical sequence is used only to count distinct words touched by reads.
        automaton.add_word(word,(sym,orient,role,word if orient==1 else rev(word)))
    automaton.make_automaton()
    rv=[]
    for g in GENES:
        n0=sum(usable[g,k] for k in ['coding_tx','other_tx','shared_tx'])
        rv.append(dict(gene=g,ensembl_id=next(iter(ids[g]),''),transcripts=n[g],tested=initial[g],
              retained=n0,coding_exclusive=usable[g,'coding_tx'],other_exclusive=usable[g,'other_tx'],
              shared=usable[g,'shared_tx'],reference_transcripts=counts['total_transcripts']))
    assert sum(r['retained'] for r in rv)*2==len(automaton)
    return automaton,rv

def reference(glia,other):
    files=[prior_checked(glia,'Mus_musculus.GRCm38.cdna.all.fa.gz'),
       checked(other,'Mus_musculus.GRCm38.ncrna.fa.gz')]
    return generate(files)

def block(f,machine,meas,which,pairs,usable):
    total=Counter()
    cnt=defaultdict(Counter);words=defaultdict(set);overlap=set()
    fingerprint=hashlib.sha256();unique=set()
    at=f.windows[which][0]
    for seq in pairs:
        assert len(seq)==202
        fingerprint.update(seq)
        s=seq.decode('ascii')
        unique.add(seq)
        total['pairs']+=1
        total['ambiguous_nt']+=seq.count(b'N')
        total['GC']+=seq.count(b'G')+seq.count(b'C')
        # End separation prevents artificial matches at the mate boundary.
        u=list(machine.iter(s[:101]));v=list(machine.iter(s[101:]))
        if not u and not v:continue
        genes={item[0] for end,item in u+v}
        if len(genes)!=1:
            total['multiple_target_genes']+=1
            continue
        gene,=genes
        total['one_target']+=1
        c=cnt[gene];c['any_pair']+=1
        def separated(a):return bool(a) and a[-1][0]-a[0][0]>=K
        strict=bool((u and v) or separated(u) or separated(v))
        c['strong_pair']+=int(strict)
        c['both_mates']+=int(bool(u and v))
        c['read_1']+=int(bool(u));c['read_2']+=int(bool(v))
        orientations={i[1] for h,i in u}|{-i[1] for h,i in v}
        if len(orientations)==1:c['forward' if 1 in orientations else 'reverse']+=1
        else:c['mixed']+=1
        roles={i[2] for _,i in u+v}
        c['supports_coding_tx']+=int('coding_tx' in roles)
        c['supports_other_tx']+=int('other_tx' in roles)
        words[gene].update(i[3] for _,i in u+v)
    assert total['pairs']==NUM
    key=dict(run=f.run,gsm=meas['gsm'],block=which+1)
    qc=dict(**key,row_start=at,row_end=at+NUM-1,pairs=NUM,one_target=total['one_target'],
       multiple_target_genes=total['multiple_target_genes'],distinct_pairs=len(unique),
       gc_fraction=total['GC']/(202*NUM),ambiguous_bases=total['ambiguous_nt'],
       concatenated_read_sha256=fingerprint.hexdigest())
    rows=[]
    for gene in GENES:
        if not usable[gene]:continue
        c=cnt[gene]
        t={k:c[k] for k in ('any_pair','strong_pair','both_mates','read_1','read_2','forward','reverse','mixed',
                             'supports_coding_tx','supports_other_tx')}
        assert t['forward']+t['reverse']+t['mixed']==t['any_pair']
        assert t['read_1']+t['read_2']-t['both_mates']==t['any_pair']
        assert t['any_pair']>=t['strong_pair']>=t['both_mates']
        rows.append(dict(**key,gene=gene,distinct_reference_words=len(words[gene]),**t))
    assert sum(g['any_pair'] for g in rows)==qc['one_target']
    return qc,rows

def one(run,machine,r,usable,work,full=None):
    with tempfile.TemporaryDirectory() as tmp:
        f=File(run,tmp if full is None else full)
        if full is None:f.prepare()
        q=f.quality()
        qc=[];rows=[]
        seq=f.each()
        for i in range(3):
            z,y=block(f,machine,r,i,itertools.islice(seq,NUM),usable)
            qc.append(z);rows+=y
        assert next(seq,None) is None
        d=work/run
        save(d,'blocks',qc);save(d,'evidence',rows)
        if full is None:save(d,'ranges',f.ranges)
        save(d,'quality',[dict(run=run,gsm=r['gsm'],**q)])
        (d/'complete').write_text('3 blocks\n')

def run(glia,other,work,select='focus',full=None):
    work=Path(work)
    runs=check_runs()
    if select=='focus':keys=[k for k,r in runs.items() if 8714717<=int(r['gsm'][3:])<=8714725]
    elif select=='all':keys=list(runs)
    else:keys=select.split(',')
    assert set(keys)<=set(runs)
    keys.sort(key=lambda k:(k!='SRR31912966',k))
    machine,ref=reference(glia,other)
    save(work,'reference',ref)
    usable={r['gene']:r['retained'] for r in ref}
    print('reference',sum(usable.values()),'missing',[g for g in usable if not usable[g]],flush=True)
    fails=[]
    for k in keys:
        if (work/k/'complete').exists():continue
        now=time.monotonic()
        try:
            one(k,machine,runs[k],usable,work,full)
            print(k,'seconds',round(time.monotonic()-now,1),flush=True)
        except Exception as e:
            print(k,type(e).__name__,str(e)[:160],flush=True)
            fails.append(k)
            if len(fails)>=3:break
    if fails:raise RuntimeError(fails)
if __name__=='__main__':
    run(*sys.argv[1:])
