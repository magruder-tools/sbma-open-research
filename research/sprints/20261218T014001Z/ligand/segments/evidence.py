"""P60i, P63q. Direct base string and semiglobal edit checks after broad screening.
Does not output any sequence or read identifiers. A match is an archive record.
"""
from remap import *
from molecules import bank
from patterns import classify,series
from itertools import product

CODE=dict(zip(map(''.join,product('TCAG',repeat=3)),
    'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def translate(s):
    return ''.join(CODE.get(s[j:j+3],'?') for j in range(0,len(s),3))


def inspect(d,out):
    sources(d,False,{'mm10.gz','refdna.fa','refprot.fa','O54693-2.fasta'})
    genome,seq=strings(d,False)
    refs=fasta(d/'refdna.fa')
    assert len(refs)==9
    q=refs[A2]
    cds=q[175:1345]
    target=fasta(d/'refprot.fa')['NP_001171408.1']
    assert translate(cds)==target+'*' and target==next(iter(fasta(d/'O54693-2.fasta').values()))
    models8=models(d)
    a=sum(r-l for l,r in models8['Eda'][:6])
    u=models8['Uchl1'][0][1]-models8['Uchl1'][0][0]
    assert a==968 and u==202
    screened=bank(d,False)
    def guarantee(word,g):
        hits=sum(1 for end,rec in screened.iter(word) if rec==(g,'+'))
        assert hits>=10,(g,hits)
        return hits
    rows=[];full=[];matched=[];runs=[];gaps=[];quality=[]
    for acc in [A1,A2,A3]:
        s=refs[acc]
        for k in [8,12,15,20,30]:
            n={A1:131,A2:125,A3:116}[acc]
            piece=s[a-k:a+n+k]
            assert s[:a]==q[:a] and s[a+n:]==q[a+125:]
            guarantee(piece,'Eda')
    for k in [15,20,30]:
        for name,size in [('Uchl1',12),('plusNine',9),('skip',0)]:
            # For smaller flanks the screen can require additional adjacent matches.
            piece=seq[name][u-k:u+size+k]
            if k>=30 or name=='Uchl1':guarantee(piece,'Uchl1')
    meta={r['sample']:x for r,x in series(d)}
    for (exp,(run,digest)),gsm in zip(REPORTS.items(),['GSM6783501','GSM6783502']):
        data=json.load(gzip.open(d/(run+'.candidates.json.gz')))
        x=meta[gsm];assign=Counter()
        for g,t,n,kind,sub,length,width,chrom,strand,ex in x['rows']:
            if g in ['Uchl1','Eda']:
                assign[g]+=n
                for label in classify(g,chrom,strand,ex):assign[label]+=n
        e=data['Eda'];v=data['Uchl1']
        runs.append([run,gsm,x['total'],len(e),len(set(r[0] for r in e)),len(v),len(set(r[0] for r in v)),
                     *[assign[g] for g in ['Eda','earlier_short','earlyShortWithStart','Uchl1','both','plusNine']]])
        # A retained second intron is a possible alternative to all three bridges.
        ins=genome['Uchl1'][66676447-LOCI['Uchl1'][2]:66676943-LOCI['Uchl1'][2]]
        t0=seq['Uchl1']
        assert len(ins)==496
        t1=t0[:u+12]+ins+t0[u+12:]
        for _,_,_,s in v:
            base=edlib.align(s,t0,mode='HW')['editDistance']
            retained=edlib.align(s,t1,mode='HW')['editDistance']
            gaps.append([run,len(s),base,retained,edlib.align(t1[u-30:u+12+496+38],s,mode='HW')['editDistance']])
        for k in [8,12,15,20,30]:
            for acc,n in [(A1,131),(A2,125),(A3,116)]:
                piece=refs[acc][a-k:a+n+k]
                good=[s for i,o,h,s in e if piece in s]
                rows.append([run,acc,k,len(good),len(set(good)),
                    sum(q[155:195] in s for s in good),sum(q[551:591] in s for s in good),
                    sum(q[155:195] in s and q[551:591] in s for s in good),
                    sum(edlib.align(cds,s,mode='HW',k=3)['editDistance']>=0 for s in good)])
            probes=[seq[name][u-k:u+size+k] for name,size in [('Uchl1',12),('plusNine',9),('skip',0)]]
            # Test against the two other paths even when no exact path is found.
            dist=np.array([[edlib.align(p,s,mode='HW')['editDistance'] for p in probes]for i,o,h,s in v])
            g=dist[:,1:]-dist[:,:1]
            matched.append([run,k,len(v),*[sum(z==0) for z in dist.T],
                         sum(np.min(g,axis=1)>0),min(g[:,0]),max(g[:,0]),min(g[:,1]),max(g[:,1]),
                         max(dist[:,0]),sum(seq['Uchl1'][u:u+12] in s for i,o,h,s in v)])
        # Check every candidate against the three complete coding sequences.
        for acc,n in [(A1,392),(A2,390),(A3,387)]:
            c=refs[acc][175:175+3*n]
            assert c[:3]=='ATG' and translate(c).count('*')==1 and translate(c).endswith('*')
            guarantee(c,'Eda')
            for j,o,h,s in e:
                m=edlib.align(c,s,mode='HW',task='path',k=12)
                if m['editDistance']<0:continue
                l,r=m['locations'][0]
                region=s[l:r+1]
                sub=sum(a!=b for a,b in zip(c,region)) if len(c)==len(region) else None
                whole={t:edlib.align(x,s,mode='HW')['editDistance'] for t,x in refs.items()}
                top=min(whole,key=whole.get)
                if acc==A2 and m['editDistance']<=3:
                    assert (c in s)==(m['editDistance']==0)
                    assert (h>=10) and (q[551:591] in s)
                    rev=edlib.align(s,q,mode='HW',task='path')
                    z,y=rev['locations'][0]
                    quality.append([run,len(s),m['editDistance'],l,r+1,rev['editDistance'],z,y+1,
                                      sum(s[j:j+40] in q for j in range(len(s)-39))/(len(s)-39)])
                full.append([run,acc,len(s),m['editDistance'],sub,int(translate(region)==target+'*'),
                        int(q[a-20:a+145] in s),int(q[551:591] in s),top,whole[A2],
                        min(dist for t,dist in whole.items() if t!=A2)])
    out.mkdir(exist_ok=True,parents=True)
    for fn,t,f in [
        ('exact',rows,'run reference flank exact uniqueStrings withStart withFirst withStartAndFirst within3A2'),
        ('closest',full,'run query bp distance mismatches predictsA2 exactPair exactFirst nearest distanceA2 distanceOther'),
        ('bridge',matched,'run flank candidates exact extraNine deletion bestCanonical altGapMin altGapMax delGapMin delGapMax maxCanonical full12'),
        ('retention',gaps,'run bp canonicalDist retainedDist acrossRetained'),
        ('spans',quality,'run bp codingEdits begin end readToReferenceEdits fromBase throughExclusive share40'),
        ('overview',runs,'run gsm assignments EdaCandidates EdaRecords UchlCandidates UchlRecords Eda earlierShort withStart Uchl1 canonical extraNine')]:
        pd.DataFrame(t,columns=f.split()).to_csv(out/(fn+'.csv'),index=False)


if __name__=='__main__':inspect(*map(Path,sys.argv[1:3]))
