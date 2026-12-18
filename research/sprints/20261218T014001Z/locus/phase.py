"""Public phase 3 chrX non-PAR LD check. Only pooled summaries leave memory.
Use public, unrestricted 1000 Genomes Project reference data only.
"""
import gzip,struct,math,zlib
import collections as C
import requests

BASE='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
VCF=BASE+'ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz'
PANEL=BASE+'integrated_call_samples_v3.20130502.ALL.panel'
# GRCh37 position and forward REF ALT (IDs checked in Ensembl GRCh37).
SITES={6152:(66765627,'G','A'),1385699:(65824986,'C','T'),
       5919162:(65865645,'T','G'),5918598:(65512335,'T','A'),
       73221564:(65954295,'C','T'),2497935:(66664266,'A','G'),
       962458:(66745964,'A','G'),12007229:(66748355,'C','A'),
       12396249:(66777066,'G','A')}
GROUPS=['ALL','AFR','AMR','EAS','EUR','SAS']


def ranged(session,a,b):
    r=session.get(VCF,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=90)
    with r:
        r.raise_for_status()
        assert r.status_code==206 and r.headers.get('Content-Range')==f'bytes {a}-{b}/1908425030'
        buf=r.content
    assert len(buf)==b-a+1
    return buf


def lines(buf):
    """Check BGZF block CRCs. Return complete lines only."""
    off=0
    pending=b''
    while off+18<=len(buf):
        assert buf[off:off+4]==b'\x1f\x8b\x08\x04' and buf[off+12:off+14]==b'BC'
        end=off+1+struct.unpack_from('<H',buf,off+16)[0]
        if end>len(buf):break
        pending+=zlib.decompress(buf[off:end],31)
        off=end
        chunks=pending.split(b'\n')
        pending=chunks.pop()
        yield from chunks


def linindex(session):
    r=session.get(VCF+'.tbi',timeout=30)
    r.raise_for_status()
    d=gzip.decompress(r.content)
    assert d[:4]==b'TBI\x01' and struct.unpack_from('<8i',d,4)==(1,2,1,2,0,35,0,2) and d[36:38]==b'X\x00'
    i=42
    for _ in range(struct.unpack_from('<i',d,38)[0]):
        i+=8+struct.unpack_from('<i',d,i+4)[0]*16
    n=struct.unpack_from('<i',d,i)[0]
    return [v>>16 for v in struct.unpack_from('<'+str(n)+'Q',d,i+4)]


def haplotypes():
    with requests.Session() as sess:
        offset=linindex(sess)
        r=sess.get(PANEL,timeout=30)
        r.raise_for_status()
        p={k:(pop,grp,sex) for k,pop,grp,sex in
           (s.split()[:4] for s in r.content.splitlines()[1:] if s.strip())}
        header=next(x for x in lines(ranged(sess,0,131071)) if x.startswith(b'#CHROM\t'))
        ids=header.split(b'\t')[9:]
        assert len(ids)==len(p)==2504 and set(ids)==set(p)
        pop,region,sex=zip(*(tuple(w.decode() for w in p[k]) for k in ids))
        assert set(sex)=={'male','female'}
        pos={v[0]:rs for rs,v in SITES.items()}
        spans=[]
        for k in sorted(set((x-1)>>14 for x in pos)):
            a=offset[k]
            b=offset[k+1]+131071
            if spans and a<=spans[-1][1]:spans[-1][1]=b
            else:spans.append([a,b])
        variants={}
        for a,b in spans:
            for line in lines(ranged(sess,a,b)):
                if not line.startswith(b'X\t'):continue
                loc=int(line.split(b'\t',2)[1])
                if loc not in pos:continue
                rs=pos[loc]
                fields=line.decode().split('\t')
                if tuple(fields[3:5])!=SITES[rs][1:]:continue
                assert fields[6]=='PASS' and fields[8]=='GT' and len(fields)==9+len(ids)
                assert fields[2] in ('.','rs'+str(rs))
                assert rs not in variants
                gt=[g.split('|') for g in fields[9:]]
                assert all(len(x)==(2 if s=='female' else 1) and set(x)<=set('01') for x,s in zip(gt,sex))
                variants[rs]=gt
        if set(variants)!=set(SITES):
            raise ValueError('No complete match at '+','.join(str(rs) for rs in set(SITES)-set(variants)))
    return [(region[k],pop[k],s,{rs:int(v[k][c]) for rs,v in variants.items()})
            for k,s in enumerate(sex) for c in range(2 if s=='female' else 1)]


def cross(h,x,y,center=None):
    m=C.defaultdict(lambda:[0,0,0,0])
    for g,p,s,v in h:
        k={'region':g,'panel':p,'panel_sex':(p,s),None:None}[center]
        m[k][2*v[x]+v[y]]+=1
    xx=xy=yy=0
    for (n00,n01,n10,n11) in m.values():
        n=n00+n01+n10+n11
        xx+=(n10+n11)*(n00+n01)/n
        xy+=(n11*n00-n10*n01)/n
        yy+=(n11+n01)*(n00+n10)/n
    return xx,xy,yy


def stats(h,x,y,center=None):
    xx,xy,yy=cross(h,x,y,center)
    r=xy/math.sqrt(xx*yy) if xx*yy else float('nan')
    return r,r*r,xy/xx if xx else float('nan')


def fixed(v):
    return f'{v:.6f}'


def run(h):
    pairs=[(6152,u) for u in [1385699,5919162,5918598,73221564]]
    pairs+=[(1385699,5919162),(5918598,73221564)]
    pairs+=[(x,1385699) for x in list(SITES)[5:]]
    print('subset\tgroup\tn_chr\tx\ty\tf_x\tf_y\tr\tr_squared\tdelta_y\tr_within_panel\tr2_within_panel\tdelta_within_panel')
    for samp in ['phased','male']:
        for group in GROUPS:
            w=[row for row in h if (samp=='phased' or row[2]=='male') and (group=='ALL' or row[0]==group)]
            for x,y in pairs:
                fx,fy=[sum(v[t] for _,_,_,v in w) for t in [x,y]]
                if min(fx,fy,len(w)-fx,len(w)-fy)<10:continue
                print(samp,group,len(w),x,y,*[fixed(a) for a in (fx/len(w),fy/len(w),*stats(w,x,y),*stats(w,x,y,'panel'))],sep='\t')


if __name__=='__main__':
    run(haplotypes())
