"""L09. Independently defined filtration, creatinine and cystatin controls."""
import sys,collections,re,hashlib
from pathlib import Path
import numpy as np
import openpyxl,pandas as pd
from scipy import stats
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'profiles'))
from sumdata import Oxford,names

SHA={
    '41467_2021_24491_MOESM4_ESM.xlsx':'9b6297059a5ad8f2c0ea322a377a2df694aed505c327476dd6da44687addd33f',
    '41467_2021_24491_MOESM7_ESM.xlsx':'ebc6d1bcc598e4e0f5a4a06c25d6ea14b5fe6374be59c37b3604635dc6b22b39',
    'NIHMS2218913-supplement-3.xlsx':'ed75af2a2d4c130acc26c0a7ef1c95145315defed5162b60cc8b307de30de462'
}


def books(folder):
    for name,sha in SHA.items():
        p=Path(folder)/name
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        yield openpyxl.load_workbook(p,read_only=True,data_only=True)


def sources(folder):
    b,c,h=books(folder)
    first=list(b.worksheets[0].values)[4:]
    support=list(c.worksheets[0].values)[4:]
    assert len(first)==len(support)==424
    out=[]
    for i,(r,s) in enumerate(zip(first,support),5):
        assert (r[0],r[2],r[7],r[8])==(s[0],s[1],s[2],s[3])
        cys=r[10]*s[6]>0 and s[8]<.05
        bun=r[10]*s[11]<0 and s[13]<.05
        assert (cys,bun,cys or bun)==tuple(z=='yes' for z in s[15:18])
        group={(True,True):'dual',(True,False):'cysOnly',(False,True):'bunOnly',(False,False):'neither'}[cys,bun]
        out.append(dict(study='SD2',line=i,rs=r[2],chrom=int(r[3]),bp=int(r[4]),ea=r[7],oa=r[8],label=r[6],
            effect=r[10],effect_ckd=r[23],ckdse=r[24],effect_ukb=r[16],direction=-np.sign(r[10]),
            f=r[9],fuk=r[15],fcyst=s[5],fbun=s[10],group=group))
    a=pd.DataFrame(out)
    print('support',a.group.value_counts().to_dict(),'nonpositive agreement CKD,UKB',
          sum(a.effect*a.effect_ckd<=0),sum(a.effect*a.effect_ukb<=0))
    for z in ['f','fuk']:
        for v in ['fcyst','fbun']:
            print(z,v,'direct,complement .025',sum(abs(a[z]-a[v])<.025),sum(abs(a[z]+a[v]-1)<.025))
    # Use final ST3 list. Require an allele-specific estimate in ST7 or ST9.
    refs={r[1]:(r[0],r[2],r[3]) for r in list(h.worksheets[2].values)[1:]}
    assert len(refs)==100
    print('ST1 classes',collections.Counter(r[4] for r in list(h.worksheets[0].values)[1:]))
    print('ST3 classes',collections.Counter(r[1] for r in refs.values()))
    for n,group,refclass in [(7,'creatSpec','Creatinine-specific'),(9,'cystSpec','Cystatin-specific')]:
        for i,r in enumerate(h.worksheets[n-1].iter_rows(min_row=4,max_col=3,values_only=True),4):
            if not re.fullmatch('rs[0-9]+_[ACGT]+',str(r[0]).strip()):continue
            rs,ea=r[0].strip().split('_')
            locus,g,gene=refs[rs]
            assert g==refclass
            loc,x,y=locus.split('_')
            chrom,pos=map(int,loc.split(':'))
            if ea not in (x,y):
                print('ST internal mismatch omitted',n,i,rs,locus,ea)
                continue
            out.append(dict(study='ST'+str(n),line=i,rs=rs,chrom=chrom,bp=pos,ea=ea,oa=y if ea==x else x,label=gene,
                            effect=r[1],direction=np.sign(r[1]),group=group))
    return pd.DataFrame(out)


def locate(a,need):
    # Match identifiers without reference to the protein effects.
    found=collections.defaultdict(list)
    for j in range((a.nvar+65535)//65536):
        ids=a.col('rs_id',j)
        hits=[(k,name) for k,name in enumerate(ids) if name in need]
        if not hits:continue
        cols={c:a.col(c,j) for c in ['pos','a1','a2','eaf']}
        for k,name in hits:
            i=j*65536+k
            found[name].append(dict(idx=i,chrom=int(a.chr[i])+1,bp=int(cols['pos'][k]),
                a1=cols['a1'][k],a2=cols['a2'][k],af=float(cols['eaf'][k])))
    return found


def match(a,leads,verbose=True):
    raw=locate(a,set(leads.rs))
    matches=[]
    report=collections.Counter()
    for r in leads.to_dict('records'):
        v=raw[r['rs']]
        key=r['group']
        report[(key,'attempt')]+=1
        if not v:
            report[(key,'absent')]+=1
            continue
        w=[t for t in v if t['chrom']==r['chrom'] and t['bp']==r['bp']]
        if not w:
            report[(key,'pos')]+=1
            continue
        u=[t for t in w if {t['a1'],t['a2']}=={r['ea'],r['oa']}]
        if len(u)!=1:
            report[(key,'allele')]+=1
            continue
        h=u[0]
        report[(key,'ok')]+=1
        mult=1 if h['a1']==r['ea'] else -1
        matches.append(dict(r,**h,flip=mult,sign=mult*r['direction'],
            freq=h['af'] if mult==1 else 1-h['af'],pal={r['ea'],r['oa']} in ({'A','T'},{'C','G'})))
    print('match',dict(sorted(report.items())),flush=True)
    d=pd.DataFrame(matches)
    if not len(d):return d
    p=d[d.study=='SD2'].copy()
    if verbose:
        print('duplicate entries per series',d.duplicated(['study','rs']).sum(),d.duplicated(['group','idx']).sum())
        print('overlap across lists',sum(d.duplicated('rs')))
        for c in ['f','fuk','fcyst','fbun']:
            print(c,'n,within .025,complement .025,direct gap >.10,median',
                  len(p),sum(abs(p[c]-p.freq)<.025),sum(abs(p[c]+p.freq-1)<.025),sum(abs(p[c]-p.freq)>.1),np.median(abs(p[c]-p.freq)))
        print('palindromic pairs',d.groupby('group').pal.sum().to_dict())
        print('UMOD',p[(p.chrom==16)&p.bp.between(18000000,23000000)].rs.to_list())
        print('chunks',collections.Counter(d.idx//1048576))
    return d


if __name__=='__main__':
    leads=sources(sys.argv[1])
    match(Oxford('p',sys.argv[2]),leads)
