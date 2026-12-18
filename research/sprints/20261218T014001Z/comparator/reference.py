"""X01, X02. Read external mouse profiles. No individual human data."""
from pathlib import Path
import collections, csv, gzip, hashlib, io, re, sys, tarfile
from urllib.request import urlopen
import numpy as np
import pandas as pd

DIR = Path(__file__).resolve().parent
def fetch(folder, manifest='inputs.csv'):
    folder.mkdir(parents=True, exist_ok=True)
    for row in csv.DictReader((DIR / manifest).open()):
        path = folder / row['file']
        if not path.exists():
            with urlopen(row['url'], timeout=170) as r:
                buf = r.read()
            if hashlib.sha256(buf).hexdigest() != row['sha256']:
                raise ValueError('Changed download ' + path.name + '. Review file and provenance.')
            path.write_bytes(buf)
        if hashlib.sha256(path.read_bytes()).hexdigest() != row['sha256']:
            raise ValueError('Changed input ' + path.name)

def make_map(folder):
    """Use annotated protein-coding status and union of all annotated exons as a proxy length."""
    mp, ge = {}, {}
    intervals = collections.defaultdict(list)
    gene = re.compile('gene_id "([^"]+)"')
    tr = re.compile('transcript_id "([^"]+)"')
    with gzip.open(folder/'Mus_musculus.GRCm38.102.gtf.gz','rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            chrom, _, typ, a, b, _, _, _, tags = line.rstrip('\n').split('\t')
            if typ not in {'gene','transcript','exon'}:
                continue
            g = gene.search(tags)[1]
            if typ=='transcript':
                t = tr.search(tags)[1]
                assert mp.setdefault(t,g)==g
            elif typ=='gene':
                fields = dict(re.findall(r'(\w+) "([^"]+)"',tags))
                assert g not in ge
                ge[g] = (fields.get('gene_name',''),chrom,fields['gene_biotype'])
            else:
                intervals[g].append((int(a)-1,int(b)))
    def union(rr):
        k = length = 0
        for start, stop in sorted(rr):
            length += max(0,stop-max(start,k))
            k = max(k,stop)
        return length
    x = pd.DataFrame.from_dict(ge, orient='index',columns=['symbol','chr','biotype'])
    x['length'] = [union(intervals[g]) for g in x.index]
    return mp, x

def import_221480(folder,mp):
    """NO extraction of untrusted archive paths. Only quant.sf in memory."""
    allq, info = {}, []
    meta = (folder/'GSE221480.samples.txt').read_text()
    titles = dict(re.findall(r'\^SAMPLE = (\w+)\n!Sample_title = ([^\n]+)',meta))
    with tarfile.open(folder/'GSE221480_RAW.tar') as a:
        for item in a:
            gsm = item.name.split('_')[0]
            title = titles[gsm]
            geno,age = title.split()[1:3]
            assert geno in ('WT','AR100Q') and age in ('1month','2months')
            assert ('100Q' in item.name)==(geno=='AR100Q') and (('_1M_' if age=='1month' else '_sal_') in item.name)
            group = ('young' if age=='1month' else 'mid')+ ('WT' if geno=='WT' else 'Mut')
            with tarfile.open(fileobj=a.extractfile(item),mode='r:gz') as b:
                (entry,) = [z for z in b if z.name.endswith('/quant.sf')]
                x = pd.read_csv(b.extractfile(entry),sep='\t',index_col='Name',usecols=['Name','NumReads'])
            c = x.NumReads
            assert c.index.is_unique and c.ge(0).all()
            gene = c.index.map(mp)
            summed = c.groupby(gene).sum()
            info.append([group,len(c),pd.notna(gene).sum(),len(summed),summed.sum()/c.sum()])
            allq[group+'.'+gsm] = summed
    q = pd.DataFrame(allq)
    assert q.notna().all().all() and q.shape[1]==15
    return q,pd.DataFrame(info,columns=['group','input_tx','mapped_tx','genes','fraction'])

def stable(x):
    x.index = x.index.str.split('.',regex=False).str[0]
    assert x.ge(0).all().all() and x.index.str.startswith('ENSMUSG').all()
    # Count each unambiguous identifier once.
    return x[~x.index.duplicated(keep=False)]

def raw(folder,gs):
    (file,) = folder.glob('GSE'+str(gs)+'_*[Rr]aw*gz')
    return pd.read_csv(file,sep='\t',index_col=0)

def core(folder,mp):
    """Keep untransformed counts until the gene universe has been fixed."""
    q,info = import_221480(folder,mp)
    x = raw(folder,193539)
    assert ' '.join(x.columns) == 'EHX_S25 EHY_S26 EHZ_S27 EIA_S28 EIC_S30 EID_S31 EIE_S32 EIG_S34 EIH_S35 EII_S36 EIJ_S37 EIK_S38'
    a = raw(folder,202787)
    a = a.loc[~a.index.str.startswith('__')]  # HTSeq counters
    sets = dict(W=x.iloc[:,:4], D=x.iloc[:,4:7], T=x.iloc[:,7:])
    for sex in 'MF':
        labels = [sex+str(i) for i in (1,3,5,7,9,11)]
        assert all('_VEH '+l+'\n' in (folder/'GSE202787.txt').read_text() for l in labels)
        sets[sex+'veh'] = a[labels]
    for g in ('youngWT','midWT','youngMut','midMut'):
        sets[g] = q.filter(regex='^'+g+r'\.')
    assert [b.shape[1] for b in sets.values()]==[4,3,5,6,6,4,4,4,3]
    return {k:stable(v.copy()) for k,v in sets.items()},info

def extra(folder):
    d = {}
    for number,nm in [(166655,'TA'),(185977,'BMP')]:
        frame = raw(folder,number).drop(columns='GeneName')
        for k,part in [('WT','_WT_'),('Mut','_B_'),('A','_A_')]:
            v = frame.filter(like=part)
            assert v.shape[1] >=2
            d[nm+k]=stable(v.copy())
    meta=(folder/'GSE305395.samples.txt').read_text()
    key = {lib:title for (title,lib) in re.findall(r'!Sample_title = ([^\n]+)[\s\S]*?!Sample_description = Library name: ([^\n]+)',meta)}
    for file in sorted(folder.glob('GSE305395*.csv.gz')):
        frame=pd.read_csv(file,index_col='gene_id',low_memory=False).iloc[:,3:]
        frame = frame[frame.index.str.startswith("ENSMUSG")]  # exclude non-mouse reporter rows
        for pat in ('WT','AR113Q','ASO'):
            cols=[c for c in frame if pat in key[c]]
            if cols:
                age=key[cols[0]].split('-')[0]
                assert all(key[c].startswith(age+'-') for c in cols)
                d['KI'+age+pat]=stable(frame[cols].copy())
    assert len(d)==13
    return d

def books(folder):
    a = folder/'amirdata.xlsx'
    def sheet(k):
        tab = pd.read_excel(a,sheet_name=k)
        g='ensembl_gene_id'
        value='rescued_condition' if k==3 else 'log2FoldChange'
        x=tab[[g,value]].dropna().drop_duplicates()
        assert x[g].is_unique
        return x.set_index(g)[value]
    r=sheet(3).to_frame('type')
    r['disease']=sheet(0)
    r['treatment']=sheet(2)
    assert len(r)==674 and (r.type=='Totally rescued').sum()==285
    assert (r.disease*r.treatment<0).all()
    return r
