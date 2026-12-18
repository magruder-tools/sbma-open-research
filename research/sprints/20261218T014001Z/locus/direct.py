"""Check the original XLSX cells independently of openpyxl. Optionally verify the coding allele."""
import sys,re,zipfile,collections,json
from xml.etree import ElementTree as E
from pathlib import Path
import requests

def rows(z,num,ss):
    with z.open(f'xl/worksheets/sheet{num}.xml') as f:
        for _,e in E.iterparse(f,events=['end']):
            if not e.tag.endswith('}row'):continue
            i=int(e.attrib['r'])
            row={}
            for c in e.findall('{*}c'):
                k=re.sub('[0-9]','',c.attrib['r'])
                v=c.findtext('{*}v')
                if v is None:continue
                row[k]=ss[int(v)] if c.get('t')=='s' else v
            yield i,row
            e.clear()

def workbook(book):
    with zipfile.ZipFile(book) as z:
        ss=[''.join(s.itertext()) for s in E.fromstring(z.read('xl/sharedStrings.xml'))]
        for n in [5,6]:
            tab=collections.Counter()
            xs=set()
            xp=set()
            an=set()
            eda=set()
            u=set()
            for i,r in rows(z,n,ss):
                if i==3:assert [r[k] for k in ('E','S','AB')]==['SNP','PAV','VEP_ensembl_Consequence']
                if i<=3 or not r.get('E'):continue
                x=r['E'].startswith('chrX:')
                if x:xs.add(r['E']);xp.add(r['B'])
                elif r['E'].startswith('chr'):an.add(r['E'])
                tab[('X' if x else 'else',r.get('S','blank'),r.get('AB','blank')=='NA')]+=1
                if r['B']=='OID21451':
                    eda.add(r['A']);u.add(r['U'])
                    if r['E']=='chrX:66605144:C:T':
                        print('ST5',i,[(k,r.get(k)) for k in ['A','B','C','E','G','J','K','S','U','AB']])
                if not re.fullmatch(r'chr(X|[0-9]+):[0-9]+:[ACGT]+:[ACGT]+', r['E']) or not r.get('U','').isdigit():print('check',n,i,str(r.get('B'))[:15],str(r.get('E'))[:38],r.get('U'))
            print('ST',n-1,'X variants, X assays, non-X variants',len(xs),len(xp),len(an),'PAV / VEP NA',dict(sorted(tab.items())))
            if eda:print('EDA2R',sorted(eda),u)
    return

QUERIES={
 'edaseq':'sequence/id/ENST00000253392?type=cds;',
 'edagen':'sequence/region/human/X:66605143..66605145:1?',
 'edam':'map/cds/ENST00000253392/169..171?',
 'edavep':'vep/human/region/X:66605144-66605144:1/T?',
 'arvep':'vep/human/region/X:67545785-67545785:1/A?',
 'argene':'lookup/symbol/homo_sapiens/AR?',
 'arseq':'sequence/region/human/X:67545001..67546000:1?'
}

def consequence(cache):
    d={}
    for k,path in QUERIES.items():
        out=Path(cache)/(k+'.json')
        if not out.exists():
            out.parent.mkdir(exist_ok=True,parents=True)
            r=requests.get('https://rest.ensembl.org/'+path+'content-type=application/json',timeout=30)
            r.raise_for_status()
            out.write_bytes(r.content)
        d[k]=json.loads(out.read_text())
    for k,t in [('edavep','ENST00000253392'),('arvep','ENST00000374690')]:
        c=next(i for i in d[k][0]['transcript_consequences'] if i['transcript_id']==t)
        print(k,t,c['consequence_terms'],c['codons'],c['amino_acids'],c['protein_start'])
    print('mapping',d['edam'])
    ref=d['edaseq']['seq'][168:171]
    m=d['edam']['mappings'][0]
    assert (m['start'],m['end'],m['strand'])==(66605143,66605145,-1)
    def rev(s):
        return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    g=d['edagen']['seq']
    assert g=='TCT' and rev(g)==ref=='AGA' and rev('TTT')=='AAA'
    print('EDA2R codon 57, C>T on the forward strand',ref,'to',rev('TTT'))
    print('canonical',[(i['transcript_id'],i.get('amino_acids'),i.get('protein_start'))
                       for i in d['edavep'][0]['transcript_consequences'] if i['transcript_id']=='ENST00000374719'])
    u=Path(cache)/'unip.json'
    if not u.exists():
        r=requests.get('https://rest.uniprot.org/uniprotkb/Q9HAV5.json',timeout=30)
        r.raise_for_status()
        u.write_bytes(r.content)
    q=json.loads(u.read_text())
    print('UniProt Q9HAV5',q['entryAudit'])
    for f in q['features']:
        loc=f['location']
        a,b=loc['start'].get('value'),loc['end'].get('value')
        if a and b and a<=57<=b and f['type'] in ('Natural variant','Repeat','Topological domain','Disulfide bond'):
            print(f['type'],a,b,f.get('description'),f.get('alternativeSequence',{}))
    print('AR gene',d['argene']['start'],d['argene']['end'])
    print('AR CAG runs',[(67545001+m.start(),67545000+m.end(),len(m[0])//3)
                         for m in re.finditer('(?:CAG){4,}',d['arseq']['seq'])])

if __name__=='__main__':
    workbook(sys.argv[1])
    if len(sys.argv)>2:consequence(sys.argv[2])
