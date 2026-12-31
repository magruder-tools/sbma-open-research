"""Extract the single CC BY 4.0 Devine et al. record from the EBI public bulk distribution.
The current file may be updated in place. A digest mismatch stops the script.
"""
from pathlib import Path
import hashlib,sys,urllib.request,zlib,time,re
import xml.etree.ElementTree as et
import pandas as pd
from source import checked,save

LINK='https://ftp.ebi.ac.uk/pub/databases/pmc/preprints/PPR1081898_PPR1343875.xml.gz'
DIGEST='370027e7a0278324c09c2e61636bfb18aa97c2fecfb59a0ba88f1fec5194f737'
NAME='PPR1085645.xml'
def extract(root):
    f=Path(root)/NAME
    if not f.exists():
        dec=zlib.decompressobj(31)
        stream=b''
        width=4<<20
        for start in range(0,32<<20,width):
            last=start+width-1
            req=urllib.request.Request(LINK,headers={'Range':'bytes=%d-%d'%(start,last)})
            with urllib.request.urlopen(req,timeout=100) as r:
                assert r.status==206 and r.headers['content-range'].startswith('bytes %d-%d/'%(start,last))
                compressed=r.read(width+1)
            assert len(compressed)==width
            stream+=dec.decompress(compressed)
            while b'</article>' in stream:
                at=stream.index(b'</article>')+len(b'</article>')
                record=stream[stream.index(b'<article '):at]
                stream=stream[at:]
                if b'PPR1085645' in record[:5500]:
                    assert hashlib.sha256(record).hexdigest()==DIGEST
                    f.write_bytes(record)
                    break
            if f.exists():break
            time.sleep(.4)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==DIGEST
    article=et.parse(f)
    ids={v.get('pub-id-type'):v.text for v in article.findall('front/article-meta/article-id')}
    assert ids['doi']=='10.1101/2025.09.17.674754' and ids['archive']=='PPR1085645'
    return article

def check(root,out):
    from estimates import tables
    art=extract(root)
    body=' '.join(art.find('body').itertext())
    body=re.sub(r'\s+',' ',body)
    # Manual transcription checked against the results paragraphs, by numeric anchors.
    results=[
        ('iPSC',137,110,27,'137 DEGs'),
        ('d7',151,105,46,'151 DEGs'),
        ('d14',22,10,12,'22 DEGs'),
        ('d21',395,279,116,'395 genes'),
        ('d28',477,246,231,'477 DEGs'),
        ('d28T',3399,1923,1476,'3399 differentially expressed'),
        ('3m',9805,5129,4676,'9805 differentially expressed'),
        ('12m',9817,None,None,'9,817 DEGs'),
        ('18m',1806,None,None,'1806 DEGs')]
    t=tables(root);rows=[]
    for label,n,up,down,phrase in results:
        ix=body.index(phrase)
        if up is not None:
            assert str(up) in body[ix:ix+130] and str(down) in body[ix:ix+130] and up+down==n
        q=dict(stage=label,text_total=n,text_higher=up,text_lower=down)
        if label in t:
            d=t[label]
            q.update(csv_total=len(d),csv_higher=d.beta.gt(0).sum(),csv_lower=d.beta.lt(0).sum(),
                     csv_stable=d.valid.sum(),csv_padj_lt_05=d.padj.lt(.05).sum(),
                     csv_stable_padj_lt_05=(d.valid&d.padj.lt(.05)).sum())
        rows.append(q)
    save(out,'manuscript_counts',rows)
    keep=['CENPN PEX10 MAK SGK1 SNAI2','DUSP6 SPRED1 SPRED2 MCMBP CCND1','BABAM2 FAM107B SUOX CDC6 PDZRN3 TNS3 MED1']
    f=t['d28T'].set_index('symbol')
    test=[]
    for ann,group in zip(['androgen','MAPK','AR_regulon'],keep):
        for k in group.split():
            assert k in body
            test.append(dict(context=ann,gene=k,reported_in_file=k in f.index,
                      printed_log2fc=f.loc[k,'beta'] if k in f.index else None))
    save(out,'human_sign_check',test)

if __name__=='__main__':
    check(*sys.argv[1:])
