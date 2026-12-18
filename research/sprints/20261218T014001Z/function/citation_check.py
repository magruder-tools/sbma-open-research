"""X05. Open citation crosswalk. Record corpus identifiers, not paper text.
Only the relative cache files created by this script are used to rerun.
"""
import json,re,hashlib,csv,sys
from urllib.request import urlopen
from pathlib import Path

SEARCH="https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
END="&format=json&pageSize=1000"
DOI="10.1038/s41467-023-36186-9"
def get(k,u,cache):
    p=cache/(k+".json")
    if not p.exists():
        with urlopen(u,timeout=60) as a: b=a.read()
        json.loads(b)
        p.write_bytes(b)
    return json.loads(p.read_text())

def main(cache,out):
    cache.mkdir(exist_ok=True,parents=True)
    out.mkdir(exist_ok=True,parents=True)
    ee=get('epexact',SEARCH+'%22GSE193539%22'+END,cache)
    print('exact in Europe PMC',ee['hitCount'],[i.get('pmcid') for i in ee['resultList']['result']])
    ep=get('epcite',SEARCH+'CITES%3A36746939_MED'+END,cache)['resultList']['result']
    key=get('oa','https://api.openalex.org/works/https://doi.org/'+DOI,cache)['id'].split('/')[-1]
    oa=get('oacit','https://api.openalex.org/works?filter=cites:'+key+'&per-page=200&select=id,title,doi,ids,publication_year,is_retracted,open_access',cache)['results']
    oc=get('opencitations','https://api.opencitations.net/index/v2/citations/doi:'+DOI,cache)
    ss=get('s2','https://api.semanticscholar.org/graph/v1/paper/DOI:'+DOI+'/citations?fields=title,year,externalIds,contexts&limit=100',cache)['data']
    print('ep,oa,oc,ss indexed records',len(ep),len(oa),len(oc),len(ss))
    records={}
    def add(doi,db,mid='',cid=''):
        k=doi.removeprefix('https://doi.org/').lower()
        d=records.setdefault(k,dict(doi=k,id=mid,pmc=cid,EuropePMC=0,OpenAlex=0,OpenCitations=0,SemanticScholar=0))
        d[db]+=1
    for x in ep:add(x['doi'],'EuropePMC',x['id'],x.get('pmcid',''))
    for x in oa:add(x['doi'],'OpenAlex')
    for x in oc:
        ids=dict(j.split(':',1) for j in x['citing'].split())
        if 'doi' in ids:k=ids['doi']
        else:k,=[d['doi'] for d in records.values() if d['id']==ids['pmid']]
        add(k,'OpenCitations')
    for x in ss:add(x['citingPaper']['externalIds']['DOI'],'SemanticScholar')
    print('union DOIs',len(records))
    with (out/'citations.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(next(iter(records.values()))))
        wr.writeheader()
        for k in sorted(records):wr.writerow(records[k])
    with (out/'texts.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['PMC','sha256_JATS','GSE193539_in_text','matched_references','direct_reference_tags'])
        from bs4 import BeautifulSoup
        for cid in sorted(x['pmc'] for x in records.values() if x['pmc']):
            p=cache/(cid+'.xml')
            if not p.exists():
                for u in ['https://pmc-oa-opendata.s3.amazonaws.com/'+cid+'.1/'+cid+'.1.xml',
                          'https://www.ebi.ac.uk/europepmc/webservices/rest/'+cid+'/fullTextXML']:
                    try:
                        with urlopen(u,timeout=45) as a:b=a.read()
                        if b'<article' in b:p.write_bytes(b);break
                    except OSError:continue
            if not p.exists():print(cid,'unavailable');continue
            soup=BeautifulSoup(p.read_bytes(),'xml')
            refs=[r['id'] for r in soup.find_all('ref') if re.search('36186-9|36746939|Prakasam|LSD1/PRMT6|9902531',r.get_text(),re.I)]
            tags=[x for x in soup.find_all('xref') if x.get('rid','') in refs]
            wr.writerow([cid,hashlib.sha256(p.read_bytes()).hexdigest(),'GSE193539' in soup.get_text(),','.join(refs),len(tags)])
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
