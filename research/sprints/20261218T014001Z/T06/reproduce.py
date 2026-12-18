"""Fall event vs person counts. Python 3.10+, no local participant data."""
import argparse,csv,json,subprocess,re
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile
P=Path(__file__).resolve().parent
S1='https://pmc-oa-opendata.s3.amazonaws.com/PMC4531056.1/acn30002-0739-sd4.docx'
DATA='https://pmc-oa-opendata.s3.amazonaws.com/PMC4531056.1/acn30002-0739-sd6.docx'
REANALYSIS='https://pmc.ncbi.nlm.nih.gov/articles/PMC12195735/'
CT='https://clinicaltrials.gov/api/v2/studies/'
def get(url):
    with urlopen(url,timeout=75) as f:
        return f.read()
def doc(raw):
    with ZipFile(BytesIO(raw)) as archive:
        return ET.fromstring(archive.read('word/document.xml'))
def check(stretch,exercise,reanalysis):
    tree=doc(get(S1))
    # ElementTree.iter wildcard expansion varies by Python, use findall.
    cells=lambda tr:[' '.join(''.join(t.text or '' for t in td.findall('.//{*}t')).split())
                     for td in tr.findall('./{*}tc')]
    table=[cells(row) for row in tree.findall('.//{*}tr')]
    header=next(row for row in table if 'Stretching' in ' '.join(row))
    falls=next(row for row in table if row[0].strip()=='Falls')
    for j,row in enumerate((stretch,exercise),1):
        assert 'n='+row['n'] in header[j]
        assert falls[j].startswith(row['people_with_fall']+' ('+row['episodes']+')')
    raw=doc(get(DATA))
    body=' '.join(' '.join(p.text or '' for p in raw.findall('.//{*}t')).split())
    assert 'every one to two weeks' in body and 'weekly exercise progress sheets' in body
    html=get(REANALYSIS).decode()
    plain=' '.join(re.sub('<[^>]*>',' ',html).split())
    r=reanalysis
    assert f"{r['one']} subjects fell once, {r['two']} fell twice, and {r['three']} fell three times" in plain
    assert 'NCT01369901' in plain
    assert not json.loads(get(CT+'NCT01369901'))['hasResults']
    data=json.loads(get(CT+'NCT06411912'))
    results=data['resultsSection']
    ae=results['adverseEventsModule']
    terms=ae['seriousEvents']+ae['otherEvents']
    assert [len(ae[k]) for k in ('seriousEvents','otherEvents')]==[6,119]
    assert str(ae['frequencyThreshold'])=='0'
    assert not any('fall' in item['term'].casefold() for item in terms)
    assert len(set(t['term'].casefold() for t in terms))==124
    outcomes=results['outcomeMeasuresModule']['outcomeMeasures']
    assert len(outcomes)==14 and not any('fall' in t['title'].casefold() for t in outcomes)
    print('NIH public tables, protocol text, falls publication and registries checked.')

def check_ctis():
    with (P/'ctis_sources.csv').open() as f:
        for d in csv.DictReader(f):
            stem=d['search_stem']
            if not stem: continue # image-only protocol and synopsis require visual inspection
            doc_url=json.loads(get(d['ctis_document']))['url']
            raw=get(doc_url)
            pages=subprocess.run(['pdftotext','-layout','-','-'],input=raw,capture_output=True,check=True).stdout.decode().split('\f')
            assert sum(len(x) for x in pages)>3000
            hits=[j+1 for j,p in enumerate(pages) if stem in p.casefold()]
            assert hits==([1,2,3,5] if 'guide' in d['item'] else []),d['item']
            print(d['item'], 'pages with search stem',hits)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--online',action='store_true')
    parser.add_argument('--ctis',action='store_true')
    args=parser.parse_args()
    with (P/'counts.csv').open() as f:
        stretch,exercise,later=csv.DictReader(f)
    if args.online: check(stretch,exercise,later)
    if args.ctis: check_ctis()
    n,k,e=[sum(int(x[col]) for x in [stretch,exercise]) for col in ('n','people_with_fall','episodes')]
    freq=[int(later[i]) for i in ('one','two','three')]
    assert k==sum(freq)==int(later['people_with_fall']) and n==int(later['n'])
    episodes=sum(i*v for i,v in enumerate(freq,1))
    def max_for_group(size):
        # Fill from the largest of the three frequency categories, keeping only totals.
        total=0
        for times in (3,2,1):
            take=min(freq[times-1],size)
            total+=take*times
            size-=take
        return total
    with (P/'comparison.csv').open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['group','people','fallers','2015_episodes','min_2025_episodes_if_same_fallers',
                      'max_2025_episodes_if_same_fallers','minimum_extra_2015_episodes'])
        for label,ng,kg,eg in [(r['group'],int(r['n']),int(r['people_with_fall']),int(r['episodes']))
                               for r in [stretch,exercise]]+[('all',n,k,e)]:
            hi=max_for_group(kg)
            out.writerow([label,ng,kg,eg,episodes-max_for_group(k-kg),hi,max(0,eg-hi)])
    print('People with a fall:',k,'of',n,'Episodes:',e,'and',episodes)
if __name__=='__main__':main()
