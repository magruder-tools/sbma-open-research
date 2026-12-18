"""Join public NCBI SRA source file names to the archive and check standard correction links."""
from archive import *
from xml.etree.ElementTree import parse
from zipfile import ZipFile
from io import BytesIO
import openpyxl
BASE='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM'
def main(a):
    paths={'sra_ids.json':BASE+'esearch.fcgi?db=sra&term=PRJNA796563&retmode=json',
           'geosearch_series.json':BASE+'esearch.fcgi?db=gds&term=%28%28LSD1%20AND%20PRMT6%29%20OR%20%22GSE193539%22%29%20AND%20gse%5BEntry%20Type%5D&retmode=json',
           'pubmed36746939.xml':BASE+'efetch.fcgi?db=pubmed&id=36746939&retmode=xml',
           'crossref.json':'https://api.crossref.org/works/10.1038/s41467-023-36186-9',
           's2.pdf':PMC+'2_ESM.pdf','s5.pdf':PMC+'5_ESM.pdf','source.zip':PMC+'6_ESM.zip'}
    docs=[]
    for file,url in paths.items():docs.append(fetch(url,a.inputs/file))
    ids=json.loads((a.inputs/'sra_ids.json').read_text())['esearchresult']['idlist']
    url=BASE+'efetch.fcgi?db=sra&id='+','.join(ids)+'&retmode=xml'
    docs.append(fetch(url,a.inputs/'sra_full.xml'))
    write(a.out/'record_inputs.tsv',docs)
    q=parse(a.inputs/'sra_full.xml')
    archive={z['SRR']:z for z in csv.DictReader((a.out/'archive_crosswalk_R1.tsv').open(),delimiter='\t')}
    rows=[]
    for run in q.findall('.//RUN'):
        sr=run.get('accession');row=archive[sr]
        assert run.get('alias')==row['GSM']+'_r1'
        fastq=sorted(x.get('filename') for x in run.findall('.//SRAFile') if x.get('filename').endswith('.fastq.gz'))
        assert len(fastq)==2
        rows.append(dict(run=sr,GSM=row['GSM'],matrix_match=row['nominal_column'],source_R1=fastq[0],source_R2=fastq[1]))
    write(a.out/'source_filenames.tsv',sorted(rows,key=lambda r:r['GSM']))
    src={}
    with ZipFile(a.inputs/'source.zip') as z:
        for f in z.namelist():
            if f.endswith('.xlsx') and not f.startswith('_'):
                w=openpyxl.load_workbook(BytesIO(z.read(f)),read_only=True,data_only=True)
                src[f]=w.sheetnames
    cr=json.loads((a.inputs/'crossref.json').read_text())['message']
    pm=parse(a.inputs/'pubmed36746939.xml')
    gds=json.loads((a.inputs/'geosearch_series.json').read_text())['esearchresult']
    results=dict(study_GEO_records_found=gds['idlist'],PubMed_comments=[r.attrib for r in pm.findall('.//CommentsCorrections')],
                 Crossref_relation=cr.get('relation'),Crossref_update_to=cr.get('update-to'),Crossref_updated_by=cr.get('updated-by'),
                 source_workbook_sheets=src)
    (a.out/'source_links.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':main(arguments())
