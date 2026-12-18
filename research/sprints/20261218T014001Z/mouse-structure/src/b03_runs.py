"""B03. Cross-check raw archive sequencing metadata by arm, with no inferred run dates."""
from common import *
import csv,gzip
GEO='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264689/matrix/GSE264689_series_matrix.txt.gz'
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1103808&result=read_run&fields=run_accession,experiment_accession,sample_accession,library_name,library_strategy,read_count,base_count,instrument_model,first_public&format=tsv'
def get(url,p):
    if not p.exists():
        with urllib.request.urlopen(url,timeout=60) as r:
            p.write_bytes(r.read())
    return p
def main(a):
    f=get(GEO,a.inputs/'GSE264689_series_matrix.txt.gz')
    with gzip.open(f,'rt') as r:
        for line in r:
            if line.startswith('!Sample_title'):titles=next(csv.reader([line],delimiter='\t'))[1:]
            if line.startswith('!Sample_geo_accession'):accessions=next(csv.reader([line],delimiter='\t'))[1:]
    runs=pd.read_csv(get(ENA,a.inputs/'PRJNA1103808.tsv'),sep='\t')
    runs['title']=runs.library_name.map(dict(zip(accessions,titles)))
    assert runs.title.notna().all() and len(runs)==21
    runs['group']=runs.title.str.split(',').str[:2].str.join(',').map({'AR113Q, 26W':'26_M','AR113Q, 52W':'52_M',
                              'WT, 26W':'26_W','WT, 52W':'52_W','AR113Q-ASO, 52W':'52_ASO'})
    assert runs.group.notna().all()
    runs['bases_per_archived_read']=runs.base_count/runs.read_count
    write(a,'B03_run_crosswalk',runs.sort_values('library_name'))
    qc=pd.read_csv(a.out/'B03_mouse_qc.tsv',sep='\t')
    arms=qc[qc.subset=='all'].groupby('group').agg(n_mice=('animal','size'),n_nuclei=('nuclei','sum'),
                UMI=('total_UMI','sum'),median_mouse_nuclei=('nuclei','median'),median_of_median_UMI=('median_UMI','median'),
                median_of_median_genes=('median_genes','median'))
    reads=runs.groupby('group').agg(archived_reads=('read_count','sum'),n_libraries=('library_name','size'),
                                    min_reads=('read_count','min'),max_reads=('read_count','max'))
    z=arms.join(reads);z['reads_per_retained_nucleus']=z.archived_reads/z.n_nuclei
    z['corrected_UMI_per_retained_nucleus']=z.UMI/z.n_nuclei
    write(a,'B03_group_qc',z.reset_index())
if __name__=='__main__':main(args())
