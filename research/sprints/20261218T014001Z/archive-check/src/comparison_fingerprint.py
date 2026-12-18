"""The same 101 RNA bases for all 27 public libraries, neutralizing the read-length difference."""
from paired_identity import *
from replication import design,REFS
import subprocess
def main(a):
    label=design(a)
    files={}
    for pp in csv.DictReader((a.out/'replication_ranges.tsv').open(),delimiter='\t'):
        if pp['start_byte']=='0':files[pp['gsm']]=pp
    assert set(label)==set(files) and len(files)==27
    samples=sorted(files)
    root=Path(__file__).resolve().parent
    out={}
    for kind,cpp in [('matched','read_fingerprint.cpp'),('markers','reporter_check.cpp')]:
        exe=(a.inputs/('check101_'+kind)).resolve()
        subprocess.run(['g++','-std=c++17','-O3',str(root/cpp),'-lz','-o',str(exe)],check=True)
        ref=str(a.inputs/'gencode.vM25.transcripts.fa.gz')
        cmd=[str(exe),ref,'short'] if kind=='matched' else [str(exe),*[str(a.inputs/k) for k in REFS],ref]
        out[kind]=a.inputs/('check101_'+kind+'.tsv')
        with out[kind].open('wb') as f, subprocess.Popen(cmd,stdout=f,stdin=subprocess.PIPE) as p:
            for i,gsm in enumerate(samples):
                r=files[gsm];data=(a.inputs/r['filename']).read_bytes()
                assert hashlib.sha256(data).hexdigest()==r['sha256']
                records=zlib.decompressobj(31).decompress(data).split(b'\n')
                n=(len(records)-1)//4;assert n==int(r['cumulative_complete_reads'])
                token=(str(i)+' ').encode()
                p.stdin.write(b''.join(token+s[:101]+b'\n' for s in records[1:4*n:4]))
                del records
            p.stdin.close()
            if p.wait()!=0:raise RuntimeError(kind)
    seq=pd.read_csv(out['matched'],index_col=0,sep='\t',keep_default_na=False)
    genes=seq.pop('gene')
    seq.columns=samples
    marks=pd.read_csv(out['markers'],sep='\t',index_col=0)
    assert np.all(marks.reads.values==seq.sum().values)
    seq=seq.drop(index=['unknown','conflict'])
    rows=[]
    for i,gsm in enumerate(samples):
        row=dict(series=label[gsm][0],sample=gsm,group=label[gsm][1],assigned=seq[gsm].sum(),**marks.loc[i].to_dict())
        for panel in ['muscle','neurosecretory','proliferation','sex_Y','Xist']:
            names=PANELS[panel]
            ids=genes.index[genes.isin(names)]
            assert len(ids)==len(names)
            row[panel+'_CPM']=seq.loc[ids,gsm].sum()*1.e6/row['assigned']
        rows.append(row)
    save(a,'matched_length_controls',rows)
if __name__=='__main__':main(arguments())
