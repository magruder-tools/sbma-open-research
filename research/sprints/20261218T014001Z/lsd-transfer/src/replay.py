"""X08c–h. Run with Python >=3.11 and the related public sprint folders."""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import sys,csv,hashlib,argparse,subprocess
from urllib.request import urlopen
root=Path(__file__).resolve().parents[1]
sys.path[1:1]=[str(root.parent/i) for i in ['muscle','comparator']]
from x8 import *
import reference,acquire,state_inputs,peaks,cross,strata,project_out,sensitivity,strict

def inputs(x,d,m):
    for p in [x,d,m]:p.mkdir(parents=True,exist_ok=True)
    names='annot vm25 amir amirnorm GSE193539 ar52 ar26 ar5 GSE305395 gc GSE202787'.split()
    names+=state_inputs.ADDITIONAL
    r=[q for q in acquire.manifest() if q['role']=='severity' or q['key'] in names]
    assert len(r)==12+len(names)
    acquire.check(r,m)
    for directory,manifest,delim in [(x,root.parent/'comparator'/'inputs.csv',','),(d,root/'inputs.tsv','\t')]:
        for row in csv.DictReader(manifest.open(),delimiter=delim):
            name=row.get('file',row.get('name'))
            if directory==x and not name.startswith(('Mus_musculus','GSE221480','GSE202787','GSE193539_Raw')):continue
            f=directory/name
            if not f.exists():
                with urlopen(row['url'],timeout=150) as stream: data=stream.read()
                assert hashlib.sha256(data).hexdigest()==row['sha256'],name
                f.write_bytes(data)
            assert hashlib.sha256(f.read_bytes()).hexdigest()==row['sha256'],name
    txt=(d/'GSE230545.samples.txt').read_text()
    for gsm,tag in [(7226643,'GR'),(7226644,'LSD1')]:
        st=txt.split('^SAMPLE = GSM'+str(gsm)+'\n')[1].split('^SAMPLE = ')[0]
        assert ('description = '+tag+' fed') in st and 'Assembly: mm10' in st

def panels(ms,ann,d,out):
    ans=[]; members=[]
    for k,mode,b in [(3,'ratio',.5),(3,'ratio',.05),(3,'ratio',2),(3,'total',.5),(4,'ratio',.5)]:
        u,tr,st=universe(ms,ann,d,k,mode,b)
        for n,t in [(100,1.3),(50,1.3),(200,1.3),(100,1.15),(100,1.6),(100,np.inf)]:
            a,c=select(u,n,np.log2(t))
            sel=u[u.stage.abs()<np.log2(t)]
            ans.append(dict(controls=k,mode=mode,offset=b,pairs=n,stage_limit=t,genes=len(sel),
                rho=spearmanr(sel.treatment,sel.KO).statistic,up=(u.treatment.loc[a]>0).sum(),
                down=(u.treatment.loc[c]<0).sum(),stage_effect=exact(log_panel(st,a,c),4)['mean_log2_difference'],
                **exact(log_panel(tr,a,c),3)))
            if k==3 and mode=='ratio' and b==.5 and n==100 and t==1.3:
                for key,idx in [('higher',a),('lower',c)]:
                    for i,gid in enumerate(idx):
                        row=u.loc[gid]
                        members.append(dict(direction=key,order=i+1,stable_id=gid,symbol=row.symbol,
                                            baseline_disease=row.stage,nominal_shift=row.treatment,reference_LFC=row.KO))
    pd.DataFrame(ans).to_csv(out/'panels.csv',index=False,float_format='%.10g')
    pd.DataFrame(members).to_csv(out/'genes.csv',index=False,float_format='%.10g')
    assert len(members)==200
    print('Initial panel',ans[0],flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    for name in ['reference','reference_counts','muscle']:
        p.add_argument('--'+name.replace('_','-'),type=Path)
    p.add_argument('--reuse-fits',action='store_true')
    p.add_argument('--fit-python',default=sys.executable)
    args=p.parse_args()
    out=args.output.resolve()
    x=(args.reference or out/'reference').resolve()
    d=(args.reference_counts or out/'counts').resolve()
    m=(args.muscle or out/'muscle').resolve()
    assert root!=out and root not in out.parents
    out.mkdir(parents=True,exist_ok=True)
    inputs(x,d,m)
    if not args.reuse_fits:
        script=root.parent/'lsd-control'/'src'/'approx.py'
        subprocess.run([args.fit_python,'-B',str(script),str(d)],cwd=d,check=True)
    mp,ann=reference.make_map(x)
    ms,_=reference.core(x,mp)
    panels(ms,ann,d,out)
    u,tr,st=universe(ms,ann,d)
    assert len(u)==12259
    cohorts=list(state_inputs.all_cohorts(m))
    peak=peaks.build(x,d)
    cross.cross(u,cohorts,out)
    f=strata.decorate(u,peak,cohorts)
    strata.tests(f,tr,st,out)
    g=project_out.frame(f,ann,cohorts)
    project_out.run(g,out)
    sensitivity.compare(g,tr,d,out)
    strict.run_strict(g,tr,ms,ann,d,out,peak,cohorts)
    for f in sorted((root/'results').glob('*.csv')):
        ref=pd.read_csv(f)
        q=pd.read_csv(out/f.name)
        pd.testing.assert_frame_equal(q,ref,rtol=2e-6,atol=1e-8)
        print('Checked',f.name)
if __name__=='__main__':main()
