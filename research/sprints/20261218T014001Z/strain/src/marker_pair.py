"""X13a. End support and recurrence for human AR and GFP markers in twelve public mouse libraries.
Requires the checked extension of R1 to 32 MiB and original 32 MiB mate caches.
"""
from pathlib import Path
import tempfile,subprocess as sp,sys,io
import numpy as np,pandas as pd
from extension import root,table,write,download,gencode
from paired_inputs import run as prep
def code():
    # Use the original marker scanner unchanged except for the FASTQ reader and per-mate flags.
    source=(root.parent/'archive-check'/'src'/'reporter_check.cpp').read_text()
    pre,body=source.split('    while(cin>>i>>s){')
    body=body.split('    cout<<"i\\treads')[0]
    assert body.endswith('    }\n')
    body=body[:-6]
    return pre+'''
    string run,r1,r2;
    while(cin>>run>>r1>>r2){
        gzFile a=gzopen(r1.c_str(),"rb"), b=gzopen(r2.c_str(),"rb");
        assert(a&&b);
        for(int ix=1;ix<=450000;ix++){
            array<int,8> flags={};
            string mates[2];string head;
            for(i=0;i<2;i++){
                gzFile f=i==0?a:b;
                char buf[1024];assert(gzgets(f,buf,sizeof(buf)));
                string hdr(buf);
                if(i==0)head=hdr.substr(0,hdr.size()-2);
                else assert(head==hdr.substr(0,hdr.size()-2));
                assert(gzgets(f,buf,sizeof(buf)));s=string(buf,151);mates[i]=s;
                assert(gzgets(f,buf,sizeof(buf)) && buf[0]=='+');
                assert(gzgets(f,buf,sizeof(buf)));
    '''+body+'''
                flags[4*i]=nh>=2;
                flags[4*i+1]=g>=18;
                flags[4*i+2]=nm>=2;
                flags[4*i+3]=g>=30;
            }
            if(flags[0]||flags[1]||flags[2]||flags[4]||flags[5]||flags[6]){
                cout<<run<<'\\t'<<ix<<'\\t'<<head<<'\\t'<<mates[0]<<'\\t'<<mates[1];
                for(int v:flags)cout<<'\\t'<<v;
                cout<<'\\n';
            }
        }
        gzclose(a);gzclose(b);
    }
    return 0;
}
'''
def scan(cache,ref):
    prep(cache)
    ref.mkdir(exist_ok=True,parents=True)
    files=table('../archive-check/results/marker_reference_inputs.tsv')
    files+=[x for x in table('../archive-check/results/inputs.tsv') if x['name']==gencode]
    for r in files:download(dict(**r,file=r['name']),ref)
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'check.cpp';path.write_text(code())
        exe=Path(d)/'check'
        sp.run(['g++','-O3','-std=c++17','-I',str(root.parent/'archive-check'/'src'),str(path),'-lz','-o',str(exe)],check=True)
        records=[x for x in table('reads.tsv') if x['GSE']=='193539' and x['block']=='second']
        inputs=''.join(f"{r['run']} {cache/(r['run']+'_R1_extended.gz')} {cache/r['file']}\n" for r in records)
        result=sp.run([str(exe)]+[str(ref/k) for k in ['AR.fasta','P10275.fasta','P42212.fasta',gencode]],
                   input=inputs,text=True,stdout=sp.PIPE,check=True)
    cols=['run','idx','head','r1','r2']+[a+b for a in '12' for b in ['hAR','GFP','mAr','longGFP']]
    x=pd.read_csv(io.StringIO(result.stdout),sep='\t',names=cols)
    x['group']=x.run.map({r['run']:r['group'] for r in records})
    assert x.group.notna().all() and x.r1.str.len().eq(151).all() and x.r2.str.len().eq(151).all()
    assert x['head'].str.split().str[0].eq('@'+x.run+'.'+x.idx.astype(str)).all()
    x[['tile','x','y']]=x['head'].str.rstrip('/').str.split(':',expand=True).iloc[:,-3:].astype(int)
    return x
def summarize(x,out):
    old=pd.read_csv(root.parent/'archive-check'/'results'/'reporter_support_R1.tsv',sep='\t').set_index('run')
    rows=[];matches=[]
    for run,s in x.groupby('run'):
        g=s.group.iloc[0]
        n=old.loc[run,'reads']
        head=s[s.idx<=n]
        for key,col in [('hAR','human_AR_2'),('GFP','GFP_18aa'),('mAr','mouse_Ar_2'),('longGFP','GFP_30aa')]:
            assert head['1'+key].sum()==old.loc[run,col]
            for lab,t,nt in [('first8',head,n),('remaining',s[s.idx>n],450000-n),('combined',s,450000)]:
                a=t['1'+key];b=t['2'+key]
                record=dict(run=run,group=g,panel=key,block=lab,read_pairs=nt)
                rows.append(dict(**record,R1=a.sum(),R2=b.sum(),both=(a*b).sum(),either=((a+b)>0).sum()))
                if lab!='combined' or key=='longGFP':continue
                for label in ('W','D','T'):
                    compare=x[(x.group==label)&(x.run!=run)]
                    single=paired=near=0
                    target=t[(a+b)>0]
                    for z in target.itertuples():
                        h=compare[(compare.r1==z.r1)|(compare.r2==z.r2)]
                        v=h[(h.r1==z.r1)&(h.r2==z.r2)]
                        if len(h):single+=1
                        if len(v):paired+=1
                        if (v.tile.eq(z.tile)&v.x.sub(z.x).abs().le(2500)&v.y.sub(z.y).abs().le(2500)).any():near+=1
                    matches.append(dict(**record,versus=label,queries=len(target),any_end_among_marker_pairs=single,pair=paired,nearby=near))
    write(rows,out/'x13_support.csv')
    write(matches,out/'x13_recurrence.csv')
def run(cache,ref,out):
    assert root!=out and root not in out.parents
    summarize(scan(cache,ref),out)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
