"""Verify high-complexity paired counts independently in C++ and Python."""
import tempfile,sys,subprocess as sp
from pathlib import Path
import pandas as pd,numpy as np
from extension import table,root,download
def direct(cache,start):
    first=[r for r in table('reads.tsv') if r['GSE']=='193539' and r['block']=='first']
    second={r['run']:r for r in table('reads.tsv') if r['GSE']=='193539' and r['block']=='second'}
    assert len(first)==12
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        binary=tmp/'match'
        sp.run(['g++','-std=c++17','-O3',str(root/'src'/'direct.cpp'),'-lz','-o',str(binary)],check=True)
        inputs=tmp/'paths.txt'
        with inputs.open('w') as stream:
            for r in first:
                run=r['run']
                for item in [r,second[run]]:download(item,cache)
                for j,path in [(1,r['file'] if start==0 else run+'_R1_extended.gz'),(2,second[run]['file'])]:
                    (tmp/(run+'_'+str(j))).symlink_to((cache/path).resolve(strict=True))
                stream.write(run+' '+r['group']+' '+str(tmp/run)+'\n')
        target=tmp/'verify.csv'
        with target.open('wb') as stream:
            sp.run([str(binary),str(inputs),str(start)],stdout=stream,check=True)
        return pd.read_csv(target)
def check(result,want):
    a=want[want.quality=='complex'].set_index(['first','second']).sort_index()
    b=result.set_index(['first','second']).sort_index()
    assert len(a)==len(b)==78
    pd.testing.assert_index_equal(a.index,b.index)
    cross=[i!=j for i,j in b.index]
    for c in b:
        if c.startswith('exp'):
            np.testing.assert_allclose(a.loc[cross,c],b.loc[cross,c],rtol=1e-8,atol=1e-8)
        else:np.testing.assert_array_equal(a[c].values,b[c].values)
    print('All observed paired counts matched. Between-library expectations at 500 and 2500 matched.')
if __name__=='__main__':check(direct(Path(sys.argv[1]).resolve(),0),pd.read_csv(root/'results'/'x12_runpairs.csv'))
