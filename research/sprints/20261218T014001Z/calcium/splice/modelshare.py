"""P65g. The two transcript estimates use the same reads as the direct junction test."""
import io,tarfile,sys,re,hashlib
from pathlib import Path
import pandas as pd
from replicate import study2
def run(c,out):
    x=study2(c)
    groups={r['library_name']:arm for arm,i,r in x}
    rows=[]
    with tarfile.open(c/'GSE221480_RAW.tar')as a:
        for outer in a:
            gsm=outer.name.split('_')[0]
            group=groups[gsm]
            with tarfile.open(fileobj=io.BytesIO(a.extractfile(outer).read()),mode='r:gz')as b:
                q,=[m for m in b if m.name.endswith('/quant.sf')]
                tab=pd.read_csv(b.extractfile(q),sep='\t')
            idx=tab.Name.str.split('.').str[0]
            adult,short=['ENSMUST00000032974','ENSMUST00000146973']
            z=tab.set_index(idx).loc[[adult,short]]
            assert list(z.Length)==[3477,681]
            r={'arm':group,'short_eff':z.EffectiveLength.iloc[1],'long_eff':z.EffectiveLength.iloc[0]}
            for metric in ['NumReads','TPM']:
                r[metric]=z[metric].iloc[1]
                r[metric+'_pct']=z[metric].iloc[1]*100/z[metric].sum()
            rows.append(r)
    assert len(rows)==15
    z=pd.DataFrame(rows).groupby('arm').agg(['mean','min','max'])
    z.to_csv(out/'modelshare.csv')
    print(z[['NumReads_pct','TPM_pct']].round(6).to_string())
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
