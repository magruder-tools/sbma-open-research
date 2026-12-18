"""L11f. Read only coefficient triples locally from the article, in print order."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from transfer import form

EXCEPTIONS={2:{6:'NTM',10:'SERPINA3',12:'KLK3',16:'FBLN1',27:'TXNDC12',30:'VEGFD',33:'SOD3'},
            3:{9:'KLK3',13:'CA6',15:'OLFM2',16:'MSR1',23:'NT5E',25:'MMP7',30:'IL13'}}


def main(path,read_csv,out):
    t=form(path)
    inp=pd.read_csv(read_csv)
    summary=[]
    for table,k in [(2,'mGFR'),(3,'ERPF')]:
        d=inp[inp.table==table]
        assert list(d.row)==list(range(1,1+{2:34,3:35}[table]))
        vals=t[[k,'estradiol','testosterone']].to_numpy()
        for j,rec in d.iterrows():
            r=int(rec.row)
            v=rec[['renal','estradiol','testosterone']].to_numpy(dtype=float)
            prec=np.array([.005,.0005 if table==2 and r==18 else .005,.005])
            gap=abs(vals-v)/prec
            z=gap.max(axis=1)
            matches=t[z<=1.0000001]
            near=t[z<=2.0000001]
            qualified=matches[matches.DQ&(matches[k+'p']<.05)]
            qr=t[(gap[:,0]<=1.0000001)&(t[k+'p']<.05)]
            qh=t[gap[:,1:].max(axis=1)<=1.0000001]
            shared=(set(qr.Target)&set(qh.Target))
            gene=EXCEPTIONS[table].get(r)
            assert bool(gene)==(not len(matches))
            if gene:
                local=(t.EntrezGeneSymbol==gene).to_numpy()
                choices=[t.index[local&(gap[:,i]<=1.0000001)].tolist() for i in range(3)]
                assert bool(all(choices))!=((table,r)==(2,27))
                print('individual components',gene,choices)
                if (table,r)==(2,27):
                    assert abs(t.loc['seq.19334.62','estradiol']+v[1])<.005
            print(table,r,len(matches),'/'.join(matches.Target),'/'.join(qualified.Target),
                'nearest',round(z.min(),3),t.Target.iloc[z.argmin()],
                'split labels',','.join(sorted(shared)))
            summary.append(dict(table=table,row=r,matched_probes=len(matches),twice_tolerance=len(near),
                  eligible=len(qualified),minimum_normalized_max_deviation=z.min(),
                  labels_if_separate_probes=len(shared),unmatched_gene=gene,
                  gene_component_matches=sum(bool(x) for x in choices) if gene else 3))
    r=pd.DataFrame(summary)
    print((r.set_index('table')==0).groupby(level=0).sum())
    r.to_csv(Path(out)/'triples.csv',index=False,float_format='%.8g')


if __name__=='__main__':main(*sys.argv[1:])
