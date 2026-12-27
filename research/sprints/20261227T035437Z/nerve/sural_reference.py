"""Sensitivity to externally specified age patterns, not a clinical standardization.

Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC10558170/ Table 3, male rows.
https://cdn.ncbi.nlm.nih.gov/pmc/blobs/0b14/10558170/724f95b777b7/WNL-2023-000461t3.jpg
sha256 ec4476619342b114311e69b2fbbbe24301d5017d968df37825353523f9066ff7
"""
from pathlib import Path
import sys
import numpy as np
from study import load, model, save

MEDIANS = {'men':[11.2,9.4,8.2,6.4], 'men_30C':[11.8,9.1,7.8,6.2]}


def main(p,out):
    d,_=load(p)
    rows=[]
    for l,r in [(40,79),(40,59),(40,58)]:
        q=d.loc[d.sural_SNAP.notna() & d.age.between(l,r)].copy()
        high=(q.CAG>49).sum()
        y=q.sural_SNAP.to_numpy()
        for group,m in MEDIANS.items():
            values=np.array(m)
            ref=values[(q.age.to_numpy().astype(int)-40)//10]
            for scenario,response in [('raw',y),('subtract',y-ref+m[0]),('scale',y*m[0]/ref),
                                      ('reference',ref)]:
                s=model(q.assign(z=response),'z','gt49','dur')
                rows.append(dict(min_age=l,max_age=r,n_high=high,source=group,method=scenario,
                                 **s))
            assert abs(rows[-4]['beta']-rows[-3]['beta']-rows[-1]['beta'])<1e-8
    u=save(out,'sural_reference',rows)
    print(u.query("method != 'reference' and max_age != 58")[[
          'max_age','n','n_high','source','method','beta','lo','hi']].round(2).to_string(index=False))


if __name__=='__main__':
    main(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
