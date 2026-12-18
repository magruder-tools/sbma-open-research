"""H05g. Recount two published group totals without saving or printing rows."""
from pathlib import Path
from io import StringIO
from urllib.request import urlopen
from lxml import etree
import sys
import pandas as pd

url='https://pmc-oa-opendata.s3.amazonaws.com/PMC12414825.1/PMC12414825.1.xml'
if len(sys.argv)>1:
    buf=Path(sys.argv[1]).read_bytes()
else:
    with urlopen(url,timeout=60) as r:
        buf=r.read()
paper=etree.fromstring(buf,parser=etree.XMLParser(no_network=True,resolve_entities=False))
assert paper.findtext('.//article-id[@pub-id-type="doi"]')=='10.1016/j.ebiom.2025.105899'


def ar(table_id,shape):
    tbl=paper.xpath('//table-wrap[@id=$i]//table',i=table_id)[0]
    tab=pd.read_html(StringIO(etree.tostring(tbl, encoding='unicode')))[0]
    assert tab.shape==shape
    # Blank gene cells after the 21-row AR span in Table 1, check against Table 2.
    label=tab.iloc[:,0].ffill()
    assert set(label)=={'AR','NR5A1'}
    return tab.loc[label.eq('AR')]


one=ar('tbl1',(41,13))
two=ar('tbl2',(29,14))
assert len(one)==two.iloc[:,3].astype(int).sum()==31
assert all(c.startswith(v) for c,v in zip(one.columns[7:10],('LH','T ','ASI')))
a,b,c=one.iloc[:,7:10].astype(float).to_numpy().T
assert (abs(a*b-c)<.050001).all()
for s in (c,a*b):
    counts=[int(v.sum()) for v in (s>138,s>=180,s>200)]
    assert counts==[9,7,6]
    print('n, >138, >=180, >200', len(s),*counts)
