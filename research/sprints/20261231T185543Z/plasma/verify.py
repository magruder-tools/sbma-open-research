"""Cross-check the two primary tables by PDF position and raw workbook XML."""
from collections import Counter,defaultdict
from zipfile import ZipFile
import xml.etree.ElementTree as tree
from pathlib import Path
import pymupdf
import sys
import numpy as np
from core import davies,clinical,source,JCI,START

def checked(directory):
    cells=[]
    with pymupdf.open(source(directory,'mmc1.pdf')) as pdf:
        for page in range(7,22):
            words=pdf[page].get_text('words')
            # Two tables side by side on pages rotated within the PDF.
            # Locate assay names, then take their numeric neighbors only.
            for x,y,_,_,label,*_ in words:
                if not label.startswith(('Cardiometabolic_','Oncology_','Inflammation_','Neurology_')):continue
                row=[(v,t) for u,v,_,_,t,*_ in words if abs(u-x)<.5 and (v>400)==(y>400) and v<y]
                coeff,p,q=[float(s) for _,s in sorted(row,reverse=True)]
                assert 0<=p<=q<=.01
                panel=label[:label.index('_')] + ('_II' if '_II_' in label else '')
                protein=label[len(panel)+1:]
                cells.append((protein,panel,coeff))
    assert len(cells)==1112
    counts=Counter(r[0] for r in cells)
    keep=sorted(r for r in cells if counts[r[0]]==1)
    parsed=sorted((r.Protein,r.panel_D+('_II' if r.extension else ''),r.beta_D) for r in davies(directory).itertuples())
    assert len(keep)==1100 and keep==parsed
    print('All 1,100 unique assay labels, prefixes and signed estimates match by PDF position.')
    both=defaultdict(dict)
    with ZipFile(source(directory,JCI)) as z:
        labels=[''.join(v.itertext()) for v in tree.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet=tree.fromstring(z.read('xl/worksheets/sheet2.xml'))
        for row in sheet.findall('{*}sheetData/{*}row')[2:]:
            b={}
            for c in row.findall('{*}c'):
                s=c.findtext('{*}v')
                if s is None:continue
                b[c.get('r')[0]]=labels[int(s)] if c.get('t')=='s' else float(s)
            if 'A' in b and b.get('B') in {'NIH','UCL'}:
                both[b['A']][b['B']]=[b[k] for k in 'CDGH']
    compare=clinical(directory)
    assert len([x for x in both.values() if len(x)==2])==len(compare)
    hits=[]
    for r in compare.itertuples():
        a,b=(both[r.Protein][k] for k in ['NIH','UCL'])
        assert np.allclose([a[0],b[0],a[0]-b[0],a[1],b[1],a[2],b[2],min(a[3],b[3])],
            [r.NIH,r.UCL,r.diff,r.NIH_se,r.UCL_se,r.NIH_q,r.UCL_q,r.min_lod],atol=1e-13,rtol=1e-10)
        if max(a[2],b[2])<.05 and min(a[3],b[3])>50:
            hits.append((r.Protein,a[0]*b[0]<0))
    assert len(hits)==46 and sum(o for _,o in hits)==6
    assert all(counts[h]==1 for h,opp in hits if opp)
    assert sum(counts[h]==1 for h,opp in hits if not opp)==7
    print('All 2,923 shared contrasts match the workbook XML. Confirmed 6/6 versus 7/40.')

if __name__=='__main__':
    assert __debug__
    checked(Path(sys.argv[1]))
