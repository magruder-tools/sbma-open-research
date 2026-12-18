"""P62. Moreno-Justicia et al., Nature Communications (2025). Read only
checksummed source workbooks, retaining only downloaded source files and summaries.
"""
from pathlib import Path
import re,io,zipfile,sys
import xml.etree.ElementTree as et
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'ligand'))
from challenge import check
FILES={
  "41467_2025_56896_MOESM1_ESM.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM1_ESM.pdf",
    "bd271819afb2f5e5eb42aacc8bd1c7625c9ed53ea4c5416432e45a3a8976990b"
  ],
  "41467_2025_56896_MOESM2_ESM.pdf": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM2_ESM.pdf",
    "8d15ed3d2271bdab9efc7a1dd0af0d5728aca0cb0ab22a42f666b791feb21417"
  ],
  "41467_2025_56896_MOESM3_ESM.zip": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM3_ESM.zip",
    "35e67be0e706e353dd9ac802ea730ce35a9217e5c0dd1ea5afb36052f94d66a6"
  ],
  "41467_2025_56896_MOESM4_ESM.zip": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM4_ESM.zip",
    "6e8751cfed42d89035051628a5fa9641fa01f35f6582f5159c40615ef45ad178"
  ],
  "41467_2025_56896_MOESM5_ESM.zip": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM5_ESM.zip",
    "142b2b44641429a9d2e10501562ac01b00f95a425c3f07a12619198b2485c691"
  ],
  "41467_2025_56896_MOESM6_ESM.zip": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM6_ESM.zip",
    "04cfd8b6eb603b23eb668402b35cdca47659c9011360378feac7c6ce1b0e4be0"
  ],
  "41467_2025_56896_MOESM11_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM11_ESM.xlsx",
    "e2d856dafe875ae2b6ee42b7e2e9c12387ad22233a1d44e5daa0a9a57785d1d9"
  ],
  "41467_2025_56896_MOESM12_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM12_ESM.xlsx",
    "6f98b206504ebd8a3846dfbab7e0a208cf74bcf17ce5010af308ac5e69d288ec"
  ],
  "41467_2025_56896_MOESM13_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM13_ESM.xlsx",
    "04cca767a9d5eefad68c4f6ef3dafed3be877966067ddd2358c2fdce1f15f914"
  ],
  "41467_2025_56896_MOESM14_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM14_ESM.xlsx",
    "ae98fe60f0d194606297c3bdb2cb66cb8f41071cde2fa0b702573deb900dd283"
  ],
  "41467_2025_56896_MOESM18_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM18_ESM.xlsx",
    "e9590cda45a1f07c5c1352bd14978ad12b5e6829a790730dee39dcab7cc9b0db"
  ],
  "41467_2025_56896_MOESM30_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM30_ESM.xlsx",
    "3563b425b566eb52d1ae9bcfe284145fc9b3b2dd47371a70e67b9d94292310c6"
  ],
  "41467_2025_56896_MOESM31_ESM.xlsx": [
    "https://pmc-oa-opendata.s3.amazonaws.com/PMC11839989.1/41467_2025_56896_MOESM31_ESM.xlsx",
    "bb64dac03e12f1439d05fa1e712ec1fcc3c293d1010278bfcd61175672f4da20"
  ]
}



def path(d,k):
    return d/next(f for f in FILES if f'MOESM{k+2}_ESM.' in f)


def table(d,k):
    return pd.read_excel(path(d,k),header=1)


def rows(handle):
    tail=b''
    for chunk in iter(lambda:handle.read(2**20),b''):
        v=(tail+chunk).split(b'</row>')
        yield from v[:-1]
        tail=v[-1]
    assert b'<row ' not in tail


def matrix(d,k):
    # Specialized to four dense arrays in these exact files. Each data
    # row has a shared-string key and an uninterrupted numeric/NA block.
    with zipfile.ZipFile(path(d,k))as file:
        assert len(file.infolist())==1
        outer=io.BytesIO(file.read(file.namelist()[0]))
    with zipfile.ZipFile(outer)as z:
        shared=[''.join(e.itertext()) for e in et.fromstring(z.read('xl/sharedStrings.xml'))]
        dim={1:(28870,999),2:(3009,1038),3:(7418,925),4:(1685,974)}[k]
        # Gene keys can repeat. Keep them all until target disambiguation.
        names=[]
        y=np.empty(dim,dtype=float)
        with z.open('xl/worksheets/sheet1.xml')as file:
            r=rows(file)
            if k!=1:next(r)
            head=next(r)
            col=[shared[int(v)] for v in re.findall(rb'<v>(\d+)</v>',head)][-dim[1]:]
            assert len(col)==len(set(col))==dim[1]
            for j,line in enumerate(r):
                values=re.findall(rb'<v>([^<]+)</v>',line)
                assert len(values)==dim[1]+1 or (k==1 and len(values)==1)
                # Certain gene labels are numbers with Excel date formatting.
                # Keep these distinct by row. Do not infer original symbols.
                first=line.split(b'</c>',1)[0]
                string=b't="s"' in first
                if not string:assert b's="1"' in first
                key=shared[int(values[0])] if string else 'numeric_key_'+str(j)
                names.append(key)
                if len(values)==1:
                    y[j]=np.nan
                elif k==2:
                    mixed=re.findall(rb'<c r="[A-Z]+\d+"(?: s="2")?( t="s")?><v>([^<]+)</v>',line.split(b'</c>',1)[1])
                    assert len(mixed)==len(values)-1
                    data=[shared[int(v)] if typ else v for typ,v in mixed]
                    assert all(v=='NA' for v in data if isinstance(v,str))
                    y[j]=[np.nan if v=='NA' else float(v) for v in data]
                else:
                    assert line.count(b't="s"')==int(string)
                    y[j]=np.fromstring(b' '.join(values[1:]),sep=' ')
        assert len(names)==len(y)
        return pd.DataFrame(y,index=names,columns=col)


def pairs(d):
    r=matrix(d,3)
    p=matrix(d,4)
    a=table(d,28).set_index('Unnamed: 0')
    b=table(d,29).set_index('fiberID')
    assert set(a.index)==set(r.columns) and set(b.index)==set(p.columns)
    assert a.subject.nunique()==14 and b.subject.nunique()==5
    assert a.groupby('subject').condition.nunique().eq(3).all()
    return (r,a.loc[r.columns]),(p,b.loc[p.columns])
