"""B08c. Audit the two baseline presentations. Downloads original sources in memory.
To reuse a cache, pass two file paths in order: PMC article XML, supplemental Word file.
"""
from pathlib import Path
import io,sys,csv,math,hashlib,re,requests,itertools,zipfile
from xml.etree import ElementTree as ET
base='https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/'
files=[('PMC12676183.1.xml','4bee17d601ad28832eea8e10cc3ed327dbf1cbc01b402437aad3f859f64dc0e1'),
       ('ENE-32-e70457-s001.docx','92431ffb459088b43bf33be30e3876732f3b3d764d85f6e1dce1fb33140b5236')]
def get(j):
    name,digest=files[j]
    if len(sys.argv)>1:
        assert len(sys.argv)==3
        data=Path(sys.argv[j+1]).read_bytes()
    else:
        u=requests.get(base+name,timeout=60)
        u.raise_for_status();data=u.content
    assert hashlib.sha256(data).hexdigest()==digest
    return data
def save(name,rows):
    out=Path(__file__).resolve().parents[1]/'results'
    out.mkdir(exist_ok=True,parents=True)
    with (out/(name+'.csv')).open('w',newline='') as f:
        v=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');v.writeheader()
        for r in rows:v.writerow({k:format(x,'.10g') if isinstance(x,float) else x for k,x in r.items()})
def table():
    article=ET.fromstring(get(0))
    sup=ET.fromstring(zipfile.ZipFile(io.BytesIO(get(1))).read('word/document.xml'))
    tables=sup.findall('.//{*}tbl')
    cells=lambda node:''.join(node.itertext()).strip()
    a=[[cells(h) for h in row if h.tag in ['td','th']] for row in article.find('.//table').findall('.//tr')]
    b=[[cells(h) for h in row.findall('{*}tc')] for row in tables[1].findall('{*}tr')]
    d=[[cells(h) for h in row.findall('{*}tc')] for row in tables[2].findall('{*}tr')]
    assert len(a)==len(b)==25 and len(d)==33
    return a,b,d
def decode(s,n0):
    s=re.sub(r'\s+','',s)
    m,v,n=re.fullmatch(r'([0-9.]+)±([0-9.]+)(?:\(n=(\d+)\))?',s).groups()
    assert len(m.split('.')[1])==len(v.split('.')[1])
    return int(n or n0),float(m),float(v),.5*10**(-len(m.split('.')[1])),bool(n)
def pool(s,t):
    n,a,b,u,_=s
    m,c,d,w,_=t
    def sd(sx,sy,delta):
        return math.sqrt(((n-1)*sx**2+(m-1)*sy**2+n*m/(n+m)*delta**2)/(n+m-1))
    mu=(n*a+m*c)/(n+m);delta=(n*u+m*w)/(n+m)
    return dict(n=n+m,mean=mu,sd=sd(b,d,a-c),mean_lo=mu-delta,mean_hi=mu+delta,
      sd_lo=sd(b-u,d-w,max(0,abs(a-c)-u-w)),sd_hi=sd(b+u,d+w,abs(a-c)+u+w))
def fits(row,target):
    n,m,d,e,explicit=target
    return dict(mean_possible=row['mean_lo']<=m+e+1e-9 and row['mean_hi']>=m-e-1e-9,
        sd_possible=row['sd_lo']<=d+e+1e-9 and row['sd_hi']>=d-e-1e-9,
        n_agrees=row['n']==n,n_specified=explicit)
labels={3:'age',7:'duration',8:'CAG',9:'height',10:'weight',12:'ALSFRS_R',13:'SBMAFRS',14:'grip',
   15:'tongue',16:'mQMG',17:'walk',18:'rise',20:'creatinine',21:'CK',22:'testosterone',23:'LH',24:'ASI'}
def main():
    a,b,d=table()
    standard={k:decode(a[k][1],109) for k in labels}
    pairs={k:(decode(b[k][1],20),decode(b[k][3],89)) for k in labels}
    for k in labels:assert a[k][0][:4].lower()==b[k][0][:4].lower()
    data={k:pool(*v) for k,v in pairs.items()}
    rows=[dict(source=labels[k],**g,**fits(g,standard[k])) for k,g in data.items()]
    save('same_label',rows)
    cand=[]
    for x,y in itertools.product(range(12,19),repeat=2):
        g=data[x];f=fits(g,standard[y])
        cand.append(dict(supp=labels[x],main=labels[y],**f))
    save('all_functional_pairs',cand)
    missing=[]
    for j,row in [(15,7),(16,8),(17,9),(18,10)]:
        k=re.search(r'n\s*=\s*(\d+)',d[row][1])
        nc=int(k[1]) if k else 104
        x,y=pairs[j]
        for source,n in [('main',standard[j][0]),('subgroups',x[0]+y[0])]:
            missing.append(dict(endpoint=labels[j],source=source,total=n,min_paired=max(n+104-109,0),
                max_paired=min(n,104),reported=nc,minimum_other_exclusions=max(n-5-nc,0)))
    save('paired_counts',missing)
    # mQMG lacks one explicit denominator in these two tables. Check a missing observation in either group.
    missing=[]
    for j in [15,16]:
        x,y=pairs[j]
        for i,k in [(0,0),(1,0),(0,1)]:
            g=pool((x[0]-i,)+x[1:],(y[0]-k,)+y[1:])
            for target in [j,j+1]:
                missing.append(dict(source=labels[j],main=labels[target],minus_plus=i,minus_minus=k,**g,**fits(g,standard[target])))
    save('one_missing',missing)
if __name__=='__main__':main()
