"""A second implementation reads the workbook XML with the standard library."""
import sys,re,itertools,collections,csv
from zipfile import ZipFile
from xml.etree.ElementTree import fromstring,iterparse
from decimal import Decimal
from pathlib import Path


def raw(book,number,first,columns):
    with ZipFile(book) as z:
        strings=[]
        for _,elem in iterparse(z.open('xl/sharedStrings.xml')):
            if elem.tag.endswith('}si'):
                strings.append(''.join(v.text or '' for v in elem.findall('.//{*}t')))
                elem.clear()
        for e in fromstring(z.read(f'xl/worksheets/sheet{number}.xml')).findall('.//{*}row'):
            num=int(e.get('r'))
            if num<first:continue
            c={}
            for cell in e.findall('{*}c'):
                col=re.sub(r'\d','',cell.get('r'))
                if col not in columns:continue
                v=cell.findtext('{*}v')
                if cell.get('t')=='s':v=strings[int(v)]
                c[col]=v
            if c:yield num,[c.get(k)for k in columns]


def check(a,b):
    data=collections.defaultdict(dict)
    ref=collections.defaultdict(list)
    for i,(prot,site,t,high) in raw(a,2,3,'ABEH'):
        assert site not in data[prot]
        data[prot][site]=(Decimal(high),abs(Decimal(t)),i)
    for i,(prot,low) in raw(b,4,4,'CK'):ref[prot].append(Decimal(low))
    pool=[p for p in data if len(data[p])==2 and len(ref[p])==1 and p!='GLIPR1']
    print(len(pool))
    tol=Decimal('1e-10')
    def stat(p):
        n,t,i=data[p]['NIH']
        u,s,j=data[p]['UCL']
        if n==0 and u==100:print(p,i,j)
        return [True,u-n>=30-tol,n-u>=30-tol,u-n>=40-tol,n-u>=40-tol,
                u==100 and 3*n<=160+tol,n==100 and 21*u<=1100+tol,n==0 and u==100]
    table=[]
    for weak, high in [(False,False),(True,False),(False,True),(True,True)]:
        ls=[stat(p) for p in pool if (not weak or max(y[1]for y in data[p].values())<1)
            and (not high or ref[p][0]<Decimal('.01'))]
        table.append(list(map(sum,zip(*ls))))
    with open(Path(__file__).with_name('panels.csv')) as f:
        out=list(csv.DictReader(f))
    for x,y in zip(table,out):
        assert x[:-1]==[int(y[k])for k in 'targets pos30 neg30 pos40 neg40 pos_full neg_full'.split()]
        print(y['group'],x)
    assert table[0][-1]==26


if __name__=='__main__':check(*sys.argv[1:3])
