"""P61c,d. Check the mouse-level interpretation and the consistency of reported summaries.
Read the two public PDFs locally. Do not redistribute them or the extracted tables.
"""
from pathlib import Path
from hashlib import sha256
from collections import Counter
from itertools import product
from math import comb,sqrt
import re,sys,io,urllib.request
import numpy as np
import pandas as pd
import pymupdf
from scipy.stats import t as tdist
PAPER='https://pmc-oa-opendata.s3.amazonaws.com/PMC9258097.1/'
FILES={
 'motor.pdf':('40478_2022_1402_MOESM1_ESM.pdf','34daef3da6edf331eb46b7bff11a7d0354968ad95ca1f5e628ab0b6059062f02'),
 'motor1.pdf':('PMC9258097.1.pdf','42d934011930163970b1857204b187401032db1cbdb304c2685cbfe25e772f48')}
MUSCLES=['GA','TA','SOL']
MEASURES=['post','end','compact','fragment','pre','overlap','complexity','pNFH','pNFH_overlap','uNFH','uNFH_overlap']
MODELS=['Tg','KI']


def files(path,fetch=False):
    path.mkdir(parents=True,exist_ok=True)
    for name,(key,digest) in FILES.items():
        dst=path/name
        if fetch and not dst.exists():
            with urllib.request.urlopen(PAPER+key,timeout=150) as f:body=f.read()
            assert sha256(body).hexdigest()==digest
            dst.write_bytes(body)
        assert sha256(dst.read_bytes()).hexdigest()==digest


def cells(page,top,bottom,edges):
    # Assign by text center. Word boxes can cross a drawn line.
    records=[[]for _ in edges[:-1]]
    for x,y,a,b,s,*_ in page.get_text('words'):
        i=np.searchsorted(edges,(a+x)/2)-1
        if top<=(y+b)/2<bottom and 0<=i<len(records):
            records[i].append((round(y,1),x,s))
    return [' '.join(x[2]for x in sorted(c))for c in records]


def parse(fields,table,muscle,model,key):
    label,test,m0,m1,v0,v1=fields
    assert label and test
    p=float(test.replace(' ','').lstrip('<'))
    assert 0<p<1
    row=dict(table=table,muscle=muscle,model=model,measure=key,label=label,p=p,limit='<' in test)
    for j,(median,x)in enumerate(zip([m0,m1],[v0,v1])):
        nums=re.findall(r'\d+(?:\.\d+)?',x)
        assert len(nums)==2,(fields,x)
        if not median:assert key=='fragment'
        for name,s in [('median',median),('mean',nums[0]),('sd',nums[1])]:
            row[name+str(j)]=s.strip()
    return row


def tables(path):
    d=pymupdf.open(path/'motor.pdf')
    assert len(d)==18
    # p15 left column names and upper-right model header take precedence over
    # the repeated lower header labels. Supplement numbering, PDF pages 15–18.
    edges=[74,111,156.5,177.5,207.5,233.5,276,316,344.5,390,411,440.5,466.5,509,549]
    records=[]
    layout=[(14,136.2,11),(14,488.5,1),(15,73.8,10),(15,379.1,6),(16,73.8,5)]
    cnt=0
    for page,y,n in layout:
        for j in range(n):
            line=cells(d[page],y+j*23.5,y+(j+1)*23.5,edges)
            assert line[1]==line[8],line
            muscle=MUSCLES[cnt//11]
            for model,k in zip(MODELS,[1,8]):
                records.append(parse(line[k:k+6],1,muscle,model,MEASURES[cnt%11]))
            cnt+=1
    assert cnt==33
    assert len(set(r['label']for r in records))==11
    for page,model,starts in [(16,'Tg',[315.2,339.0,386.5,410.3,458.0,481.8,505.5]),
                             (17,'KI',[145.1,160.9,208.7,232.4,279.9,303.7,327.7])]:
        for i,y in enumerate(starts[:-1]):
            line=cells(d[page],y,min(y+24,starts[i+1]),[74,153.5,269.5,315,377.5,432,542.5,648,708.5])
            assert ('NADH' if i%2==0 else 'Cross') in line[1],line
            records.append(parse(line[1:7],2,MUSCLES[i//2],model,['NADH','CSA'][i%2]))
    a=pd.DataFrame(records)
    assert len(a)==78 and not a.duplicated(['model','muscle','measure']).any()
    return a


def err(s):
    return .5*10**(-len(s.split('.')[1])) if '.' in s else .5


def check_moments(a):
    values=[]
    for _,r in a.iterrows():
        if r.measure=='fragment':continue
        for j in ['0','1']:
            med,mean,sd=[r[k+j] for k in ['median','mean','sd']]
            diff=abs(float(mean)-float(med))
            lower=max(0,diff-err(med)-err(mean))/(float(sd)+err(sd))
            values.append(dict(table=r.table,muscle=r.muscle,model=r.model,measure=r.measure,
                               arm=j,ratio=diff/float(sd),optimistic=lower,suspect=lower>1,
                               odd_sd=(sd.startswith('0') and '.' not in sd)))
    return pd.DataFrame(values)


def student(diff,s0,s1,n=3):
    se=sqrt((s0**2+s1**2)/n)
    return float(2*tdist.sf(abs(diff/se),2*n-2))


def fragmentation(df):
    records=[]
    for _,r in df[df.measure=='fragment'].iterrows():
        a,b,s,t=map(float,[r.mean0,r.mean1,r.sd0,r.sd1])
        p=student(b-a,s,t)
        records.append(dict(model=r.model,muscle=r.muscle,delta=b-a,estimate=p,
                            gap=abs(p-r.p),reported=r.p,bonferroni=min(1,p*6)))
    return pd.DataFrame(records)


if __name__=='__main__':
    folder=Path(sys.argv[1])
    files(folder,'--fetch' in sys.argv)
    a=tables(folder)
    print('Comparisons by table:',a.table.value_counts().to_dict())
    b=check_moments(a)
    print('Summary checks',len(b))
    print(b[b.suspect|b.odd_sd].to_string(index=False))
    print('Fragmentation')
    f=fragmentation(a)
    print(f.round(7).to_string(index=False))
    rem=a[(a.table==1)&(a.measure!='fragment')]
    print('Other Table 1 values below .05, below .1, total',sum(rem.p<.05),sum(rem.p<.1),len(rem))
    print('Exact two-sided minimum',2/comb(6,3))
