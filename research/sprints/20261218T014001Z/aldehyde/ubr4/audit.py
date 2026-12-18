"""P57k.1 · Reconcile published aggregates, labels, public GEO and two raster panels.
Usage in this directory: python audit.py INPUT_FOLDER OUTPUT_FOLDER [--fetch]
The optional download only reads public source files. Outputs contain derived statistics.
"""
from pathlib import Path
from itertools import combinations
from string import ascii_uppercase as abc
import pandas as pd
import numpy as np
from scipy import stats, special, optimize
import urllib.request
import hashlib,gzip,re,sys
from figure import calculate, bars

u='https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/'
g='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126922/'
FILES={
 u+'NIHMS1536139-supplement-3.xlsx':'588154a1f82b02cbc4a8a7c9edfa73eb69dc31dcff80d596ff217790464459f5',
 u+'NIHMS1536139-supplement-7.xlsx':'a49661e2d6456ca5f803ec3cc90dda3e0a9ae6c03bba249def174e70e8577714',
 u+'PMC6697171.1.pdf':'9a14d8101dee2e7f40395a0189a545e0d71b181b0e1ed91fbaf2e1d445d9696f',
 g+'suppl/GSE126922_GEO_matrix_mm9_FPKM_9_samples.txt.gz':'31973274a98100ce4c442b9a4f1a587dce4937c453fe4046cfb5125101fc68bd',
 g+'soft/GSE126922_family.soft.gz':'9307578c1ca6d61e8bf345c91956ce2ea3b6c057d3f9716e52502b0b784cec81',
}
FIG6='Mt2 Fyb Rrad Plekhh1 Cd101 Sln Sqstm1 Aldh3a1'.split()


def verify(folder,files=FILES,fetch=False):
    folder.mkdir(exist_ok=True,parents=True)
    ret=[]
    for url,sha in files.items():
        f=folder/url.split('/')[-1]
        if fetch and not f.exists():
            with urllib.request.urlopen(url,timeout=90)as h:data=h.read()
            assert hashlib.sha256(data).hexdigest()==sha
            f.write_bytes(data)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha,(f,'Check public deposit version')
        ret.append(f)
    return ret


def geocheck(sheet,geo,soft,out):
    s=gzip.open(soft,'rt').read()
    labels=re.findall(r'^!Sample_title = (\S+) \[([^\]]+)\]',s,re.M)
    geo=pd.read_table(geo)
    assert [q[1] for q in labels]==geo.columns[2:].tolist()
    assert [t.split('_n0')[0]for t,j in labels]==['NT_siRNA']*3+['UBR4_siRNA5']*3+['UBR4_siRNA7']*3
    assert geo.gene.is_unique and sheet.Gene.is_unique and len(sheet)==16318
    # Do not infer names from date formatting. Find unique matches on 9-column vectors.
    x=sheet.iloc[:,1:10].to_numpy(float)
    names=sheet.Gene.copy()
    y=geo.iloc[:,2:].to_numpy(float)
    near=lambda a,b:np.isclose(a,b,rtol=2e-6,atol=2e-6)
    found=[]
    for i in np.flatnonzero(~names.isin(geo.gene)):
        hit=np.flatnonzero(near(y,x[i]).all(axis=1))
        assert len(hit)==1 and hasattr(names[i],'date')
        names[i]=geo.gene[hit[0]]
        found.append((i+2,names[i]))
    assert names.is_unique
    pd.DataFrame(found,columns=['excel_row','matched_symbol']).to_csv(out/'dates.csv',index=False)
    cols=geo.set_index('gene').loc[names].iloc[:,1:].to_numpy(float)
    matches=np.array([[near(a,b).sum()for b in cols.T]for a in x.T])
    assert np.all(np.diag(matches)==len(x)) and np.max(matches-np.diag(np.diag(matches)))<10
    print('Recovered date rows',len(found),'largest off-diagonal matches',np.max(matches-np.diag(np.diag(matches))))
    return names


def changes(x,c):
    control=x[:,:3]
    tx=x[:,c]
    est=np.log2(tx.mean(axis=1)/control.mean(axis=1))
    p=stats.ttest_ind(tx,control,axis=1,equal_var=True).pvalue
    return est,p,(abs(est)>.57)&(p<.05)


def transcript(sheet,names,out):
    x=sheet.iloc[:,1:10].to_numpy(float)
    assert np.isfinite(x).all() and x.min()>0
    records=[]
    for c in combinations(range(9),3):
        ratio,p,flags=changes(x,c)
        for j in [0,1]:
            e=abs(ratio-sheet.iloc[:,10+j*2].to_numpy(float))
            f=abs(p-sheet.iloc[:,11+j*2].to_numpy(float))
            records.append([j+1,''.join(abc[k+1] for k in c),(e<1e-9).sum(),(f<1e-9).sum(),
                            np.max(e),np.max(f),(flags==sheet.iloc[:,14+j].to_numpy()).sum()])
    d=pd.DataFrame(records,columns='contrast columns fc_match p_match max_fc_error max_p_error flag_match'.split())
    d.to_csv(out/'triplets.csv',index=False)
    win=d[(d.fc_match==len(x))&(d.p_match==len(x))]
    assert list(win['columns'])==['EFG','GHI'] and win.flag_match.eq(len(x)).all()
    print(win.to_string(index=False))
    q=pd.DataFrame({'symbol':names,'excel_row':np.arange(len(x))+2})
    for key,c in [('first',(3,4,5)),('shift',(5,6,7)),('label',(6,7,8))]:
        q[key],q[key+'_p'],q[key+'_flag']=changes(x,c)
    a,b,c=(q[k+'_flag'] for k in ['first','shift','label'])
    q['intersection_before']=a&b
    q['intersection_aligned']=a&c
    print('Flag totals',a.sum(),b.sum(),c.sum(),'old new retained lost added',
          (a&b).sum(),(a&c).sum(),(a&b&c).sum(),(a&b&~c).sum(),(a&~b&c).sum())
    print('Old vs new opposite directions among double hits',
          sum(a&b&(q['first']*q['shift']<0)),sum(a&c&(q['first']*q['label']<0)))
    print('Change sign',sum(q['shift']*q['label']<0),'all shifts correlation',
          q['first'].corr(q['shift']),q['first'].corr(q['label']))
    q.to_csv(out/'rna_audit.csv',index=False,float_format='%.11g')
    # Include the paper threshold and a sensitivity near the minimum consistent cutoff.
    for cutoff in [.5699,.57,.5707,np.log2(1.5)]:
        def member(k):return (abs(q[k])>cutoff)&(q[k+'_p']<.05)
        print('Cutoff',cutoff,'intersections',sum(member('first')&member('shift')),
              sum(member('first')&member('label')))
    # Simple check for a global outlier. High agreement need not exclude sample differences.
    v=pd.DataFrame(np.log2(1+x),columns=list('BCDEFGHIJ'))
    v.corr().to_csv(out/'rna_similarity.csv',float_format='%.9g')
    return q


def moderate(z,x,p):
    # Reverse-fit two shared parameters of a moderated t from 1/5 of the table.
    # This is a numerical diagnostic. It does not identify software or original code.
    d=x.mean(axis=1)-z.mean(axis=1)
    rss=np.sum((z-z.mean(axis=1,keepdims=True))**2,axis=1)+np.sum((x-x.mean(axis=1,keepdims=True))**2,axis=1)
    train=np.arange(len(p))%5==1
    def predict(t):
        v,u=np.exp(t)
        return 2*special.stdtr(5+v,-abs(d)*np.sqrt((5+v)/((1/3+1/4)*(rss+u*v))))
    r=optimize.least_squares(lambda t:np.log(predict(t)[train]/p[train]),np.log([4,.1]),gtol=1e-13)
    err=abs(predict(r.x)-p)
    return [*np.exp(r.x),int(train.sum()),max(err[train]),max(err[~train])]


def protein(sheet,q,out):
    b=sheet.iloc[:,5:15].to_numpy(float)
    z=np.log2(b)
    assert len(b)==5921 and b.min()>0
    stats=[]
    for j in range(2):
        i=4+3*j
        est=np.log2(b[:,i:i+3].mean(axis=1)/b[:,:4].mean(axis=1))
        assert np.max(abs(est-sheet.iloc[:,15+2*j]))<1e-9
        p=sheet.iloc[:,16+2*j].to_numpy()
        stats.append(moderate(z[:,:4],z[:,i:i+3],p))
    f=pd.DataFrame(stats,columns='prior_df prior_variance fit_n fit_max test_max'.split())
    f.to_csv(out/'moderated.csv',index=False)
    print(f.to_string(index=False))
    arithmetic=sheet.iloc[:,[15,17]].to_numpy()
    geometric=np.c_[z[:,4:7].mean(axis=1),z[:,7:].mean(axis=1)]-z[:,:4].mean(axis=1,keepdims=True)
    masks={'workbook':sheet.iloc[:,19:21].fillna(0).to_numpy(bool)}
    for kind,x in [('arithmetic',arithmetic),('geometric',geometric)]:
        masks[kind]=(abs(x)>np.log2(1.5))&(sheet.iloc[:,[16,18]].to_numpy()<.05)
    rows=[]
    for kind,m in masks.items():
        good=m.all(axis=1)
        hits=set(sheet.loc[good,'Gene'].dropna())
        g=q[q.symbol.isin(hits)]
        old=g[g.intersection_before]
        new=g[g.intersection_aligned]
        rows.append([kind,int(good.sum()),len(hits),len(g),len(old),len(new),
                     ','.join(old.symbol),','.join(new.symbol)])
    t=pd.DataFrame(rows,columns='definition rows symbols RNA_joined before after before_symbols after_symbols'.split())
    t.to_csv(out/'protein_overlap.csv',index=False)
    print(t.to_string(index=False))


def main(folder,out,fetch):
    out.mkdir(exist_ok=True,parents=True)
    fs,qp,pdf,geo,soft=verify(folder,fetch=fetch)
    p,s=pd.read_excel(fs,sheet_name=[0,1]).values()
    q=transcript(s,geocheck(s,geo,soft,out),out)
    protein(p,q,out)
    calculate(pdf,s,p,out)
    bars(pdf,qp,out)


if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),'--fetch' in sys.argv[3:])
