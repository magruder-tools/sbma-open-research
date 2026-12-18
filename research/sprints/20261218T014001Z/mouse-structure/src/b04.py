"""B04. Reconcile Supplemental Table 2 gene rows with its summary and Fig. S11 source values.
The gene-level cache in inputs is intermediate, never a new dataset or independent validation.
"""
from common import *
from openpyxl import load_workbook
from collections import Counter
COMPARE=['26_M_minus_26_W','52_M_minus_52_W','52_ASO_minus_26_W','52_ASO_minus_26_M','52_ASO_minus_52_W','52_ASO_minus_52_M']
KEYS=['26W AR113Q vs 26W WT','52W AR113Q vs 52W WT','52W AR113Q ASO vs 26W WT',
      '52W AR113Q ASO vs 26W AR113','52W AR113Q ASO vs 52W WT','52W AR113Q ASO vs 52W AR113']
def read_book(a):
    book=load_workbook(source(a,'s011.xlsx'),data_only=True,read_only=True)
    summary=list(book['Number of DEGs'].values)
    records=[];checked=[]
    for i,ws in enumerate(book.worksheets[2:]):
        j=i//2;direction=['down','up'][i%2]
        assert ws.title.split(';')[0]==KEYS[j]
        assert (ws.title.endswith(' UP'))==(direction=='up')
        n=0
        for r in ws.iter_rows(min_row=2,values_only=True):
            if r[0] is None:continue
            gene,p,q,lfc,emd,typ,time,nlog=r[:8]
            assert time in ['26wk','52wk']
            if j==5 and direction=='down' and time=='26wk':
                checked.append(tuple(r[:8]))
                continue
            if j==3 and direction=='down':records.append(tuple(r[:8]))
            assert time==('52wk' if j in [1,4,5] else '26wk')
            yield ('gene',dict(contrast=COMPARE[j],direction=direction,gene=gene,cell=typ.replace('VE_Lhx2+Lhx9','VE_Lhx2'),
                  timepoint=time,q=q,emd=emd))
            n+=1
        print(ws.title,n,flush=True)
    assert Counter(records)==Counter(checked) and len(checked)==17387
    yield ('summary',summary)
def main(a):
    groups=[];summary=None
    for k,row in read_book(a):
        if k=='gene':groups.append(row)
        else:summary=row
    genes=pd.DataFrame(groups)
    assert genes.duplicated(['contrast','cell','gene']).sum()==0
    genes.to_csv(a.inputs/'s2_filtered.tsv.gz',sep='\t',index=False)
    counts=genes.groupby(['contrast','cell','direction']).size().to_dict()
    s=src_table(a)
    labels={'MI_Slc6a5':'MI_Gad2','VE_Lhx2_&_Lhx9':'VE_Lhx2'}
    f11={}
    for k in ['Fig. S11A','Fig. S11B']:
        w=s[k]
        for row in range(3,15):
            j=2+(row-3)//3;h=(row-3)%3
            if h>=2:continue
            for col in range(1,w.shape[1]):
                typ=w.iat[1,col].replace(' ','_')
                f11[(COMPARE[j],labels.get(typ,typ),['down','up'][h])]=int(w.iat[row-1,col])
    results=[]
    for j,k in enumerate(COMPARE):
        for values in summary[2:]:
            cell=values[0]
            for h,name in enumerate(['down','up']):
                key=(k,cell,name);expected=int(values[1+3*j+h]);actual=int(counts.get(key,0));plotted=f11.get(key)
                if j>=2:assert actual==plotted,(key,actual,plotted)
                results.append(dict(contrast=k,cell=cell,direction=name,gene_rows=actual,
                           summary=expected,summary_minus_rows=expected-actual,
                           S11=plotted,S11_minus_rows=(plotted-actual if plotted is not None else None)))
    df=pd.DataFrame(results)
    write(a,'B04_reconciliation',df)
    write(a,'B04_mismatches',df[df.summary_minus_rows!=0])
    savejson(a,'B04_check',dict(total_gene_rows_unique_within_contrast_and_cell=len(genes),
       rows_duplicate_across_DW_tabs=17387,duplicate_definition='all eight values match after allowing reordering',
       discrepant_summary_counts=int((df.summary_minus_rows!=0).sum()),
       discrepant_cell_types=int(df[df.summary_minus_rows!=0].cell.nunique()),
       s11_source_cells_checked=int(df.S11.notna().sum()),s11_mismatches=int((df.S11_minus_rows.dropna()!=0).sum()),
       s2_extra_downrows=int(df.summary_minus_rows.sum())))
if __name__=='__main__':main(args())
