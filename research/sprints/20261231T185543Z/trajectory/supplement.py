"""Compare S1/S2 numeric rows with GSE248085 without relying on row labels.

All reported row numbers include the column heading in row 1. No reassignment
of the original files. No expression fitting or claims about cause.
"""
import sys,io,itertools,zipfile
from collections import defaultdict
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from openpyxl import load_workbook
from source import save,checked
from related import isogenic,PR,CONTEXT

SUPP='gkae310_supplemental_files.zip'
EXTRA='RPS4Y1 RPS4X CRYZ TYW3 CNTN2 ZNF736 LYNX1 CAT BCOR PNMA3 FAM218A VEGFA PCDHGA7 MAFA BMPER WNT3A'.split()
def primary(folder):
    with zipfile.ZipFile(checked(folder,SUPP)) as s:
        raw=s.read('PE-CORE Supplementary Table.xlsx')
    wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    with zipfile.ZipFile(io.BytesIO(raw)) as arc:
        ss=ET.fromstring(arc.read('xl/sharedStrings.xml'))
        strings=[''.join(e.text or '' for e in r.findall('.//{*}t')) for r in ss.findall('{*}si')]
        for j,key in enumerate(['SBMA','SCA1'],1):
            name='Supplementary Table '+str(j)
            page=wb[name]
            assert page.sheet_state=='visible'
            a=list(page.values)
            # A second reader verifies physical cell addresses, labels, numbers and absence of formulas.
            x=ET.fromstring(arc.read('xl/worksheets/sheet%d.xml'%j))
            assert not x.findall('.//{*}f')
            cells=x.findall('.//{*}sheetData/{*}row')
            assert len(cells)==len(a)
            for i,row in enumerate(cells):
                assert row.get('r')==str(i+1) and row.get('hidden','0')=='0'
                for k,token in enumerate(a[i]):
                    cell=row.find("{*}c[@r='%s%d']"%(chr(65+k),i+1))
                    v=cell.find('{*}v').text
                    v=strings[int(v)] if cell.get('t')=='s' else float(v)
                    assert v==token
            d=pd.DataFrame(a[1:],columns=a[0]).set_index('Gene ID')
            assert d.index.is_unique and d.notna().all().all()
            assert list(d.columns[:6])==['Cluster','log2FoldChange','lfcSE','stat','pvalue','padj']
            yield key,d
    wb.close()

def scales(a):
    x=np.log(a[a.min(1)>0].astype(float))
    # exp(median(log(ratio))) per library. No further rescaling.
    return np.exp(np.median(x-x.mean(1,keepdims=True),axis=0))

def mapper(a):
    look=defaultdict(list)
    for j,row in enumerate(a):
        look[tuple(row)].append(j)
    def lookup(raw,tol=1e-7):
        y=np.rint(raw)
        ok=np.max(abs(raw-y),axis=1)<=tol
        z=[look.get(tuple(row),[]) if flag else [] for row,flag in zip(y.astype(int),ok)]
        return np.array([row[0] if len(row)==1 else -1 for row in z]),np.array([len(row) for row in z])
    return lookup

def rank_overlap(p,q):
    return np.intersect1d(p,q).size

def audit(folder,source,out):
    all_counts,_,_=isogenic(folder)
    results=defaultdict(list)
    for group,d in primary(source):
        hdr=dict(arm=group)
        # The only inputs to this part are the workbook column labels, the four normalized
        # values in each row and the four complete deposited count distributions.
        cols=list(d.columns[-4:])
        matrix=all_counts[cols].to_numpy(dtype=np.int64)
        factors=scales(matrix)
        normalized=d[cols].to_numpy()
        decoded=normalized*factors
        error=np.max(abs(decoded-np.rint(decoded)),axis=1)
        lookup=mapper(matrix)
        idx,nh=lookup(decoded)
        assert (idx>=0).all() and len(set(idx))==len(idx)
        assert np.array_equal(matrix[idx],np.rint(decoded))
        for t in [1.e-8,1.e-7,.01,.4999]:
            alt,_=lookup(decoded,t)
            assert np.array_equal(idx,alt)
        for p in itertools.permutations(range(4)):
            # Column names and values permuted together against the archived order.
            k,num=lookup(decoded[:,p])
            k2,num2=lookup(normalized[:,p]*factors)
            results['supplement_columns'].append(dict(**hdr,order=''.join(str(a+1) for a in p),
                  rows=len(idx),match_with_factor=(num==1).sum(),multiple=(num>1).sum(),
                  match_without_moving_factor=(num2==1).sum(),same_as_original=(k==idx).sum()))
        # Only now read and compare the row identifiers.
        gene=all_counts.index[idx]
        where=d.index.get_indexer(gene)
        assert min(where)>=0 and len(set(where))==len(d)
        original=all_counts.index.get_indexer(d.index)
        assert min(original)>=0
        fc=d.log2FoldChange.to_numpy()
        signed=np.sign(fc)
        assert (signed==signed[where]).all() and (d.Cluster.to_numpy()==d.Cluster.to_numpy()[where]).all()
        assert np.all(np.diff(fc)<=0) or group=='SCA1'
        assert np.all((np.abs(fc)>.60)&(d.padj<.05))
        true_lfc=np.log2((normalized[:,:2].mean(1)+1.e-12)/(normalized[:,2:].mean(1)+1.e-12))
        finite=np.minimum(normalized[:,:2].sum(1),normalized[:,2:].sum(1))>0
        assert (true_lfc*fc>0).all()
        fit=abs(d.stat.to_numpy()-fc/d.lfcSE.to_numpy())
        p_fit=abs(2*norm.sf(abs(d.stat.to_numpy()))/d.pvalue.to_numpy()-1)
        orig_log=np.log2((matrix[original,:2]/factors[:2]).mean(1)+1)-np.log2((matrix[original,2:]/factors[2:]).mean(1)+1)
        new_log=np.log2(normalized[:,:2].mean(1)+1)-np.log2(normalized[:,2:].mean(1)+1)
        for s,label in [(1,'positive'),(-1,'negative'),(0,'all')]:
            b=(signed==s) if s else np.ones(len(fc),dtype=bool)
            ix=np.flatnonzero(b)
            from_sums=(matrix[original[b]].sum(0)/normalized[b].sum(0))
            test,num=lookup(normalized*from_sums)
            for j in range(4):
                results['supplement_factors'].append(dict(**hdr,block=label,order=j+1,condition='corrected' if j<2 else 'parental',
                       all_rows_factor=factors[j],from_block_sums=from_sums[j],abs_error=abs(factors[j]-from_sums[j])))
            results['supplement_summary'].append(dict(**hdr,block=label,rows=b.sum(),
                unique_matches=(nh[b]==1).sum(),same_label=(where[b]==ix).sum(),set_size_preserved=rank_overlap(where[b],ix),
                same_all_values_at_printed_label=np.all(matrix[original[b]]==matrix[idx[b]],1).sum(),
                same_zero_pattern_at_printed_label=((matrix[original[b]]==0)==(normalized[b]==0)).all(1).sum(),
                zero_pattern_mapped=((matrix[idx[b]]==0)==(normalized[b]==0)).all(1).sum(),
                sum_factor_matches=(test[b]==idx[b]).sum(),max_round_error=error[b].max(),
                max_stat_error=fit[b].max(),max_p_relative_error=p_fit[b].max(),
                finite_ratios=(b&finite).sum(),lfc_within_point05=(b&finite&(abs(true_lfc-fc)<.05)).sum(),
                printed_rho=spearmanr(fc[b],orig_log[b]).statistic,
                mapped_rho=spearmanr(fc[b],new_log[b]).statistic,
                same_sign_printed=(orig_log[b]*fc[b]>0).sum(),same_sign_mapped=(new_log[b]*fc[b]>0).sum()))
            for k in [10,20,50,100]:
                if k>len(ix):continue
                for feature,z in [('magnitude',-abs(fc)),('raw_p',d.pvalue.to_numpy()),('adj_p',d.padj.to_numpy())]:
                    # Break ties by workbook row, also count ties across the cutoff.
                    order=ix[np.argsort(z[ix],kind='stable')]
                    top=order[:k]
                    results['supplement_priority'].append(dict(**hdr,block=label,metric=feature,top=k,
                       same_set=rank_overlap(top,where[top]),same_rank=(top==where[top]).sum(),
                       cutoff_tie=(z[order[k-1]]==z[order[k]]) if k<len(order) else False))
        for j,l in enumerate(where):
            results['supplement_rows'].append(dict(**hdr,numeric_row=j+2,matching_name_in_row=l+2,
                    block='positive' if signed[j]>0 else 'negative',same=j==l,unique=nh[j]==1))
        inv=np.argsort(where)
        assert np.array_equal(gene[inv],d.index)
        for symbol in dict.fromkeys(PR+sum(CONTEXT.values(),[])+EXTRA):
            r=dict(**hdr,symbol=symbol,listed=symbol in d.index)
            if r['listed']:
                j=d.index.get_loc(symbol); k=inv[j]
                r.update(printed_row=j+2,archive_match_for_printed_numbers=gene[j],
                       matched_numeric_row=k+2,listed_name_at_numeric_row=d.index[k],
                       printed_log2_corrected_vs_parental=fc[j],candidate_log2_corrected_vs_parental=fc[k],
                       printed_padj=d.padj.iloc[j],candidate_padj=d.padj.iloc[k])
            results['supplement_targets'].append(r)
    for name,rows in results.items():
        save(out,name,rows)

if __name__=='__main__':
    audit(*sys.argv[1:])
