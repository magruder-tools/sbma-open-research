"""Directional agreement among selected public rows. No assumed full set of tested genes."""
import itertools,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from source import checked, save
from estimates import tables,orthologs,HST,MST

def sets(path):
    def read(file):
        return json.loads(checked(path,file+'.json').read_bytes())
    assert read('ver')==99
    result={};info=[]
    for ident in [72172,72163,69278,611105,163210]:
        tag=str(ident)
        r=read('r'+tag)
        assert r['stId']=='R-HSA-'+tag and r['speciesName']=='Homo sapiens'
        name=r['stId']
        raw=read('parts'+tag)
        entities=[e for obj in raw for e in obj['refEntities'] if e['schemaClass'] in ('ReferenceGeneProduct','ReferenceIsoform')]
        assert all(len(e['displayName'].split())==2 and e['displayName'].startswith('UniProt:') for e in entities)
        members={e['displayName'].split()[1] for e in entities}
        info.append(dict(code=name,term=r['displayName'],version=r['stIdVersion'],records=len(raw),
                    distinct_proteins=len({e['identifier'] for e in entities}),distinct_symbols=len(members)))
        result[name]=members
    obj=read('terms')
    assert any(t['id']=='GO:0005681' and t['name']=='spliceosomal complex' for t in obj['results'])
    pages=[read('go0005681_'+str(j)) for j in range(1,18)]
    data=pd.DataFrame([t for page in pages for t in page['results']])
    assert all(page['numberOfHits']==len(data) for page in pages) and data.id.is_unique and data.taxonId.eq(9606).all()
    keep=data[data.qualifier=='part_of']
    for label,q in [('GO:0005681',keep),('GO:0005681_noIEA',keep[keep.goEvidence!='IEA']),
                    ('GO:0005681_direct',keep[keep.goId=='GO:0005681'])]:
        result[label]=set(q.symbol)
        info.append(dict(code=label,term='spliceosomal complex',version='QuickGO snapshot',records=len(q),
                         distinct_proteins=q.geneProductId.nunique(),distinct_symbols=q.symbol.nunique()))
    result['splicing_intersection']=result['GO:0005681']&result['R-HSA-72172']
    result['splicing_union']=result['GO:0005681']|result['R-HSA-72172']
    return result,info

def clean(d,mode,side,pair):
    a=d[d.valid].copy()
    if mode=='symbol':
        a['key']=a.symbol.str.upper()
        a=a[~a.key.isin(['NA',''])].copy()
        a['gene']=a.key
    else:
        a=a[a.entrez.str.fullmatch('[0-9]+')].copy()
        c=pair.set_index('entrez_'+side)
        a['key']=a.entrez.map(c.symbol_h)
        a['gene']=a.key
        if mode=='exact':a=a[a.entrez.map(c['symbol_'+side]).eq(a.symbol)]
        a=a[a.key.notna()].copy()
    unique=~a.key.duplicated(keep=False)
    return a[unique].set_index('key')[['id','symbol','entrez','gene','beta','ratio','baseMean','padj']]

def joined(folder,mode):
    pair=orthologs(folder)
    assert pair.symbol_h.is_unique
    t=tables(folder)
    return {k:clean(t[k],mode,'h' if k in HST else 'm',pair) for k in HST+MST}

def agree(q):
    n=len(q)
    if not n:return dict(n=0)
    a=q.beta_h.to_numpy()
    b=q.beta_m.to_numpy()
    assert (a*b!=0).all()
    ph=a>0;pm=b>0
    pp=(ph&pm).sum();nn=(~ph&~pm).sum()
    expected=ph.mean()*pm.mean()+(1-ph.mean())*(1-pm.mean())
    return dict(n=n,pos_pos=pp,neg_neg=nn,pos_neg=(ph&~pm).sum(),neg_pos=(~ph&pm).sum(),
          same=pp+nn,opposite=n-pp-nn,fraction=(pp+nn)/n,by_margins=expected,
          difference=(pp+nn)/n-expected,
          mean_h=a.mean(),mean_m=b.mean(),median_h=np.median(a),median_m=np.median(b),
          spearman=spearmanr(a,b).statistic if n>=3 else np.nan,
          spearman_scaled=spearmanr(q.ratio_h,q.ratio_m).statistic if n>=3 else np.nan)

def filters(u):
    return [('all',u),('one_se',u[u.ratio_m.abs()>1]),('1.96_se',u[u.ratio_m.abs()>1.96])]

def run(folder,annotations,out):
    groups,info=sets(annotations)
    save(out,'pathway_sources',info)
    cross=[];cover=[];paths=[];temporal=[];reference=[];genes=[]
    for mode in ['mgi','exact','symbol']:
        m=joined(folder,mode)
        common=m['3m'].index.intersection(m['12m'].index).intersection(m['18m'].index)
        for k,tab in m.items():
            cover.append(dict(bridge=mode,stage=k,n_mappable=len(tab)))
        for h,mouse in itertools.product(HST+['both','only_d28T'],MST):
            x=m[h] if h in HST else m['d28T'].loc[m['d28T'].id.isin(m['d21'].id)==(h=='both')]
            y=m[mouse]
            q=x.join(y,lsuffix='_h',rsuffix='_m',how='inner')
            if mode=='mgi' and h=='d28T':
                for gene,r in q.iterrows():
                    genes.append(dict(gene=gene,mouse_age=mouse,human_id=r.id_h,mouse_id=r.id_m,
                        h=r.beta_h,m=r.beta_m,se_units_m=r.ratio_m,agreement=r.beta_h*r.beta_m>0))
            for scope,subset in [('per_file',q),('shared_mouse',q.loc[q.index.isin(common)])]:
                for cut,r in filters(subset):
                    cross.append(dict(bridge=mode,human=h,mouse=mouse,scope=scope,cut=cut,
                          mapped_h=len(x),mapped_m=len(y),**agree(r)))
                    if mode=='mgi' and h in ('d28T','both'):
                        for name,members in groups.items():
                            t=r[r.index.isin(members)]
                            paths.append(dict(pathway=name,human=h,mouse=mouse,scope=scope,cut=cut,
                               symbols=len(members),mapped_h=x.index.isin(members).sum(),
                               mapped_m=y.index.isin(members).sum(),n_total=len(r),**agree(t)))
            if h=='d28T' and mouse=='12m':
                for name,members in dict(all=set(x.index)|set(y.index),**groups).items():
                    u=x.index.intersection(members)
                    v=y.index.intersection(members)
                    k=u.intersection(v)
                    reference.append(dict(pathway=name,bridge=mode,human_list=len(u),mouse_list=len(v),both=len(k),
                        fraction_h_in_m=len(k)/len(u) if len(u) else np.nan,
                        fraction_m_in_h=len(k)/len(v) if len(v) else np.nan))
        if mode=='mgi':
            for i,j in itertools.combinations(MST,2):
                t=m[i].join(m[j],how='inner',lsuffix='_h',rsuffix='_m')
                for name,members in dict(all=set(t.index),**groups).items():
                    subset=t[t.index.isin(members)]
                    temporal.append(dict(earlier=i,later=j,set=name,**agree(subset)))
    for k,tab in [('conservation',cross),('mapping',cover),('pathway_agreement',paths),
                  ('pathway_coverage',reference),('age_comparison',temporal),('human_mouse',genes)]:
        save(out,k,tab)

if __name__=='__main__':
    run(*sys.argv[1:])
