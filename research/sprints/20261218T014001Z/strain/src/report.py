"""X10 and X11. Equal-position RNA contrasts and calibration, laboratory mouse references only."""
from pathlib import Path
import sys,os
import pandas as pd,numpy as np
from balance import balance,six,cor
root=Path(__file__).resolve().parents[1]
def read(counts,k=31):
    hdr=['run','id']+[v+str(i) for i in range(4) for v in ('b','a','e')]
    a=pd.read_csv(counts,sep='\t',names=hdr)
    b=pd.read_csv(f'rb{k}.tsv',sep='\t',names=['id','chr','pos','gene','ref','candidate'])
    c=pd.read_csv('groups.tsv',sep='\t',dtype=str)
    x=a.merge(c[['run','study','group']],validate='many_to_one').merge(b,on='id',validate='many_to_one')
    assert len(x)==len(a) and not x.duplicated(['run','id']).any()
    return x
def counts(a,i=2):
    q=a.groupby('id')[[s+str(i) for s in 'bae']].sum()
    q.columns=['b','a','e']
    q=q.join(a.drop_duplicates('id').set_index('id')[['gene','chr']])
    q['n']=q.a+q.b
    q['f']=q.a/q.n
    return q
def summary(x):
    y=x.query('n>0')
    n=y.n.sum()
    return dict(sites=len(y),genes=y.gene.nunique(),base_votes=n,third_base=x.e.sum(),
               fraction=y.f.mean(),genes_equal=y.groupby('gene').f.mean().mean(),
               pooled=y.a.sum()/n if n else None,majority_A=(y.a>y.b).sum(),ties=(y.a==y.b).sum(),
               mixed=((y.b>0)&(y.a>0)).sum())
def ranks(v):
    if v.notna().sum()<19:return None,None,None
    th=v.nsmallest(6).max()
    lo=set(v.index[v<th]);ties=set(v.index[v==th]);remain=6-len(lo)
    u=set(six)
    m=len(lo&u)+max(0,remain-len(ties-u))
    n=len(lo&u)+min(remain,len(ties&u))
    return m,n,','.join(str(i) for i in sorted(lo|ties)) if len(lo|ties)==6 else 'tie'
def main(src,dest):
    assert root!=dest and root not in dest.parents
    dest.mkdir(exist_ok=True,parents=True)
    os.chdir(src)
    def save(rows,file):
        pd.DataFrame(rows).to_csv(dest/(file+'.csv'),index=False,float_format='%.9g')
    first=read('counts.tsv')
    later=read('later.tsv')
    assert first.run.nunique()==54 and later.run.nunique()==26
    tissue=pd.read_csv('tissues.csv')
    qt=[];summ=[];slices=[];by_depth=[];same=[];by_run=[];by_chr=[];markers=[]
    for block,source in [('first',first),('second',later)]:
        for (study,group,run),s in source.groupby(['study','group','run']):
            tags=dict(block=block,GSE=study,group=group,run=run)
            q=counts(s)
            summ.append(dict(**tags,**summary(q)))
            if study not in ('260764','193539'):continue
            for j in [0,1,2,3]:
                z=counts(s,j)
                for depth in ([1,3,5,10] if j==2 else [1]):
                    qt.append(dict(**tags,filter=j,depth=depth,**summary(z[z.n>=depth])))
            v=q.join(tissue.set_index('gene'),on='gene',validate='many_to_one')
            for rule,lab in [('fourfold','Liver'),('fourfold','Limb_Muscle'),('pair','Liver'),
                             ('pair','Limb_Muscle'),('broad',True)]:
                s0=v[v[rule]==lab]
                slices.append(dict(**tags,rule=rule,subset=lab,**summary(s0)))
        sbma=source[source.study=='193539']
        g={k:counts(s) for k,s in sbma.groupby('group')}
        idx=pd.concat([x.f.rename(k) for k,x in g.items()],axis=1).dropna().index
        runs={k:counts(s) for k,s in sbma.groupby('run')}
        all12=pd.concat([x.f.rename(k) for k,x in runs.items()],axis=1).dropna().index
        for subset,ids in [('three_groups',idx),('twelve_libraries',all12)]:
            for group,t in g.items():
                cut=t.loc[ids]
                same.append(dict(block=block,subset=subset,group=group,**summary(cut)))
                if subset=='three_groups':
                    for chrom,u in cut.groupby('chr'):
                        by_chr.append(dict(block=block,group=group,chr=chrom,**summary(u)))
            for name,s in runs.items():
                t=s.loc[s.index.intersection(ids)]
                by_run.append(dict(block=block,subset=subset,run=name,group=sbma.loc[sbma.run==name,'group'].iloc[0],**summary(t)))
        w=g['W']
        for depth in [1,3,5,10,20]:
            for name,mask in [('six',w.chr.isin(six)),('others',~w.chr.isin(six))]:
                t=w[(w.n>=depth)&mask]
                by_depth.append(dict(block=block,subset=name,depth=depth,**summary(t)))
        for scope in ['broad','Liver','Limb_Muscle']:
            part=sbma.merge(tissue,on='gene',validate='many_to_one')
            part=part[part.broad.eq(True) if scope=='broad' else part.fourfold.eq(scope)]
            for group,p in part.groupby('group'):
                y=counts(p)
                for rule,x in [('all',y),('shared',y.loc[y.index.intersection(idx)])]:
                    markers.append(dict(block=block,subset=scope,sites_used=rule,group=group,**summary(x)))
    for rows,name in [(summ,'libraries'),(qt,'quality'),(slices,'tissues'),(same,'shared'),(by_depth,'depth'),
                     (by_chr,'shared_chr'),(by_run,'shared_run'),(markers,'pooled_markers')]:save(rows,name)
    chrom=[];comp=[];balance_tables=[[],[],[]]
    for k in [31,23,21]:
        full=pd.concat([read(r+f'.{k}.tsv',k) for r in ['SRR6829626','SRR6829632']])
        initial=first if k==31 else read(f'by{k}.tsv',k)
        blocks=[('prefix',initial),('first',pd.concat([initial[initial.group!='MN1'],full]))]
        if k==31:blocks.append(('second',pd.concat([later,full])))
        for block,a in blocks:
            g={s:counts(d) for s,d in a.groupby('group')}
            for (group,run),s in a[a.group.isin(['MN1','W','B6_neurons'])].groupby(['group','run']):
                g[group+'_'+run]=counts(s)
            q={name:y[y.n>0].groupby('chr').f.mean().reindex(range(1,20)) for name,y in g.items()}
            w=q['W'].values
            for name,x in g.items():
                attr=dict(bases=k,W_block=block,reference=name)
                v=q[name];lo,hi,lowest=ranks(v)
                all19=v.notna().sum()==19
                comp.append(dict(**attr,**summary(x),autosomes=v.notna().sum(),
                     Pearson=cor(w,v.values) if all19 else None,RMS=np.mean((w-v.values)**2)**.5 if all19 else None,
                     low_min=lo,low_max=hi,low_chr=lowest))
                if name in ['W','D','T','MN1','MN1_secondary','NSC34','N2a','B6_neurons'] or name.startswith('MN1_SRR'):
                    for j,u in x.groupby('chr'):
                        if (u.n>0).sum():chrom.append(dict(**attr,chr=j,**summary(u)))
            if block!='prefix':
                z=pd.concat([g[h][['a','b']].add_prefix(h+'_') for h in ['W','MN1']],axis=1,join='inner')
                z=z.join(g['W'][['chr','gene']])
                for j,t in enumerate(balance(z,k,block)):balance_tables[j].append(t)
    save(comp,'compare')
    save(chrom,'chromosomes')
    for name,t in zip(['balance','one_vote','residual'],balance_tables):
        save(pd.concat(t,ignore_index=True),name)
    print('Wrote all comparisons to',dest)
    for f in sorted(dest.glob('*.csv')):
        if (root/'results'/f.name).exists():
            pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(root/'results'/f.name),rtol=1e-7,atol=1e-9)
            print('Reproduced',f.name)
if __name__=='__main__':
    main(*(Path(x).resolve() for x in sys.argv[1:]))
