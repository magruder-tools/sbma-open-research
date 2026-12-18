"""R17b–d. External platelet signals and specificity controls. Use published summaries only."""
from variants import *
from lxml import etree
import hashlib
FILES={'PMC3335296.xml':'36d673094608158c31d94ceab537bf038dca282a4df6cb0a6d6fec1509d186e5',
    '8196183_1.xlsx':'f0333ca3cf5c4f474be2529b826bd7b6d6feec3db09dad4fe6043d461c09c5f5',
    '8196183_2.xlsx':'4f0b7f16389acdf94b08daaa101852a90cabb0aa11fedfa8d8008bff17f46ed9',
    'bloodBLD2019004776-suppl4.xlsx':'023cd8dbf503796de2d3f14673fe5bc22cd1f9690aa24d1fb1db2c7e4fa4580d',
    'release3.xlsx':'ef8b697e834102014da6a158002e7b2c364ca6b34146967cbcbef46964cf298d'}
FLAGS=['A','Z','AZ','gieg','other','gps','granule','release','platelet']


def source(d,key):
    p=Path(d)/key
    assert hashlib.sha256(p.read_bytes()).hexdigest()==FILES[key]
    if key.endswith('.xml'):return etree.parse(str(p))
    return openpyxl.load_workbook(p,data_only=True,read_only=True)


def matching(t,p,sun,d):
    wb=openpyxl.load_workbook(sun,data_only=True,read_only=True)
    od={r[1]:r[5]for r in list(wb['ST3'].values)[3:] if r[1]}
    t['uni']=t.oid.map(od)
    single=t.uni.str.fullmatch('[A-Z0-9]{6}|[A-Z0-9]{10}',na=False)&~t.uni.duplicated(False)
    t['clean']=single
    genes=source(d,'PMC3335296.xml').find('.//table-wrap[@id="T1"]')
    r=[[''.join(x.itertext()).strip() for x in tr]for tr in genes.iter('tr')][1:]
    assert len(r)==85 and all(a[2].startswith('rs')for a in r)
    by=sorted(set(a[2] for a in r))
    g=[]
    for rs in by:
        y=p[p.rs==rs]
        hits=t[t.oid.isin(y.oid)]
        g.append(dict(**measure(hits,rs),traits=' '.join(sorted(set(a[1]for a in r if a[2]==rs))),
                    discovery_hits=len(y),region=y.id.iloc[0]if len(y)else''))
    save('gieger',g)
    other=[q for q in by if q not in [A,Z]]
    for k,u in [('A',[A]),('Z',[Z]),('AZ',[A,Z]),('gieg',by),('other',other),('near7',['rs342293','rs342298'])]:
        t[k]=t.oid.isin(p.loc[p.rs.isin(u),'oid'])
    t['other_only']=t.other&~t.AZ
    t['any_locus']=t.gieg|t.AZ
    count=p.groupby('oid').size()
    t['sentinel_count']=t.oid.map(count).fillna(0)
    W=source(d,'bloodBLD2019004776-suppl4.xlsx')
    q=[row for row in W.worksheets[6].iter_rows(min_row=3,max_col=9,values_only=True)]
    assert len(q)==123
    for k,mask in [('gps',lambda a:a[1]<0),('granule',lambda a:a[7]is True),
                   ('gps_up',lambda a:a[1]>0),('literature',lambda a:a[8]is True)]:
        t[k]=t.uni.isin([a[2]for a in q if mask(a)])&single
        t[k+'_gene']=t.name.isin([a[0]for a in q if mask(a)])
    re=source(d,'release3.xlsx').worksheets[0]
    q=list(re.iter_rows(min_row=3,max_col=5,values_only=True))
    assert len(q)==318
    t['release']=t.uni.isin([a[0]for a in q])&single
    t['release_gene']=t.name.isin([a[1]for a in q])
    t['release_first']=t.uni.isin([str(a[0]).split(';')[0]for a in q])&single
    pt=source(d,'8196183_2.xlsx').worksheets[0]
    t['platelet']=t.uni.isin([a[0]for a in pt.iter_rows(min_row=3,max_col=1,values_only=True)])&single
    cp=source(d,'8196183_1.xlsx').worksheets[1]
    copies={}
    for a in cp.iter_rows(min_row=2,max_col=10,values_only=True):
        if a[0]and a[2]==1 and isinstance(a[9],(float,int))and a[9]>0:
            copies[a[0]]=max(copies.get(a[0],0),a[9])
    t['copies']=t.uni.map(copies).where(single)
    return t


def assess(v,g):
    z=measure(v,g)
    for k in FLAGS:z[k]=sum(v[k])
    e=v.dropna(subset=['copies'])
    z['n_copy']=len(e)
    if len(e):
        z['median_copies']=e.copies.median()
        if len(e)>=10:
            for k in ['diffd','ndelta','udelta','cells','base']:
                z['copy_'+k]=spearmanr(e.copies,e[k]).statistic
    return z


def test(t):
    rows=[assess(t,'all'),assess(t[t.clean],'clean')]
    group=FLAGS+['other_only','any_locus','near7','gps_up','literature','release_first','gps_gene','granule_gene','release_gene']
    for k in group:
        a=t if k in ['A','Z','AZ','gieg','other','other_only','any_locus','near7']else t[t.clean]
        rows.append(assess(a[a[k]],k))
        rows.append(assess(a[~a[k]],'no_'+k))
        if k!='platelet':
            rows.append(assess(a[a[k]&a.platelet],'platelet_'+k))
            rows.append(assess(a[~a[k]&a.platelet],'platelet_except_'+k))
    for k,mask in [('no_sig',~(t.Nonly|t.Uonly|t.sig)),('no_AZ',~t.AZ),('high',t.cells>.10),
                   ('low',t.cells<=.10),('complete',(t.U==1)&(t.N==1)),('outside_platelet',~t.platelet),
                   ('orig',~t.new),('new',t.new)]:
        for f in ['AZ','gieg','other','near7','any_locus']:
            rows.append(assess(t[mask&t[f]],k+'_'+f))
            rows.append(assess(t[mask&~t[f]],k+'_no_'+f))
    save('compartments',rows)
    save('markers',t.loc[t.sig,['name','oid','rep','opposite','cells']+FLAGS+['near7','clean','copies']])
    return pd.DataFrame(rows)


def specific(t):
    out=[]
    for lab,df in [('all',t),('high',t[t.cells>.10]),('new',t[t.new]),('orig',t[~t.new]),
              ('nonhit',t[~(t.Nonly|t.Uonly|t.sig)]),('copy',t[t.copies.notna()])]:
        for k in ['AZ','gieg','other','other_only','near7','platelet','release','copies']:
            if k=='copies' and lab!='copy':continue
            u=df[df.clean]if k in ['platelet','release']else df
            for num,cols in enumerate([[],['cells'],['cells','base','K','cv_pct','sentinel_count']]):
                a=u.dropna(subset=cols+[k,'diffd'])
                m=np.c_[np.ones(len(a)),pd.get_dummies(a[['panel','dilution']],drop_first=True,dtype=float)]
                if cols:m=np.c_[m,rankdata(a[cols].to_numpy(dtype=float),axis=0)]
                y=rankdata(a[[k,'diffd','ndelta','udelta','diffz']].to_numpy(dtype=float),axis=0)
                d=y-m @ np.linalg.lstsq(m,y,rcond=None)[0]
                if np.linalg.norm(d[:,0])<1e-6:continue
                out.append(dict(group=lab,term=k,n=len(d),adjustment=num,
                    **dict(zip(['gap','nih','ucl','std_gap'],np.corrcoef(d.T)[0,1:]))))
    save('conditional',out)


if __name__=='__main__':
    sbma,sun,d=sys.argv[1:4]
    x=matching(*data(sbma,sun),sun,d)
    v=test(x)
    print(v[v.group.isin(FLAGS+['other_only','any_locus','near7','gps_gene','release_first','granule_gene'])][
       ['group','n','both','gap_pos','gap','disc6','same40','AZ','Z','n_copy','copy_diffd']].round(3).to_string(index=False))
    specific(x)
