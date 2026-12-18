"""Read-only sensitivity analysis of repeat-boundary sequence recovery at shorter and longer anchors."""
from junctions import *
def widths(a):
    names=['repeat_unique','repeat_flank_classes','boundary_specificity']
    tables={n:[] for n in names}
    for k in (20,24,28):
        p=a.out
        if k!=24:
            p=a.inputs/f'width{k}';p.mkdir(exist_ok=True)
            shutil.copyfile(a.out/'replication_ranges.tsv',p/'replication_ranges.tsv')
            main(argparse.Namespace(out=p,inputs=a.inputs),W=k)
        for f in names:
            q=pd.read_csv(p/(f+'.tsv'),sep='\t')
            q['width']=k
            if f=='boundary_specificity':q=q[q.region.str.startswith('repeat_')].copy()
            tables[f].append(q)
    for k,v in tables.items():
        pd.concat(v).to_csv(a.out/(k+'_widths.tsv'),index=False,sep='\t',float_format='%.9g')
if __name__=='__main__':widths(arguments())
