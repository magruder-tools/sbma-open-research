"""External cohort context and explicitly hypothetical scale calculations."""
import csv, sys, hashlib
from pathlib import Path
from openpyxl import load_workbook
from check import table,HERE

groups={'carrier':['APOM','APOA1','ALB'],
        'red_cell':['HBA1','HBA2','HBB','CA1','CA2','BPGM','SLC4A1'],
        'platelet':['PF4','PPBP','GP1BA']}

def run(folder,out):
    target="jci.insight.176383.sdval.xlsx"
    with (HERE/'sources.tsv').open() as f:
        rec=next(q for q in csv.DictReader(f,delimiter='\t') if q['file']==target)
    path=Path(folder)/target
    assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
    wb=load_workbook(path,read_only=True,data_only=True)
    it=wb['Fig2 B.D+Fig3'].values
    next(it)
    assert list(next(it))==['Protein','Study','Log2FoldChange','se','t','P','padj','AboveLOD']
    data={(k,site):(z,se,p,q,lod) for k,site,z,se,t,p,q,lod in it}
    rows=[]
    for group,genes in groups.items():
        for name in genes:
            row=dict(group=group,gene=name)
            for site in ['NIH','UCL']:
                val=data.get((name,site),['']*5)
                for key,v in zip(['log2','se','p','padj','above_LOD'],val):
                    row[site+'_'+key]=v
            if (name,'NIH') in data and (name,'UCL') in data:
                row['passes']=all(row[s+'_p']<.05/13 and row[s+'_above_LOD']>50 for s in ('NIH','UCL')) and row['NIH_log2']*row['UCL_log2']>0
            else:row['passes']='unavailable'
            rows.append(row)
    table(out,'context',rows)
    # Percentage point changes from the two longitudinal group means, Table 2.
    fast,slow=.762,1.055
    scenarios=[dict(scenario='observed_relative_retention',factor=fast/slow),
               dict(scenario='baseline_only_multiplier_needed_in_fast',factor=slow/fast),
               dict(scenario='final_only_multiplier_needed_in_fast',factor=fast/slow),
               dict(scenario='baseline_fast_plus_25_percent_only',factor=1/1.25),
               dict(scenario='baseline_fast_plus_25_percent_with_remaining_relative_factor',factor=fast/slow*1.25)]
    for decrement in [.1,.2,.3]:
        scenarios.append(dict(scenario=f'proportional_to_RBC_decline_{decrement:.1f}_million_per_uL',factor=1-decrement/5.03))
    table(out,'scenarios',scenarios)
if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
