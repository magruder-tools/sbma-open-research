"""Independent file-level check. No row or sample identifiers are printed."""
from pathlib import Path
import sys,hashlib
import duckdb
import pandas as pd
PARQUET={
 'X201SC23110522-Z01-F004_NPX.parquet':'9afc15632bcb386f4b78aaac89ac90249ff53963e4cf4e36391ff3d14663d3e7',
 'X201SC25020748-Z01-F001.parquet':'d5ceb10f67caceaaeece18d1b9160588f9f4da9d87bd42f63c87a04e10743309'}
ANNOT='PAD000016_community_annotated.sdrf.tsv'
DATA='Olink_CPA_SPIRO_GAHT_and_pregnancy.npx.csv'
SDRF='GAHT_pregnancy_metadata_SDRF.tsv'


def main(folder):
    p=Path(folder)
    db=duckdb.connect(config={'threads':1,'memory_limit':'700MB'})
    db.execute("create table d as select * from read_csv_auto(?,nullstr=['NA',''])",[str(p/DATA)])
    for j,(name,h) in enumerate(PARQUET.items()):
        f=p/name
        assert hashlib.sha256(f.read_bytes()).hexdigest()==h
        db.execute("create or replace table r as select * from read_parquet(?)",[str(f)])
        print('original',j,db.execute("""select count(*),count(distinct SampleID),
            count(distinct OlinkID),count(distinct DataAnalysisRefID) from r""").fetchone())
        val=db.execute("""
          select count(*),count(distinct r.SampleID),count(distinct r.OlinkID),
             count(*) filter (where r.SampleType='SAMPLE' and r.SampleID=d.SampleID),
             count(*) filter (where r.Count=d.Count),
             max(abs(r.NPX-d.NPX)),count(*) filter (where (r.NPX is null or isnan(r.NPX))<>(d.NPX is null))
          from r join d using(DataAnalysisRefID, WellID, OlinkID)""").fetchone()
        print('retained',j,val)
        assert val[:5]==([71,52][j]*5420,[71,52][j],5420,[61,42][j]*5420,[71,52][j]*5420)
        assert val[5]<5e-8 and val[6]==0
    assert hashlib.sha256((p/ANNOT).read_bytes()).hexdigest()=='3f805f16af5606a532717db188cdaea1089f7b3ebb34945d4ab3ffb98f940ba1'
    for j,f in enumerate([SDRF,ANNOT]):
        d=pd.read_csv(p/f,sep='\t')
        h='characteristics[phenotype]'
        assert (d[h]==d['factor value[phenotype]']).all()
        for arm in ['CPA','SPIRO']:
            a=d[d[h].str.startswith(arm+'_')].copy()
            a['v']=a['source name'].str.split('_').str[1].str[0]
            assert set(a.v)=={'0','6'}
            mis=(a.v=='0')!=a[h].str.endswith('baseline')
            print('metadata',j,arm,'entries',len(a),'mismatches',mis.sum(),
                'distinct',a.loc[mis,'source name'].nunique())


if __name__=='__main__':main(sys.argv[1])
