"""Cross-check GEO with public NCBI BioSample attributes. No raw XML copied to the results."""
from pathlib import Path
import json,sys,csv,time,hashlib,re,urllib.request,urllib.parse,xml.etree.ElementTree as ET
import pandas as pd
from source import save
def run(cache,out):
    d=Path(cache);d.mkdir(parents=True,exist_ok=True)
    a=pd.read_csv(Path(out)/'cord_runs.csv')
    b=pd.read_csv(Path(out)/'cord_ledger.csv',keep_default_na=False).set_index('gsm')
    assert len(a)==42 and a.biosample.is_unique and b.index.is_unique
    rows=[]
    for i in range(0,len(a),9):
        p=d/('mus-biosample-'+str(i)+'.json')
        part=a.iloc[i:i+9]
        s=part.biosample.str.removeprefix('SAMN').tolist()
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(
            dict(db='biosample',id=','.join(s),retmode='json'))
        if not p.exists():
            with urllib.request.urlopen(url,timeout=60) as r:raw=r.read()
            assert set(json.loads(raw)['result']['uids'])==set(s)
            p.write_bytes(raw);time.sleep(.6)
        data=json.loads(p.read_bytes())['result']
        assert set(data['uids'])==set(s)
        for m in part.itertuples():
            k=m.biosample.removeprefix('SAMN')
            z=data[k];x=ET.fromstring(z['sampledata'])
            assert m.biosample==z['accession'] and z['organism']=='Mus musculus'
            t=b.loc[m.gsm]
            vals={j.attrib['attribute_name']:j.text for j in x.findall('.//Attribute')}
            assert vals['tissue']=='Spinal cord' and vals['genotype']==t.genotype and vals['treatment']=={'N/A':'not applicable'}.get(t.treatment,t.treatment)
            rows.append(dict(gsm=m.gsm,biosample=m.biosample,group=m.group,
                        tissue=vals['tissue'],genotype=vals['genotype'],treatment=vals['treatment'],
                        age_label=vals.get('age'),fields=' '.join(sorted(vals)),
                        sex_or_gender_field=any('sex' in u.lower() or 'gender' in u.lower() for u in vals),
                        sex_term=bool(re.search(r'sex|gender|male',z['sampledata'],re.I)),
                        source_sha256=hashlib.sha256(z['sampledata'].encode()).hexdigest()))
    save(out,'cord_biosample',rows)
if __name__=='__main__':run(*sys.argv[1:])
