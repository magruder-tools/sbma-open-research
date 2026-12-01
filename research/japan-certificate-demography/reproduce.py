#!/usr/bin/env python3
"""Descriptive decomposition of certificate counts, not disease prevalence.
All person counts are public aggregate cells; no individual records.
Run in any directory. Python standard library only.
"""
import csv
from decimal import Decimal as D
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGES = ["0_9","10_19","20_29","30_39","40_49","50_59","60_69","70_74","75plus"]
POP_BANDS = {
    "0_9": ["0_4","5_9"], "10_19": ["10_14","15_19"],
    "20_29": ["20_24","25_29"], "30_39": ["30_34","35_39"],
    "40_49": ["40_44","45_49"], "50_59": ["50_54","55_59"],
    "60_69": ["60_64","65_69"], "70_74": ["70_74"], "75plus": ["75plus_regrouped"]
}
with (HERE/"certificate_age_counts.csv").open(newline="") as f:
    annual = {int(r["fiscal_year"]): r for r in csv.DictReader(f)}
with (HERE/"population_5year_bands.csv").open(newline="") as f:
    pop_raw = {r["age_group"]: r for r in csv.DictReader(f)}

def count(year, age):
    return D(annual[year]["age_"+age])

def population(year, age):
    field = f"april_{year+1}_thousand"
    return sum(D(pop_raw[a][field]) for a in POP_BANDS[age])*1000

def total(year):
    return D(annual[year]["total"])
    
def final(num):
    return f"{num:.6f}"

def write_csv(name, rows):
    with (HERE/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

assert sorted(annual) == list(range(2015,2026))
annual_results = []
for year in sorted(annual):
    n=total(year)
    assert sum(count(year,a) for a in AGES)==n, (year,"row total inconsistent")
    n_60plus=sum(count(year,a) for a in ["60_69","70_74","75plus"])
    n_75plus=count(year,"75plus")
    annual_results.append({
        "fiscal_year":year,"totals_reconcile":True,"total":int(n),
        "age_60plus":int(n_60plus),"share_60plus_pct":final(n_60plus*100/n),
        "age_75plus":int(n_75plus),"share_75plus_pct":final(n_75plus*100/n),
        "under75_eligibility_ceiling_pct":final((n-n_75plus)*100/n)
    })
write_csv("annual_summary.csv",annual_results)
for year in [2015,2018,2025]:
    # Printed population denominator cells are rounded to thousands.
    # Retain the actual summed age-band count; verify discrepancy <= 3000.
    band_total=sum(population(year,a) for a in AGES)
    printed=D(pop_raw["total_reported"][f"april_{year+1}_thousand"])*1000
    assert abs(band_total-printed)<=3000

details=[]
summary=[]
for baseline in [2015,2018]:
    target=2025
    fwd=D(0); rev=D(0)
    for a in AGES:
        c0,c1=count(baseline,a),count(target,a)
        p0,p1=population(baseline,a),population(target,a)
        r0,r1=c0/p0,c1/p1
        expected=r0*p1
        expected_reverse=r1*p0
        fwd+=expected; rev+=expected_reverse
        details.append({
            "baseline_fiscal_year":baseline,"target_fiscal_year":target,"age_band":a,
            "baseline_certificates":int(c0),"target_certificates":int(c1),
            "baseline_resident_population_rounded":int(p0),"target_resident_population_rounded":int(p1),
            "baseline_certificates_per_100000_residents":final(r0*100000),
            "target_certificates_per_100000_residents":final(r1*100000),
            "expected_target_if_baseline_age_ratios_fixed":final(expected),
            "population_count_and_mix_component":final(expected-c0),
            "within_band_ratio_component":final(c1-expected)
        })
    c0,c1=total(baseline),total(target)
    delta=c1-c0
    dem=fwd-c0; rat=c1-fwd
    dem_rev=c1-rev; rat_rev=rev-c0
    sym_dem=(dem+dem_rev)/2
    sym_rat=(rat+rat_rev)/2
    assert abs(dem+rat-delta)<D("1e-20")
    assert abs(sym_dem+sym_rat-delta)<D("1e-20")
    summary.append({
        "baseline_fiscal_year":baseline,"target_fiscal_year":target,
        "baseline_count":int(c0),"target_count":int(c1),"observed_change":int(delta),
        "observed_change_pct":final(delta/c0*100),
        "expected_target_if_baseline_ratios_fixed":final(fwd),
        "population_count_and_mix_component":final(dem),
        "within_band_ratio_component":final(rat),
        "expected_baseline_if_target_ratios_fixed":final(rev),
        "symmetric_population_component":final(sym_dem),
        "symmetric_ratio_component":final(sym_rat)
    })
write_csv("decomposition_by_age.csv",details)
write_csv("decomposition_summary.csv",summary)
print("Verified 11 annual totals; all age-band counts reconcile.")
for r in summary:
    print(f"{r['baseline_fiscal_year']}–2025: observed +{r['observed_change']}; "
          f"constant-ratio expected {r['expected_target_if_baseline_ratios_fixed']}; "
          f"population component {r['population_count_and_mix_component']}; "
          f"within-band ratio component +{r['within_band_ratio_component']}")
