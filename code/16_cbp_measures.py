"""Transport-occupation exposure from County Business Patterns, 2008 and 2010
(averaged; both before every state's fentanyl arrival except the two 2012 states).
  484 truck transportation, 493 warehousing and storage, 492 couriers and messengers.
CBP excludes rail transportation (NAICS 482), so rail jobs cannot be measured here.
Suppressed employment (emp = 0 with an empflag) is estimated from establishment counts
by size class at class midpoints, then clipped to the flag's published range.
Usage: python3 16_cbp_measures.py CBP_DIR COUNTY_BASE_CSV OUT_CSV
"""
import sys, zipfile, io
import numpy as np, pandas as pd

cbp_dir, base_csv, out = sys.argv[1:4]
MID = {'n1_4': 2.5, 'n5_9': 7, 'n10_19': 14.5, 'n20_49': 34.5, 'n50_99': 74.5,
       'n100_249': 174.5, 'n250_499': 374.5, 'n500_999': 749.5, 'n1000': 1500}
FLAG = {'A': (0, 19), 'B': (20, 99), 'C': (100, 249), 'E': (250, 499), 'F': (500, 999),
        'G': (1000, 2499), 'H': (2500, 4999), 'I': (5000, 9999), 'J': (10000, 24999),
        'K': (25000, 49999), 'L': (50000, 99999), 'M': (100000, 1e7)}
CODES = {'------': 'total', '484///': 'truck', '493///': 'warehouse', '492///': 'courier'}

def year(yy):
    with zipfile.ZipFile(f'{cbp_dir}/cbp{yy}co.zip') as z:
        d = pd.read_csv(z.open(z.namelist()[0]), dtype={'fipstate': str, 'fipscty': str, 'naics': str})
    d.columns = d.columns.str.lower()
    d = d[d.naics.isin(CODES)].copy()
    d['fips'] = (d.fipstate + d.fipscty).astype(int)
    est_emp = sum(d[c] * m for c, m in MID.items() if c in d)
    lo = d.empflag.map(lambda f: FLAG.get(f, (np.nan, np.nan))[0])
    hi = d.empflag.map(lambda f: FLAG.get(f, (np.nan, np.nan))[1])
    supp = d.empflag.notna() & (d.emp == 0)
    d['emp_hat'] = np.where(supp, np.clip(est_emp, lo, hi), d.emp)
    d['supp'] = supp
    w = d.pivot_table(index='fips', columns='naics', values='emp_hat', aggfunc='sum').rename(columns=CODES)
    s = d.pivot_table(index='fips', columns='naics', values='supp', aggfunc='max').rename(columns=CODES)
    return w, s

base = pd.read_csv(base_csv, index_col='fips')
ws, ss = zip(*(year(y) for y in ('08', '10')))
emp = sum(w.reindex(base.index) for w in ws) / 2
supp = pd.concat(ss).groupby(level=0).max().reindex(base.index)
m = pd.DataFrame(index=base.index)
for k in ('truck', 'warehouse', 'courier'):
    emp[k] = emp[k].fillna(0)
    m[f'{k}_share'] = emp[k] / emp['total'] * 100
    m[f'{k}_suppressed'] = supp[k].fillna(False).astype(int)
m['transport_occ_share'] = m.truck_share + m.warehouse_share
m['total_emp'] = emp['total']
print(m.describe().T.round(3).to_string())
print('share of counties with suppressed trucking cell:', m.truck_suppressed.mean().round(3))
m.to_csv(out)
