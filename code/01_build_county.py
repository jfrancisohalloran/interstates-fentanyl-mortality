"""Build the county analysis file, approximating Model 3 of an earlier county study of drug deaths.

Deviations from that study, all forced by public data:
  - Outcome: NCHS model-based all-race drug poisoning death rate, mean of 2014-16
    (the study: NH-white age-adjusted rate from restricted MCD files; its Table A7
    shows all-race results are very similar).
  - Covariates: Census 2000 SF3 values via the Census "USA Counties" compendium.
    Poverty is the SAIPE 2000 estimate; work disability is proxied by the share of
    the civilian noninstitutionalized population aged 21-64 with any disability.
  - Missing prescribing: state-median imputation (the study: MCMC multiple imputation).
Usage: python3 01_build_county.py DATA_DIR OUT_DIR
"""
import sys, glob, os
import numpy as np, pandas as pd, geopandas as gpd

D, O = sys.argv[1], sys.argv[2]

# ---- USA Counties items -------------------------------------------------------
ITEMS = {
    'pov': 'IPE120200D', 'mhhi': 'IPE010200D', 'pubassist_n': 'INC450200D',
    'hh_sample': 'HSD410200D', 'ba_pct': 'EDU685200D', 'pop16': 'LFE010200D',
    'employed': 'LFE050200D', 'dis2164': 'POP940200D', 'nodis2164': 'POP960200D',
    'm15': 'POP430200D', 'm_sep': 'POP460200D', 'm_div': 'POP480200D',
    'f15': 'POP530200D', 'f_sep': 'POP560200D', 'f_div': 'POP580200D',
    'fam_mc_kids': 'HSD520200D', 'fam_m_kids': 'HSD550200D', 'fam_f_kids': 'HSD580200D',
    'vets': 'VET010200D', 'nonvets': 'VET510200D', 'pop2000': 'AGE010200D',
    'pop65': 'AGE760200D', 'nhw_pct': 'RHI805200D', 'nhw_n': 'RHI800200D',
}
need = set(ITEMS.values())
found = {}
for f in sorted(glob.glob(os.path.join(D, 'usac', '*.xls'))):
    if os.path.basename(f)[:3] not in {v[:3] for v in need - set(found)}:
        continue
    for sh, df in pd.read_excel(f, sheet_name=None).items():
        hit = [c for c in df.columns if c in need and c not in found]
        if hit:
            df = df.set_index(df['STCOU'].astype(int))
            for c in hit:
                found[c] = df[c]
missing = need - set(found)
assert not missing, missing
u = pd.DataFrame({k: found[v] for k, v in ITEMS.items()})
u.index.name = 'fips'

state_mhhi = u.loc[u.index % 1000 == 0, 'mhhi']
u = u[u.index % 1000 != 0].copy()
u['st'] = u.index // 1000
u['inc_ratio'] = u.st.map(lambda s: state_mhhi.get(s * 1000, np.nan)) / u.mhhi * 100
u['pubassist'] = u.pubassist_n / u.hh_sample * 100
u['nodegree'] = 100 - u.ba_pct
u['notworking'] = (1 - u.employed / u.pop16) * 100
u['workdis'] = u.dis2164 / (u.dis2164 + u.nodis2164) * 100
u['divsep'] = (u.m_sep + u.m_div + u.f_sep + u.f_div) / (u.m15 + u.f15) * 100
u['singlepar'] = (u.fam_m_kids + u.fam_f_kids) / (u.fam_mc_kids + u.fam_m_kids + u.fam_f_kids) * 100
u['vet_pct'] = u.vets / (u.vets + u.nonvets) * 100
u['age65_pct'] = u.pop65 / u.pop2000 * 100

# ---- ERS codes ------------------------------------------------------------------
r = pd.read_excel(os.path.join(D, 'rucc2003.xls'))
r = r.set_index(r['FIPS Code'].astype(int))['2003 Rural-urban Continuum Code']
t = pd.read_excel(os.path.join(D, 'typology2004.xls'), sheet_name='all_final_codes')
t = t.set_index(t['FIPS '].astype(int))
u['rucc'] = r
u['econdep'] = t['econdep']
u['poploss'] = t['poploss']

# ---- Prescribing 2009-11 --------------------------------------------------------
rx = []
for y in (2009, 2010, 2011):
    x = pd.read_html(os.path.join(D, f'rx{y}.html'))[0]
    x.columns = ['county', 'state', 'fips', 'rate']
    x['rate'] = pd.to_numeric(x.rate, errors='coerce')
    rx.append(x.set_index('fips').rate)
u['rx'] = pd.concat(rx, axis=1).mean(axis=1)

# ---- Outcome --------------------------------------------------------------------
n = pd.read_csv(os.path.join(D, 'nchs_drug_county.csv'))
u['dr'] = n.groupby('fips').model_based_death_rate.mean()
u['dr_sd'] = n.groupby('fips').standard_deviation.mean()

# ---- Sample: 48 states + DC, no Broomfield, >= 1000 NH-white residents ----------
u = u[~u.st.isin([2, 15]) & (u.index != 8014) & (u.st <= 56)]
u = u[u.nhw_n >= 1000]
u = u.dropna(subset=['dr', 'rucc', 'econdep'])

# ---- Geography and neighbours ---------------------------------------------------
g = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
g['fips'] = g.GEOID.astype(int)
# 2015 boundaries vs 2000 codes: Shannon SD (46113) became Oglala Lakota (46102)
g.loc[g.fips == 46102, 'fips'] = 46113
g = g[g.fips.isin(u.index)].to_crs(5070).set_index('fips').loc[u.index]
nb = gpd.sjoin(g[['geometry']].reset_index(), g[['geometry']].reset_index(),
               predicate='touches')
nb = nb[nb.fips_left != nb.fips_right][['fips_left', 'fips_right']]
nb.columns = ['i', 'j']
nb.to_csv(os.path.join(O, 'neighbours_queen.csv'), index=False)

# state-median imputation for missing prescribing, flagged
u['rx_missing'] = u.rx.isna().astype(int)
u['rx'] = u.rx.fillna(u.groupby('st').rx.transform('median'))
u['rx_log'] = np.log(u.rx.clip(lower=1))
nbr = nb.merge(u.rx.rename('rxj'), left_on='j', right_index=True).groupby('i').rxj.mean()
u['rx_nbr_log'] = np.log(nbr.reindex(u.index).fillna(u.rx))

# ---- Indices ----------------------------------------------------------------------
z = lambda s: (s - s.mean()) / s.std()
econ = ['pov', 'inc_ratio', 'pubassist', 'nodegree', 'notworking', 'workdis']
Z = u[econ].apply(z)
w = np.linalg.eigh(np.corrcoef(Z.T))[1][:, -1]
w = w * np.sign(w.sum())
u['econ_distress'] = z(Z @ w)
u['fam_distress'] = z(u[['singlepar', 'divsep']].apply(z).mean(axis=1))

def urb(c):
    return {1: 'lg_metro', 2: 'lg_metro', 3: 'sm_metro', 4: 'nm_adj', 6: 'nm_adj',
            5: 'nm_nonadj', 7: 'nm_nonadj', 8: 'rural', 9: 'rural'}[int(c)]
u['urbrur'] = u.rucc.map(urb)
u['labor'] = u.econdep.map({6: 'nonspec', 1: 'farm', 2: 'mining', 3: 'manuf', 4: 'gov', 5: 'services'})
u['fentanyl'] = u.st.isin([21, 23, 25, 24, 33, 34, 42, 39, 50, 51]).astype(int)

cen = g.geometry.centroid
u['area_km2'] = g.area / 1e6
u['cx'], u['cy'] = cen.x, cen.y

alpha = lambda X: X.shape[1] / (X.shape[1] - 1) * (1 - X.var().sum() / X.sum(axis=1).var())
print('N counties', len(u), 'states', u.st.nunique())
print('econ index alpha %.3f  weights' % alpha(Z), dict(zip(econ, w.round(2))))
print(u[['dr', 'econ_distress', 'fam_distress', 'rx', 'age65_pct', 'nhw_pct', 'vet_pct']].describe().T.round(2))
print(u.urbrur.value_counts(), u.labor.value_counts(), sep='\n')
print('rx imputed', u.rx_missing.sum())
u.to_csv(os.path.join(O, 'county_base.csv'))
