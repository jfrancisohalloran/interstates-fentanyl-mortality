"""The economic distress index rebuilt from the 2008-2012 American Community Survey and SAIPE 2010, for Table 1's row "Economic
distress measured in 2008-2012" under the censored likelihood.

The six parts, 2000 source -> 2010 source: poverty, % of all ages SAIPE 2000 -> SAIPE 2010 state / county median household
income, x100 Census 2000 -> ACS B19013 (state and county records) households with public assistance income, % Census 2000 ->
ACS B19057 without a bachelor's degree, % aged 25+ Census 2000 -> ACS B15002 not employed, % aged 16+ (civilian employed)
Census 2000 -> ACS B23025 with any disability, % aged 21-64 -> aged 18-64 Census 2000 -> ACS B18101 (the ACS changed the
disability questions in 2008) Each part is standardized across the sample; the index is the first principal component of
their correlation matrix, signed so its weights sum positive, then standardized. Only the ACS sequence files and SAIPE's text
file are read, both from the Census Bureau; no deaths.

  python -I code/256_index_2010.py <folder of the ACS and SAIPE downloads> <this paper's out dir> <out csv>
"""
import csv
import io
import pathlib
import sys
import zipfile

import numpy as np
import pandas as pd

# table -> (sequence, 0-based column of the table's first cell), from Sequence_Number_and_Table_Number_Lookup.txt (start positions are 1-based)
TABLES = {"B15002": ("0043", 89), "B18101": ("0056", 6), "B19013": ("0058", 176), "B19057": ("0062", 103), "B23025": ("0078", 37)}
PARTS = ["pov", "inc_ratio", "pubassist", "nodegree", "notworking", "workdis"]


def acs(raw):
    """County (summary level 050) and state (040) records for the five tables, one row per geography, columns <table>_<cell> with cells numbered from 1."""
    rows = []
    for d in sorted((raw / "acs5_seq").iterdir()):
        geo = {}
        g = next(d.glob("g20125*.csv"))
        for r in csv.reader(open(g, encoding="latin-1")):
            if r[2] in ("040", "050") and r[3] == "00":
                geo[r[4]] = dict(level=r[2], st=r[9], county=r[10], geoid=r[48], name=r[49])
        cells = {k: {} for k in geo}
        for t, (seq, start) in TABLES.items():
            z = zipfile.ZipFile(next(d.glob(f"20125*{seq}000.zip")))
            e = [n for n in z.namelist() if n.startswith("e")][0]
            n = {"B15002": 35, "B18101": 39, "B19013": 1, "B19057": 3, "B23025": 7}[t]
            for r in csv.reader(io.TextIOWrapper(z.open(e), encoding="latin-1")):
                if r[5] in geo:
                    for i in range(n):
                        v = r[start + i]
                        cells[r[5]][f"{t}_{i + 1:03d}"] = float(v) if v not in ("", ".") else np.nan
        for k, v in geo.items():
            rows.append({**v, **cells[k]})
    a = pd.DataFrame(rows)
    # checks that the offsets are right: totals equal their parts
    c = a[a.level == "050"]
    assert np.allclose(c.B15002_001, c.B15002_002 + c.B15002_019), "B15002 offset"
    assert np.allclose(c.B18101_001, c.B18101_002 + c.B18101_021), "B18101 offset"
    assert np.allclose(c.B19057_001, c.B19057_002 + c.B19057_003), "B19057 offset"
    assert np.allclose(c.B23025_001, c.B23025_002 + c.B23025_007), "B23025 offset"
    return a


def saipe(raw):
    """SAIPE 2010 percent of all ages in poverty, by county (positions 1-2 state, 4-6 county, 35-38 percent; saipe_2010_estimate_layout.txt)."""
    out = {}
    for line in open(raw / "est10all.txt", encoding="latin-1"):
        st, co = line[0:2], line[3:6].strip()
        if co != "0" and st != "00":
            v = line[34:38].strip()
            out[st + co.zfill(3)] = float(v) if v not in ("", ".") else np.nan  # "." marks a county without an estimate
    return pd.Series(out, name="pov")


def index(parts):
    z = lambda s: (s - s.mean()) / s.std()
    Z = parts[PARTS].apply(z)
    w = np.linalg.eigh(np.corrcoef(Z.T))[1][:, -1]
    w = w * np.sign(w.sum())
    share = np.linalg.eigh(np.corrcoef(Z.T))[0][-1] / len(PARTS)
    return z(Z @ w), dict(zip(PARTS, w.round(3))), share


def main(raw, analysis_dir, out):
    raw = pathlib.Path(raw)
    a = acs(raw)
    c = a[a.level == "050"].copy()
    c["fips"] = c.st + c.county
    s = a[a.level == "040"].set_index("st").B19013_001
    t = pd.DataFrame(index=c.fips.to_numpy())
    t["pov"] = saipe(raw).reindex(t.index)
    t["inc_ratio"] = (c.st.map(s) / c.B19013_001 * 100).to_numpy()
    t["pubassist"] = (c.B19057_002 / c.B19057_001 * 100).to_numpy()
    ba = c[[f"B15002_{i:03d}" for i in (15, 16, 17, 18, 32, 33, 34, 35)]].sum(axis=1)
    t["nodegree"] = (100 - ba / c.B15002_001 * 100).to_numpy()
    t["notworking"] = ((1 - c.B23025_004 / c.B23025_001) * 100).to_numpy()
    dis = c[[f"B18101_{i:03d}" for i in (10, 13, 29, 32)]].sum(axis=1)
    pop = c[[f"B18101_{i:03d}" for i in (9, 12, 28, 31)]].sum(axis=1)
    t["workdis"] = (dis / pop * 100).to_numpy()
    b = pd.read_csv(pathlib.Path(analysis_dir) / "county_analysis.csv", dtype={"fips": str})
    b["fips"] = b.fips.str.zfill(5)
    b = b.set_index("fips")[PARTS + ["econ_distress"]]
    m = b.join(t, rsuffix="_2010")
    have = m[[p + "_2010" for p in PARTS]].notna().all(axis=1)
    print(f"sample {len(m)} counties; 2010 parts complete for {int(have.sum())}; missing: {sorted(m.index[~have])}")
    k = m[have].copy()
    x10, w10, sh10 = index(k[[p + "_2010" for p in PARTS]].rename(columns=lambda c_: c_.replace("_2010", "")))
    x00, w00, sh00 = index(k[PARTS])
    k["index_2010"] = x10
    k["index_2000"] = (k.econ_distress - k.econ_distress.mean()) / k.econ_distress.std()
    print("2000 weights", w00, f"first component holds {sh00:.0%}; rebuilt here, r with the paper's index {np.corrcoef(x00, k.econ_distress)[0, 1]:.4f}")
    print("2010 weights", w10, f"first component holds {sh10:.0%}")
    for p in PARTS:
        print(f"  {p:11s} r(2000, 2010) = {np.corrcoef(k[p], k[p + '_2010'])[0, 1]:.2f}")
    print(f"index r(2000, 2010) = {np.corrcoef(k.index_2000, k.index_2010)[0, 1]:.3f}; Spearman {k.index_2000.corr(k.index_2010, method='spearman'):.3f}")
    k.index.name = "fips"
    k[[p + "_2010" for p in PARTS] + ["index_2000", "index_2010"]].round(5).to_csv(out)
    # the indices' weights, the share of variance each first component holds, and each part's correlation between the two years
    s = pd.DataFrame(dict(part=PARTS + ["first component's share of variance", "index"],
                          weight_2000=[w00[p] for p in PARTS] + [sh00, np.nan], weight_2010=[w10[p] for p in PARTS] + [sh10, np.nan],
                          r_2000_2010=[np.corrcoef(k[p], k[p + "_2010"])[0, 1] for p in PARTS] + [np.nan, np.corrcoef(k.index_2000, k.index_2010)[0, 1]]))
    s.round(4).to_csv(str(out).replace(".csv", "_summary.csv"), index=False)
    print("wrote", out, "and its summary")


if __name__ == "__main__":
    main(*sys.argv[1:4])
