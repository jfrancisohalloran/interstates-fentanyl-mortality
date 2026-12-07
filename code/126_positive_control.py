"""A positive control for "no head start": can shift-and-scale (103_unsup_shift_scale.py) find a head start in the same sources,
where one may really exist? Three parts:

real    Natural controls. Shift-and-scale and a model-free lead (the date each group's pooled rate first reaches 25% or
        50% of its own peak, trailing year; as in 94_me_timing.py) for drugs that rose before fentanyl, on the same places
        and groupings as fentanyl's fits, plus fentanyl itself split by size:
        - heroin deaths through 2016, before fentanyl displaced it, and through 2019, which gives the curve its top (on a
          purely exponential rise a shift and a scale are the same thing, so the fit needs the bend): Wisconsin (WISH, 2005-;
          hidden 1-4 at 2.5), Maryland (2007-), Kentucky (2011-2018; hidden 1-4 at 2.5), Connecticut's towns (2012-; town by
          name only), and ZIP areas in Milwaukee (2005-; place of death), San Diego (2005-), Allegheny (2008-2017) and Marion
          (2010-2017). In the record-level sources also heroin without fentanyl.
        - Indiana's lab cases as a share of all cases, by quarter (Lake and Porter out, as in 103): heroin through 2016 and
          2019, synthetic cannabinoids (DEA grouping "Cannabimimetic agents") 2009-2018, methamphetamine through 2020.
        Groupings: any interstate; interstate density residualised on log population, split at the median (adj); and log
        population split at the median (size).
spike   Spike-in. Real fentanyl counts (103's sets, through 2023), with the connected group's series moved s years earlier
        by thinning between periods and places resampled within groups, so the curve shapes and noise are the real ones.
        The estimate should rise by s; "beyond" is the share of draws past the 95th percentile of the real data's
        permutation null for the set's mean shift.

Usage (repo root):  python -I code/126_positive_control.py real OUT_CSV [NPERM] [NBOOT] [CPUS]
                    python -I code/126_positive_control.py spike OUT_CSV [DRAWS] [NPERM] [CPUS]
Reads data/unsup, data/raw. Writes OUT_CSV and, for real, OUT_CSV with _curves (group curves by year) in its name.
"""
import importlib.util
import multiprocessing as mp
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
PL = pd.read_csv(ss.D / "places.csv", dtype={"place": str})
r = lambda f, **k: pd.read_csv(f, dtype=str, keep_default_na=False, **k)
num = lambda s: pd.to_numeric(s, errors="coerce")
z5 = lambda s: num(s.astype(str).str.extract(r"(\d{5})")[0]).astype("Int64").astype(str).str.zfill(5)
LAST = {"KY": 2018, "Allegheny": 2017, "Marion": 2017}   # where a source's heroin series stops
SETS = {"heroin, state counties and towns": ["WI", "MD", "KY", "CT"], "heroin, where it was new": ["KY", "WI"], "heroin, ZIP areas": ["Milwaukee", "SanDiego", "Allegheny", "Marion"]}


def shell(src, per, t, dt):
    p = PL[(PL.source == src) & (PL["pop"] > 0)]
    if src == "INlab":
        p = p[~p.place.isin(ss.LAB_OUT)]
    p = p.reset_index(drop=True)
    labs = {k: v for k, v in ss.groups(p).items() if k in ("any", "adj")}
    lp = np.log(p["pop"].to_numpy(float)); labs["size"] = lp > np.median(lp)
    return dict(p=p, per=per, t=t, dt=dt, labs=labs)


def annual(src, st, file, measure, first, end):
    x = pd.read_csv(RAW / "state_od" / st / file, dtype={"fips": str})
    x = x[(x.measure == measure) & x.fips.notna()]
    x = x.assign(place=x.fips.astype(float).astype(int).astype(str), v=(x.lo + x.hi) / 2)
    per = list(range(first, min(end, LAST.get(src, end)) + 1))
    z = shell(src, per, np.array(per) + .5, 1.)
    z["Y"] = x.pivot_table(index="place", columns="year", values="v", aggfunc="sum").reindex(index=z["p"].place, columns=per).fillna(0).to_numpy(float)
    z["E"] = np.repeat(z["p"]["pop"].to_numpy(float)[:, None] / 1e5, len(per), axis=1)
    return z


def monthly(src, place, month, flag, first, end):
    d = pd.DataFrame({"place": place, "month": month, "f": flag}).dropna()
    d = d[d.f.astype(bool) & d.month.str.match(r"^\d{4}-\d{2}$")]
    per = pd.period_range(first, f"{min(end, LAST.get(src, end))}-12", freq="M").astype(str).tolist()
    z = shell(src, per, np.array([int(m[:4]) + (int(m[5:]) - .5) / 12 for m in per]), 1 / 12)
    y = d.groupby(["place", "month"]).size().unstack(fill_value=0)
    z["Y"] = y.reindex(index=z["p"].place, columns=per).fillna(0).to_numpy(float)
    z["E"] = np.repeat(z["p"]["pop"].to_numpy(float)[:, None] / 1e5 / 12, len(per), axis=1)
    return z


def panels():
    out = {}
    ct = r(RAW / "me_ct" / "ct_accidental_drug_deaths_2012_2024.csv")
    names = pd.read_csv(ROOT / "data" / "me_panel" / "places.csv", dtype={"place": str})
    names = names[names.source == "CT"].assign(k=lambda d: d.name.str.upper()).set_index("k").place
    city = ct["Residence City"].str.upper().str.strip().where(ct["Residence State"].str.upper().isin(["CT", ""]), "")
    cm = pd.to_datetime(ct.Date, format="%m/%d/%Y", errors="coerce").dt.strftime("%Y-%m")
    mw = r(RAW / "me_milwaukee" / "milwaukee_deaths_stripped.csv")
    wm = num(mw.death_year).astype("Int64").astype(str) + "-" + num(mw.death_month_num).astype("Int64").astype(str).str.zfill(2)
    txt = (mw.causea + " " + mw.causeb + " " + mw.causeother + " " + mw.nonfentanyl_opioid_meta).str.upper()
    sd = r(RAW / "me_sandiego" / "sandiego_me_drug_deaths.csv")
    rz = z5(sd.res_zip).where(sd.res_zip.str.strip() != "")
    za = zipfile.ZipFile(RAW / "me_allegheny_archive" / "fatal-accident-od-yearly-2008-2017.zip")
    al = pd.concat([pd.read_csv(za.open(n), dtype=str, keep_default_na=False) for n in za.namelist() if n.endswith(".csv")], ignore_index=True)
    od = al[[c for c in al.columns if c.startswith("Combined OD")]].agg(" ".join, axis=1).str.upper()
    am = pd.to_datetime(al["Death Date"], errors="coerce").dt.strftime("%Y-%m")
    mr = r(RAW / "me_marion" / "MarionCounty_2010-2017_DrugOverdoseDeaths-Toxicology_data.csv")
    mm = pd.to_datetime(mr.DOD, format="%b-%y", errors="coerce").dt.strftime("%Y-%m")
    rec = {"CT": (city.map(names), cm, ct.Heroin == "Y", (ct.Fentanyl == "Y") | (ct["Fentanyl Analogue"] == "Y"), "2012-01"),
           "Milwaukee": (z5(mw.deathzip), wm, txt.str.contains("HEROIN"), num(mw.fentanyl).fillna(0) > 0, "2005-01"),
           "SanDiego": (rz, sd.death_date.str[:7], sd.cod_string.str.upper().str.contains("HEROIN"), sd.opioid_related == "Opioid-Fentanyl", "2005-01"),
           "Allegheny": (z5(al["Decedent Zip"]), am, od.str.contains("HEROIN"), od.str.contains("FENTAN"), "2008-01"),
           "Marion": (z5(mr.Home_Zip), mm, mr.Cause_of_Death.str.upper().str.contains("HEROIN"), (mr.Fentanyl == "1") | (mr.Any_Fentanyl == "1"), "2010-04")}
    il = r(RAW / "in_isp_lab" / "drug_submissions_to_indiana_state_police_laboratories.csv")   # the cases as in 96
    il = il[(il.STATE == "IN") & num(il.COUNTY_FIPS).notna() & (il.COUNTY_FIPS != "97")]
    il = il.assign(t=pd.to_datetime(il.SUBMIT_DATE, format="%m/%d/%Y"), hero=il.DRUG.str.fullmatch("Heroin", case=False),
                   canna=il.DEA_GROUPING == "Cannabimimetic agents", meth=il.DRUG.str.fullmatch("Methamphetamine", case=False))
    cs = il.groupby("LAB_NUMBER_HASHED").agg(cf=("COUNTY_FIPS", "first"), t=("t", "min"), hero=("hero", "any"), canna=("canna", "any"), meth=("meth", "any"))
    cs = cs[(cs.t >= "2007-01-01") & (cs.t < "2021-01-01")]
    cs = cs.assign(place=(18000 + num(cs.cf).astype(int)).astype(str), quarter=cs.t.dt.year.astype(str) + "Q" + cs.t.dt.quarter.astype(str))
    def lab(name, col, a, b):
        per = [f"{y}Q{q}" for y in range(a, b + 1) for q in range(1, 5)]
        z = shell("INlab", per, np.array([int(x[:4]) + (int(x[5]) - .5) / 4 for x in per]), .25)
        g = cs[cs.quarter.isin(per)].groupby(["place", "quarter"])
        z["Y"] = g[col].sum().unstack(fill_value=0).reindex(index=z["p"].place, columns=per).fillna(0).to_numpy(float)
        z["E"] = g.size().unstack(fill_value=0).reindex(index=z["p"].place, columns=per).fillna(0).to_numpy(float)
        out[name, "INlab"] = z
    for end in (2016, 2019):
        h = f"heroin to {end}"
        out[h, "WI"] = annual("WI", "wi", "wi_county_year.csv", "heroin", 2005, end)
        out[h, "MD"] = annual("MD", "md", "md_place_year.csv", "heroin", 2007, end)
        out[h, "KY"] = annual("KY", "ky", "ky_county_year.csv", "heroin", 2011, end)
        for s, (pl, mo, he, fe, first) in rec.items():
            out[h, s] = monthly(s, pl, mo, he, first, end)
            out[f"heroin without fentanyl to {end}", s] = monthly(s, pl, mo, he & ~fe, first, end)
        lab(f"heroin lab cases to {end}", "hero", 2007, end)
    lab("synthetic cannabinoids, lab cases", "canna", 2009, 2018)
    lab("methamphetamine, lab cases", "meth", 2007, 2020)
    return out


def own_peak(z, lab, q):
    """Rest's date minus connected's: each group's pooled rate over a trailing year first reaches q of its own peak."""
    w = max(int(round(1 / z["dt"])), 1)
    out = []
    for L in (lab, ~lab):
        y, e = z["Y"][L].sum(0), z["E"][L].sum(0)
        cy, ce = np.cumsum(y), np.cumsum(e)
        ys = cy[w - 1:] - np.r_[0, cy[:-w]]; es = ce[w - 1:] - np.r_[0, ce[:-w]]
        rate = ys / np.maximum(es, 1e-12); tt = z["t"][w - 1:] - (w - 1) * z["dt"] / 2
        thr = q * rate.max(); i = int(np.argmax(rate >= thr))
        if rate.max() <= 0:
            return np.nan
        out.append(tt[0] if i == 0 else tt[i - 1] + (thr - rate[i - 1]) / max(rate[i] - rate[i - 1], 1e-12) * (tt[i] - tt[i - 1]))
    return out[1] - out[0]


def task(a):
    (drug, src), z, g, nperm, nboot, seed = a
    rng = np.random.default_rng(seed)
    lab = z["labs"][g]
    if lab.sum() < 2 or (~lab).sum() < 2:
        return None
    sft, lsc = ss.one(z, lab)
    l25, l50 = own_peak(z, lab, .25), own_peak(z, lab, .5)
    pm, pl = [], []
    for _ in range(nperm):
        q = rng.permutation(lab); pm.append(ss.one(z, q)); pl.append((own_peak(z, q, .25), own_peak(z, q, .5)))
    pm, pl = np.array(pm), np.array(pl)
    ic, ir = np.where(lab)[0], np.where(~lab)[0]; bs = []
    for _ in range(nboot):
        idx = np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))]
        bs.append(ss.one(dict(z, Y=z["Y"][idx], E=z["E"][idx]), np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)]))
    bs = np.array(bs)
    n3 = max(int(round(3 / z["dt"])), 1); pr = lambda m: z["Y"][:, m].sum() / max(z["E"][:, m].sum(), 1e-12)
    row = dict(drug=drug, source=src, grouping=g, first=z["per"][0], last=z["per"][-1], n_conn=int(lab.sum()), n_rest=int((~lab).sum()), events=float(z["Y"].sum()),
               rise=pr(np.arange(z["Y"].shape[1] - n3, z["Y"].shape[1])) / max(pr(np.arange(n3)), 1e-12),
               shift=sft, shift_lo=np.quantile(bs[:, 0], .05), shift_hi=np.quantile(bs[:, 0], .95), p_earlier=(1 + np.sum(pm[:, 0] >= sft)) / (1 + nperm),
               p_later=(1 + np.sum(pm[:, 0] <= sft)) / (1 + nperm), scale=np.exp(lsc), scale_lo=np.exp(np.quantile(bs[:, 1], .05)), scale_hi=np.exp(np.quantile(bs[:, 1], .95)),
               p_deeper=(1 + np.sum(pm[:, 1] >= lsc)) / (1 + nperm), lead25=l25, p_lead25=(1 + np.nansum(pl[:, 0] >= l25)) / (1 + nperm), lead50=l50, p_lead50=(1 + np.nansum(pl[:, 1] >= l50)) / (1 + nperm))
    print(f"{drug:34s} {src:10s} {g:4s} shift {sft:+.2f} [{row['shift_lo']:+.2f}, {row['shift_hi']:+.2f}] p {row['p_earlier']:.3f} | scale {row['scale']:.2f} p {row['p_deeper']:.3f} | lead25 {l25:+.2f} p {row['p_lead25']:.3f}", flush=True)
    return row, pm, pl


def curves(pan):
    rows = []
    for (drug, src), z in pan.items():
        yr = np.floor(z["t"]).astype(int)
        for g in ("any", "adj", "size"):
            for name, L in (("connected", z["labs"][g]), ("rest", ~z["labs"][g])):
                for y in np.unique(yr):
                    k = yr == y; rows.append(dict(drug=drug, source=src, grouping=g, group=name, year=y, rate=z["Y"][L][:, k].sum() / max(z["E"][L][:, k].sum(), 1e-12)))
    return pd.DataFrame(rows)


def real(out, nperm, nboot, cpus):
    pan = panels()
    fent = ss.load_real(ss.shells(2023))   # fentanyl on the same footing, and split by size: bigger places first?
    for s, z in fent.items():
        lp = np.log(z["p"]["pop"].to_numpy(float)); pan["fentanyl", s] = dict(z, labs={"any": z["labs"]["any"], "adj": z["labs"]["adj"], "size": lp > np.median(lp)})
    curves(pan).to_csv(out.replace(".csv", "_curves.csv"), index=False)
    jobs = [(k, z, g, nperm, nboot, 20261102 + i * 17 + j) for i, (k, z) in enumerate(pan.items()) for j, g in enumerate(z["labs"])]
    with mp.Pool(cpus) as pool:
        res = [x for x in pool.imap_unordered(task, jobs) if x is not None]
    rows = [x[0] for x in res]; d = pd.DataFrame(rows)
    keyed = {(x[0]["drug"], x[0]["source"], x[0]["grouping"]): x for x in res}
    add = []
    for drug in sorted(d.drug.unique()):   # means and medians over each set's sources against their permutations
        if drug.startswith("heroin lab") or "lab cases" in drug:
            continue
        sets = SETS if drug != "fentanyl" else {**ss.SETS, "fentanyl, Kentucky and Wisconsin": ["KY", "WI"]}
        for name, srcs in sets.items():
            for g in ("any", "adj", "size"):
                ks = [(drug, s, g) for s in srcs if (drug, s, g) in keyed]
                if len(ks) < 2:
                    continue
                x = pd.DataFrame([keyed[k][0] for k in ks]); P = np.array([keyed[k][1] for k in ks]); pm = P.mean(0); pl = np.nanmean([keyed[k][2] for k in ks], axis=0)
                ms, ml, l25, l50 = x["shift"].mean(), np.log(x.scale).mean(), x.lead25.mean(), x.lead50.mean()
                med, mdn = x["shift"].median(), np.median(P[:, :, 0], axis=0)
                add.append(dict(drug=drug, source=f"mean: {name}", grouping=g, n_conn=len(x), events=x.events.sum(), shift=ms, p_earlier=(1 + np.sum(pm[:, 0] >= ms)) / (1 + nperm),
                                p_later=(1 + np.sum(pm[:, 0] <= ms)) / (1 + nperm), scale=np.exp(ml), p_deeper=(1 + np.sum(pm[:, 1] >= ml)) / (1 + nperm),
                                lead25=l25, p_lead25=(1 + np.sum(pl[:, 0] >= l25)) / (1 + nperm), lead50=l50, p_lead50=(1 + np.sum(pl[:, 1] >= l50)) / (1 + nperm),
                                shift_null95=np.quantile(pm[:, 0], .95), shift_median=med, p_median=(1 + np.sum(mdn >= med)) / (1 + nperm)))
    d = pd.concat([d, pd.DataFrame(add)], ignore_index=True).sort_values(["drug", "source", "grouping"])
    d.to_csv(out, index=False)
    pd.set_option("display.width", 240); pd.set_option("display.max_rows", 200)
    print(d[["drug", "source", "grouping", "events", "rise", "shift", "p_earlier", "scale", "p_deeper", "lead25", "p_lead25", "lead50", "p_lead50"]].round(3).to_string(index=False))


def moved(z, lab, s, rng):
    """The connected places' counts moved s years earlier: Y'(t) = Y(t + s), thinning between neighbouring periods."""
    k = s / z["dt"]; k0 = int(np.floor(k)); f = k - k0; n = z["Y"].shape[1]
    i0 = np.minimum(np.arange(n) + k0, n - 1); i1 = np.minimum(i0 + 1, n - 1)
    whole = lambda M: (np.floor(M) + (rng.random(M.shape) < M - np.floor(M))).astype(int)
    Y = z["Y"].copy(); A, B = whole(Y[lab][:, i0]), whole(Y[lab][:, i1])
    Y[lab] = rng.binomial(A, 1 - f) + rng.binomial(B, f)
    return Y


def spike_task(a):
    name, srcs, sh, g, draws, nperm, seed = a
    rng = np.random.default_rng(seed)
    pm = np.mean([[ss.one(sh[s], rng.permutation(sh[s]["labs"][g]))[0] for _ in range(nperm)] for s in srcs if g in sh[s]["labs"]], axis=0)
    th = np.quantile(pm, .95)
    base = np.mean([ss.one(sh[s], sh[s]["labs"][g])[0] for s in srcs if g in sh[s]["labs"]])
    rows = []
    for sp in (0., .25, .5, 1.):
        est = []
        for _ in range(draws):
            v = []
            for s in srcs:
                z = sh[s]
                if g not in z["labs"]:
                    continue
                lab = z["labs"][g]; Y = moved(z, lab, sp, rng) if sp > 0 else z["Y"]
                ic, ir = np.where(lab)[0], np.where(~lab)[0]
                idx = np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))]
                v.append(ss.one(dict(z, Y=Y[idx], E=z["E"][idx]), np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)])[0])
            est.append(np.mean(v))
        est = np.array(est)
        rows.append(dict(set=name, grouping=g, spike=sp, real_shift=base, null95=th, mean_est=est.mean(), est_lo=np.quantile(est, .05), est_hi=np.quantile(est, .95), beyond=(est > th).mean(), draws=draws))
        print(rows[-1], flush=True)
    return rows


def spike(out, draws, nperm, cpus):
    sh = ss.load_real(ss.shells(2023))
    jobs = [(n, s, sh, g, draws, nperm, 20261202 + i * 31 + j) for i, (n, s) in enumerate(ss.SETS.items()) for j, g in enumerate(("any", "adj"))]
    with mp.Pool(cpus) as pool:
        res = pool.map(spike_task, jobs, chunksize=1)
    pd.DataFrame([r for x in res for r in x]).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1], int(a[2]) if len(a) > 2 else 999, int(a[3]) if len(a) > 3 else 199, int(a[4]) if len(a) > 4 else 1)
    else:
        spike(a[1], int(a[2]) if len(a) > 2 else 60, int(a[3]) if len(a) > 3 else 199, int(a[4]) if len(a) > 4 else 1)
