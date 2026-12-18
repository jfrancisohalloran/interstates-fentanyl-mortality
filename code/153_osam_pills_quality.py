"""Section 39f, checks 2 and 3 on Ohio's OSAM drug trend reports (24 reports, 2013-2023, from the Ohio Department of Mental
Health and Addiction Services), beside the regional heroin and fentanyl prices from the same reports. Pill prices: dollars
per milligram of diverted oxycodone (Percocet, Roxicodone, OxyContin, oxycodone) as printed in each region's
prescription-opioid price lines ("Percocet $1-2 per milligram", "Roxicodone $25-30 for 30 mg", "Percocet 10 mg sells for
$10-15"; the last two forms were added after the first run, which caught only the first and missed most regions). Diverted
pills come from pharmacies near the user, not down a trafficking chain, so they are a placebo for 39c's premium. Quality:
consumers' most common rating of heroin's and fentanyl's current quality, on OSAM's scale of 0 ("garbage") to 10, from each
region's text ("rated the current quality of heroin as '7'"); a range takes its midpoint. Ratings are perceptions, relative
to tolerance. Regions are found from each page's header, which names the region. Within each report and measure, a region's
value is compared with the mean of the regions reporting it; Athens's mean deviation and its rank among the regions (p = rank
/ regions) follow 39c. PREDICTIONS (written 2026-11-03, before this ran):
  O3 (placebo). Athens's premium is specific to trafficked opioids: its oxycodone price per milligram is no higher than the hub regions'
     (rank below the top). If Athens is dearest for pills too, 39c's premium looks like a general rural markup, not layers.
  O4 (strength). Athens is the one region without a named market, so it is the hub step (39e, point 1), where weaker units are still possible:
     Athens rates heroin's and fentanyl's quality lower than the hub regions. Fails if Athens rates them no lower than the median hub region.
  Caveats: reported, not bought or tested; eight regions, so p can't go below 1/8; ratings are relative to users' tolerance.
Usage (repo root):  python3 -I code/153_osam_pills_quality.py OSAM_PDF_DIR OUT_CSV
"""
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

src, out = Path(sys.argv[1]), sys.argv[2]
PDFTOTEXT = "/opt/homebrew/bin/pdftotext"
REGIONS = ["Akron-Canton", "Athens", "Cincinnati", "Cleveland", "Columbus", "Dayton", "Toledo", "Youngstown"]
OXY = r"(Percocet|Roxicodone|OxyContin(?: OP)?|oxycodone|Percs?)"
NUM = r"(\d+(?:\.\d+)?)"
PILL = re.compile(OXY + r"®?[^$\n]{0,30}?\$" + NUM + r"(?:\s*[-–]\s*\$?" + NUM + r")?\s*(?:per|/)\s*(?:milligram|mg)\b", re.I)
FOR_MG = re.compile(OXY + r"®?(?: OP)?\s*\$" + NUM + r"(?:\s*[-–]\s*\$?" + NUM + r")?\s*for (?:OC )?(\d+) ?mg\b", re.I)   # "Roxicodone $25-30 for 30 mg"
MG_FOR = re.compile(OXY + r"®?(?: OP)?\s*(\d+) ?mg (?:sells|sell|sold) for \$" + NUM + r"(?:\s*[-–]\s*\$?" + NUM + r")?", re.I)   # "Percocet 10 mg sells for $10-15"
QUAL = re.compile(r"rated the (?:current |overall |current overall )*quality of (heroin|fentanyl)\b[^.]{0,60}? as [‘'“\"]?" + NUM
                  + r"(?:\s*[-–]\s*" + NUM + r")?[’'”\"]?", re.I)


def text(pdf, page, layout):
    args = [PDFTOTEXT, "-q", "-f", str(page), "-l", str(page)] + (["-layout"] if layout else []) + [str(pdf), "-"]
    return subprocess.run(args, capture_output=True, text=True, errors="replace").stdout


rows = []
for pdf in sorted(src.glob("20*.pdf")):
    info = subprocess.run(["/opt/homebrew/bin/pdfinfo", str(pdf)], capture_output=True, text=True, errors="replace").stdout
    m = re.search(r"Pages:\s+(\d+)", info)
    if not m:
        print(pdf.stem, "has no page count (a damaged download); skipped")
        continue
    pages = int(m[1])
    region = ""
    for p in range(1, pages + 1):
        lay = text(pdf, p, True)
        hit = re.search(r"in the ([A-Za-z-]+) Region", lay[:600]) or re.search(r"^\s*([A-Za-z-]+) Region\s*$", lay[:400], re.M)
        if hit and hit[1] in REGIONS:
            region = hit[1]
        if not region:
            continue   # the statewide summary comes before the regional sections
        for m in PILL.finditer(lay):
            lo = float(m[2]); hi = float(m[3]) if m[3] else lo
            rows.append(dict(report=pdf.stem, region=region, measure="oxycodone $ per mg", item=m[1].lower(), value=(lo + hi) / 2, page=p))
        for m in FOR_MG.finditer(lay):
            lo = float(m[2]); hi = float(m[3]) if m[3] else lo
            rows.append(dict(report=pdf.stem, region=region, measure="oxycodone $ per mg", item=m[1].lower(), value=(lo + hi) / 2 / float(m[4]), page=p))
        for m in MG_FOR.finditer(lay):
            lo = float(m[3]); hi = float(m[4]) if m[4] else lo
            rows.append(dict(report=pdf.stem, region=region, measure="oxycodone $ per mg", item=m[1].lower(), value=(lo + hi) / 2 / float(m[2]), page=p))
        raw = re.sub(r"\s+", " ", text(pdf, p, False))
        for m in QUAL.finditer(raw):
            lo = float(m[2]); hi = float(m[3]) if m[3] else lo
            if 0 <= lo <= 10 and 0 <= hi <= 10:
                rows.append(dict(report=pdf.stem, region=region, measure=f"{m[1].lower()} quality", item=m[1].lower(), value=(lo + hi) / 2, page=p))
d = pd.DataFrame(rows)
d.to_csv(out.replace(".csv", "_rows.csv"), index=False)
# one value per report, region and measure: the first printed (the current rating comes before the previous one), the median of pill prices
first = d[d.measure.str.endswith("quality")].groupby(["report", "region", "measure"], as_index=False).first()
pill = d[d.measure.str.startswith("oxy")].groupby(["report", "region", "measure"], as_index=False).value.median()
v = pd.concat([first[["report", "region", "measure", "value"]], pill])
v = v[v.groupby(["report", "measure"]).region.transform("nunique") >= 3]
v["dev"] = v.value - v.groupby(["report", "measure"]).value.transform("mean")
res = []
for meas, g in v.groupby("measure"):
    s = g.groupby("region").agg(mean_dev=("dev", "mean"), cells=("dev", "size"), mean_value=("value", "mean")).sort_values("mean_dev", ascending=False)
    rank = list(s.index).index("Athens") + 1 if "Athens" in s.index else None
    for r, x in s.iterrows():
        res.append(dict(measure=meas, region=r, mean_dev=round(x.mean_dev, 3), mean_value=round(x.mean_value, 2), cells=int(x.cells),
                        athens_rank_from_top=rank, regions=len(s)))
R = pd.DataFrame(res)
R.to_csv(out, index=False)
pd.set_option("display.width", 200)
print(d.groupby(["measure"]).agg(rows=("value", "size"), reports=("report", "nunique"), regions=("region", "nunique")).to_string())
print(R.to_string(index=False))
