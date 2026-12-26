"""Section 40: where Table 1's estimates on the specification's window (2010-2020) sit in their simulated no-effect
distributions, as 81_table1_sim_summary.py does for 2010-2024. Reads 80's replicates (model table1, worlds null, null2 and
null3, half-year clock) and the real estimates (77's variants). p_sim is the share of a world's replicates at or above the
real estimate.
Usage:  python code/162_window_sim_summary.py SIM_RES_DIR REAL_CSV OUT_CSV
"""
import glob
import sys

import pandas as pd

res, real_f, out = sys.argv[1:4]
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for f in glob.glob(res + "/*.csv")],
              ignore_index=True)   # the scenario "null" is not a missing value
print("replicates:", d.groupby("scenario")["rep"].nunique().to_dict(), "| failed:", int((d.model == "error").sum()))
real = pd.read_csv(real_f).rename(columns={"term": "stat", "b": "real_b", "se": "real_se"})[["stat", "variant", "real_b", "real_se"]]
d = d[d.model == "table1"].merge(real, on=["stat", "variant"], how="left")
s = (d.groupby(["stat", "variant", "scenario"])
      .apply(lambda x: pd.Series(dict(reps=len(x), mean=x.b.mean(), q95=x.b.quantile(.95), real_b=x.real_b.iloc[0],
                                      p_sim=(x.b >= x.real_b.iloc[0]).mean())))
      .reset_index())
s.to_csv(out, index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 200)
print(s.round(3).to_string(index=False))
