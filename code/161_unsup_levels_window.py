"""107_unsup_late_levels.py's plateau regressions in another window, for the 2010-2020 decision: the same models on fentanyl
deaths in 2018-2020 (Indiana's labs unchanged at 2018-2020). Writes out/halfyear/unsup_levels_2018_20.csv.
Usage (repo root):  python code/161_unsup_levels_window.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
src = open(ROOT / "code" / "107_unsup_late_levels.py").read()
src = src.replace("[2021, 2022, 2023])", "[2018, 2019, 2020])").replace('"unsup_late_levels.csv"', '"unsup_levels_2018_20.csv"')
assert "[2018, 2019, 2020])" in src and "unsup_levels_2018_20.csv" in src
exec(compile(src, "107_window", "exec"), {"__file__": str(ROOT / "code" / "107_unsup_late_levels.py"), "__name__": "__main__"})
