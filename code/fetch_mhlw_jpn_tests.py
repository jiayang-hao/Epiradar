"""Download MHLW national PCR tests and aggregate to ISO weeks (Japan).

Source: MHLW open data pcr_tested_daily.csv
  https://covid19.mhlw.go.jp/public/opendata/pcr_tested_daily.csv

Output:
  data/public/raw/mhlw/pcr_tested_daily.csv
  data/public/processed/mhlw_jpn_tests_weekly.csv
  data/public/processed/mhlw_jpn_tests_xbb_2022W44_2023W26.csv  (aligned to OWID XBB window)
"""
from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data/public/raw/mhlw"
OUT_DIR = ROOT / "data/public/processed"
URLS = [
    "https://www.mhlw.go.jp/content/pcr_tested_daily.csv",
    "https://covid19.mhlw.go.jp/public/opendata/pcr_tested_daily.csv",
]

# XBB validation window (match owid_jpn_xbb_2022W44_2023W26.csv)
XBB_MASK = lambda df: ((df.year == 2022) & (df.week >= 44)) | (
    (df.year == 2023) & (df.week <= 26)
)


def fetch_daily() -> pd.DataFrame:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    dest = RAW_DIR / "pcr_tested_daily.csv"
    if dest.is_file() and dest.read_bytes()[:1] != b"<":
        print(f"Using cached {dest}", flush=True)
    else:
        data = None
        for url in URLS:
            print(f"Fetching {url} ...", flush=True)
            try:
                with urllib.request.urlopen(url, timeout=120) as resp:
                    data = resp.read()
                if data[:1] != b"<":
                    dest.write_bytes(data)
                    print(f"  saved {dest} ({len(data)} bytes)", flush=True)
                    break
            except Exception as e:
                print(f"  failed: {e}", flush=True)
        if data is None or (dest.is_file() and dest.read_bytes()[:1] == b"<"):
            raise RuntimeError("Could not download MHLW PCR CSV; place file at " + str(dest))
    df = pd.read_csv(dest, encoding="utf-8")
    # MHLW columns vary; normalize
    cols = {c.lower(): c for c in df.columns}
    date_col = next((cols[k] for k in cols if "date" in k or "日" in k), df.columns[0])
    val_col = next(
        (cols[k] for k in cols if "test" in k or "pcr" in k or "検査" in k),
        df.columns[-1],
    )
    out = df[[date_col, val_col]].copy()
    out.columns = ["date", "pcr_tests"]
    out["date"] = pd.to_datetime(out["date"], format="mixed", errors="coerce")
    out["pcr_tests"] = pd.to_numeric(out["pcr_tests"], errors="coerce").fillna(0)
    out = out.dropna(subset=["date"]).sort_values("date")
    return out


def to_weekly(daily: pd.DataFrame) -> pd.DataFrame:
    d = daily.copy()
    d["year"] = d["date"].dt.isocalendar().year.astype(int)
    d["week"] = d["date"].dt.isocalendar().week.astype(int)
    w = (
        d.groupby(["year", "week"], as_index=False)
        .agg(pcr_tests=("pcr_tests", "sum"), n_days=("date", "count"),
             date_min=("date", "min"), date_max=("date", "max"))
    )
    w["iso_week"] = w.apply(lambda r: f"{int(r.year)}-W{int(r.week):02d}", axis=1)
    return w


def align_xbb(weekly: pd.DataFrame, cases_path: Path) -> pd.DataFrame:
    cases = pd.read_csv(cases_path)
    if "iso_week" not in cases.columns:
        cases = cases.copy()
        cases["iso_week"] = cases.apply(
            lambda r: f"{int(r.year)}-W{int(r.week):02d}", axis=1
        )
    mask = XBB_MASK(cases)
    xbb = cases.loc[mask, ["iso_week", "year", "week", "new_cases"]].reset_index(drop=True)
    tests = weekly.set_index("iso_week")
    xbb["pcr_tests"] = xbb["iso_week"].map(tests["pcr_tests"])
    xbb["n_days_tests"] = xbb["iso_week"].map(tests["n_days"])
    xbb["week_idx"] = range(len(xbb))
    xbb["rho_proxy"] = xbb["new_cases"] / xbb["pcr_tests"].replace(0, pd.NA)
    return xbb


def main() -> int:
    try:
        daily = fetch_daily()
    except Exception as e:
        print(f"MHLW fetch failed: {e}", file=sys.stderr)
        return 1
    weekly = to_weekly(daily)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    weekly_path = OUT_DIR / "mhlw_jpn_tests_weekly.csv"
    weekly.to_csv(weekly_path, index=False)
    print(f"weekly: {weekly_path} ({len(weekly)} rows)", flush=True)

    cases_path = OUT_DIR / "owid_jpn_xbb_2022W44_2023W26.csv"
    if not cases_path.is_file():
        print(f"warning: {cases_path} missing — skip XBB alignment", file=sys.stderr)
        return 0
    xbb = align_xbb(weekly, cases_path)
    xbb_path = OUT_DIR / "mhlw_jpn_tests_xbb_2022W44_2023W26.csv"
    xbb.to_csv(xbb_path, index=False)
    n_ok = xbb["pcr_tests"].notna().sum()
    print(f"xbb aligned: {xbb_path} ({len(xbb)} weeks, {n_ok} with test data)", flush=True)
    if n_ok:
        print(xbb[["iso_week", "new_cases", "pcr_tests", "rho_proxy"]].head(8).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
