"""EpiRadar 真实数据预处理脚本

输入（data/public/raw/）：
  - owid-covid-data.csv        OWID 全球 COVID-19 日度数据
  - flunet_viw_fnt.csv         WHO FluNet 全球流感周报
  - ecdc/*.csv                 ECDC ERVISS 欧洲呼吸道病毒周度监测

输出（data/public/processed/）：
  - owid_china_daily.csv       中国 COVID 日度（含 XBB 波段 2022-12 ~ 2023-06）
  - flunet_china_weekly.csv    中国流感哨点周报（阳性数/检测数）
  - ecdc_winter_2023_24.csv    欧洲三国冬季 2023-24 三病原检测/阳性率
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "public" / "raw"
OUT = ROOT / "data" / "public" / "processed"
OUT.mkdir(parents=True, exist_ok=True)


def prep_owid_china() -> pd.DataFrame:
    cols = ["iso_code", "location", "date", "new_cases", "new_cases_smoothed",
            "total_cases", "reproduction_rate"]
    df = pd.read_csv(RAW / "owid-covid-data.csv", usecols=lambda c: c in cols,
                     parse_dates=["date"])
    chn = df[df["iso_code"] == "CHN"].sort_values("date").reset_index(drop=True)
    chn.to_csv(OUT / "owid_china_daily.csv", index=False)
    # XBB 波段（审稿意见指定窗口）
    xbb = chn[(chn["date"] >= "2022-11-01") & (chn["date"] <= "2023-06-30")]
    print(f"[OWID] 中国 {len(chn)} 天 ({chn['date'].min().date()} ~ {chn['date'].max().date()})")
    print(f"       XBB 波段 {len(xbb)} 天, 日新增中位数={xbb['new_cases'].median():.0f}, "
          f"峰值日={xbb.loc[xbb['new_cases'].idxmax(), 'date'].date()}, 零报告日占比="
          f"{(xbb['new_cases'].fillna(0) <= 0).mean():.1%}")
    return chn


def prep_flunet_china() -> pd.DataFrame:
    df = pd.read_csv(RAW / "flunet_viw_fnt.csv", low_memory=False)
    print(f"[FluNet] 全部列: {list(df.columns)}")
    chn = df[df["COUNTRY_CODE"].isin(["CHN", "HKG"])].copy()
    chn["ISO_WEEKSTARTDATE"] = pd.to_datetime(chn["ISO_WEEKSTARTDATE"],
                                              format="%Y-%m-%d", errors="coerce")
    chn = chn.sort_values("ISO_WEEKSTARTDATE")
    # 常用字段（存在才保留）
    keep = [c for c in chn.columns if any(
        k in c for k in ["ISO_WEEKSTARTDATE", "ISO_YEAR", "ISO_WEEK", "SPEC_PROCESSED",
                         "SPEC_RECEIVED", "AH1", "AH3", "AH5", "AH7", "INF_", "BVIC",
                         "BYAM", "RSV", "SARS"])]
    chn = chn[keep]
    chn.to_csv(OUT / "flunet_china_weekly.csv", index=False)
    print(f"[FluNet] 中国 {len(chn)} 周 ({chn['ISO_WEEKSTARTDATE'].min()} ~ "
          f"{chn['ISO_WEEKSTARTDATE'].max()}), 保留 {len(keep)} 列")
    return chn


def prep_ecdc_winter() -> pd.DataFrame:
    df = pd.read_csv(RAW / "ecdc" / "sentinelTestsDetectionsPositivity.csv")
    keep_countries = ["Germany", "France", "Spain", "Italy", "Netherlands"]
    m = (df["countryname"].isin(keep_countries)
         & df["pathogen"].isin(["Influenza", "RSV", "SARS-CoV-2"])
         & (df["yearweek"] >= "2023-W40") & (df["yearweek"] <= "2024-W20")
         & (df["age"] == "total"))
    sub = df[m].copy()
    sub = sub[["countryname", "yearweek", "pathogen", "indicator", "value"]]
    wide = sub.pivot_table(index=["countryname", "yearweek", "pathogen"],
                           columns="indicator", values="value",
                           aggfunc="first").reset_index()
    wide.to_csv(OUT / "ecdc_winter_2023_24.csv", index=False)
    print(f"[ECDC] 2023-24 冬季 {len(wide)} 行, 国家={wide['countryname'].nunique()}, "
          f"病原={sorted(wide['pathogen'].unique())}, 指标列={list(wide.columns[3:])}")
    return wide


if __name__ == "__main__":
    prep_owid_china()
    prep_flunet_china()
    prep_ecdc_winter()
    print("\n全部预处理完成 →", OUT)
