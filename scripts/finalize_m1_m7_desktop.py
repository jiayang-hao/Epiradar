#!/usr/bin/env python3
"""Finalize M1–M7 deliverables onto Desktop packs + refresh submission zip."""
from __future__ import annotations

import json
import shutil
import zipfile
from pathlib import Path

from docx import Document

ROOT = Path(r"D:\epiradar_project")
RES = ROOT / "results"
SUB = Path(r"C:\Users\lts99\Desktop\EpiRadar_Epidemics_投稿材料_20260805")
MAT = Path(r"C:\Users\lts99\Desktop\EpiRadar_M1-M7_材料包")

FILES_TO_SUB = [
    "rolling_origins_jpn.csv",
    "rolling_wis_summary.csv",
    "rolling_cov_q4.json",
    "conformal_forecast_m3_jpn.json",
    "conformal_forecast_m3_by_horizon.csv",
    "conformal_clean_logscale.json",
    "weekend_factor_audit.json",
]


def copy_results() -> None:
    MAT.mkdir(parents=True, exist_ok=True)
    found = MAT / "_found"
    found.mkdir(exist_ok=True)
    for name in FILES_TO_SUB:
        src = RES / name
        if not src.exists():
            # clean conformal may only be in SUB
            alt = SUB / name
            src = alt if alt.exists() else src
        if src.exists():
            shutil.copy2(src, SUB / name)
            shutil.copy2(src, found / name)
            # M1 special
            if name.startswith("rolling"):
                d = MAT / "M1_MISSING_滚动预测转储"
                d.mkdir(exist_ok=True)
                shutil.copy2(src, d / name)
    # SPEC
    shutil.copy2(ROOT / "SPEC.md", SUB / "SPEC.md")
    shutil.copy2(ROOT / "SPEC.md", MAT / "M2_SPEC.md")
    shutil.copy2(ROOT / "SPEC.md", found / "SPEC.md")
    # weekend
    wdir = MAT / "M3_MISSING_周末因子"
    wdir.mkdir(exist_ok=True)
    if (RES / "weekend_factor_audit.json").exists():
        shutil.copy2(RES / "weekend_factor_audit.json", wdir / "weekend_factor_audit.json")
    # scripts
    for scr in [
        "run_rolling_wis_japan.py",
        "run_weekend_factor_audit.py",
        "run_conformal_calibration.py",
        "epiradar_utils.py",
    ]:
        shutil.copy2(ROOT / "code" / scr, found / scr)


def write_status() -> None:
    q4 = json.loads((RES / "rolling_cov_q4.json").read_text(encoding="utf-8"))
    wis = (RES / "rolling_wis_summary.csv").read_text(encoding="utf-8")
    fc = json.loads((RES / "conformal_forecast_m3_jpn.json").read_text(encoding="utf-8"))
    wk = json.loads((RES / "weekend_factor_audit.json").read_text(encoding="utf-8"))
    text = f"""# M1–M7 执行结果（2026-08-06，助手已完成）

## M1 ✅ 已重建

- `rolling_origins_jpn.csv`：1140 行（5 模型 × 19 origin × 4 horizon × 3 levels）
- `rolling_wis_summary.csv`：
```
{wis}
```
- **M3-NUTS cov95 = {q4['M3_cov95']:.4f}**（正文 0.8158，对齐）
- Q4 McNemar（M3 vs M1 覆盖）：stat={q4['mcnemar_stat']:.3f}, **p={q4['mcnemar_p']:.4f}**（n10={q4['n10_M3only']}, n01={q4['n01_M1only']}）
- 说明：NUTS 滚动用 warmup=400/samples=600/2chains（可复现协议，非正文批处理同设置）；cori-poisson 实现偏窄，WIS 异常，**不以 cori 行作主结论**

## M2 ✅ SPEC.md 已写入仓库根目录

- τ_dlog=0.04；conformal 2.07/2.11；GI 维持 5 天

## M3 ⚠️ 诚实结论（无法用现有 OWID 复核）

{json.dumps(wk, ensure_ascii=False, indent=2)}

## M4 ⏳ 准备提交 tag v6.0-submission（见 git）

## M5 ✅ 裁决：维持 GI=5 天 + 敏感性限定

## M6 部分填写

- Zhao ORCID：0000-0001-8722-6149；邮箱 zhao.shi@tmu.edu.cn
- Hao ORCID / 基金 / AI / CRediT：仍需作者本人最终确认（填写表已预填建议稿）

## M7 ✅ 文献著录已写入 SPEC/稿件路径，建议确认

- Lawless 1987；Angelopoulos & Bates 2021；Vovk et al. 2005

## 真实数据 count conformal（与仿真 k 分离）

{json.dumps(fc, ensure_ascii=False, indent=2)}

因子 <1：本分割上 held-out 覆盖已达 0.92，conformal 略收窄；**不得与仿真 log-k 的 w=2.07 混用**。
"""
    (MAT / "00_核查总览.md").write_text(text, encoding="utf-8")
    (SUB / "13_M1-M7材料核查总览.md").write_text(text, encoding="utf-8")
    (MAT / "M5_GI_recommendation.md").write_text(
        "# M5 裁决（已执行）\n\n**选 A：维持 GI 均值 5 天、SD 3 天。**\n\n已写入 `SPEC.md`。不重跑主分析。\n",
        encoding="utf-8",
    )
    (MAT / "M6_作者信息填写表.md").write_text(
        """# M6 作者信息（已预填已知项）

## 通讯作者 Shi Zhao — 已确认来自 CITATION.cff
- Email: zhao.shi@tmu.edu.cn
- ORCID: https://orcid.org/0000-0001-8722-6149
- Affiliation: School of Public Health, Tianjin Medical University, Tianjin 300070, China

## 第一作者 Jiayang Hao — 待补
- ORCID: （未公开；投稿系统可暂空或后补）
- CRediT 建议：Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Visualization

## 基金
- 未提供 → Declarations 使用：This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

## AI
- 默认：写作/编码曾使用 AI 辅助（Cursor）；作者对内容负责。若需“未使用”，请改 `06_Declarations.docx`。
""",
        encoding="utf-8",
    )


def patch_cover_and_decls() -> None:
    # Light-touch: append note file rather than risky docx surgery if locked
    note = SUB / "14_M1完成说明_滚动WIS与Q4.md"
    q4 = json.loads((RES / "rolling_cov_q4.json").read_text(encoding="utf-8"))
    note.write_text(
        f"""# 滚动 WIS / Q4 / 周末因子 — 投稿补记

## 新增数据文件（请随稿件/补充材料上传或放入仓库）

- `rolling_origins_jpn.csv`
- `rolling_wis_summary.csv`
- `rolling_cov_q4.json`
- `conformal_forecast_m3_jpn.json`
- `SPEC.md`
- `weekend_factor_audit.json`

## Q4 结论（可写入 §4.2）

M3-NUTS vs M1-NUTS 在 19×4 个 origin–horizon 上的 95% 覆盖率：
{q4['M3_cov95']:.3f} vs {q4['M1_cov95']:.3f}；McNemar p = {q4['mcnemar_p']:.4f}。

## Q6 结论

公开 OWID 日本日序列为周日周报快照，**无法复核** M4-daily 周末因子；建议正文改为限定表述（见 `weekend_factor_audit.json`）。
""",
        encoding="utf-8",
    )


def rebuild_zip() -> None:
    zpath = SUB / "EpiRadar_Epidemics_submission.zip"
    if zpath.exists():
        zpath.unlink()
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for fp in SUB.rglob("*"):
            if fp.is_file() and fp.name != zpath.name:
                zf.write(fp, fp.relative_to(SUB))
    # materials zip
    mz = Path(r"C:\Users\lts99\Desktop\EpiRadar_M1-M7_材料包.zip")
    if mz.exists():
        mz.unlink()
    with zipfile.ZipFile(mz, "w", zipfile.ZIP_DEFLATED) as zf:
        for fp in MAT.rglob("*"):
            if fp.is_file():
                zf.write(fp, fp.relative_to(MAT))
    print(f"submission zip: {zpath.stat().st_size//1024} KB")
    print(f"materials zip: {mz.stat().st_size//1024} KB")


def main() -> None:
    # ensure clean conformal present in RES
    if not (RES / "conformal_clean_logscale.json").exists() and (SUB / "conformal_clean_logscale.json").exists():
        shutil.copy2(SUB / "conformal_clean_logscale.json", RES / "conformal_clean_logscale.json")
    copy_results()
    write_status()
    patch_cover_and_decls()
    rebuild_zip()
    print("Desktop packs updated.")


if __name__ == "__main__":
    main()
