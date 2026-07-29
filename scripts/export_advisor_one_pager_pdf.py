#!/usr/bin/env python3
"""Export advisor one-pager to PDF with Windows Chinese font."""
from __future__ import annotations

from pathlib import Path

from fpdf import FPDF

ROOT = Path(__file__).resolve().parents[1]
OUT_PROJECT = ROOT / "docs" / "ADVISOR_ONE_PAGER.pdf"
OUT_DESKTOP = Path.home() / "Desktop" / "EpiRadar_给赵老师_一页汇报.pdf"

FONT_CANDIDATES = [
    Path(r"C:\Windows\Fonts\simhei.ttf"),
    Path(r"C:\Windows\Fonts\simsun.ttc"),
    Path(r"C:\Windows\Fonts\msyh.ttc"),
]


def pick_font() -> Path:
    for p in FONT_CANDIDATES:
        if p.is_file():
            return p
    raise FileNotFoundError("No Chinese font found under C:\\Windows\\Fonts")


def build_pdf(out_path: Path) -> Path:
    font = pick_font()
    pdf = FPDF(orientation="P", unit="mm", format="A4")
    pdf.set_auto_page_break(True, margin=12)
    pdf.set_margins(15, 12, 15)
    pdf.add_page()
    pdf.add_font("zh", "", str(font))
    pdf.add_font("zh", "B", str(font))
    w = pdf.epw

    def title(t: str):
        pdf.set_font("zh", "B", 14)
        pdf.multi_cell(w, 8, t, align="C")
        pdf.ln(2)

    def sect(t: str):
        pdf.ln(1.5)
        pdf.set_font("zh", "B", 11)
        pdf.multi_cell(w, 6, t)
        pdf.ln(0.5)

    def para(t: str, bold: bool = False, size: float = 9.5):
        pdf.set_font("zh", "B" if bold else "", size)
        pdf.multi_cell(w, 5, t)

    def row(cols: list[str], widths: list[float], header: bool = False):
        pdf.set_font("zh", "B" if header else "", 8)
        h = 6
        for text, wd in zip(cols, widths):
            pdf.cell(wd, h, text, border=1, align="C" if header else "L")
        pdf.ln(h)

    title("EpiRadar — 给赵老师的一页汇报")
    para("汇报人：郝家阳（202501212）  |  日期：2026-07-29", bold=True)
    para("稿件：EpiRadar v5.6（投稿 Epidemics / BMC Medicine）")
    para("代码：https://github.com/jiayang-hao/EpiRadar")

    sect("1. 与 Ho et al. (2023) [Reference #2] 有何不同？")
    para(
        "Ho 文标题即 Estimation of the Time-varying Reproduction Number——k(t) 是改善 R(t) 的"
        "配套参数；验证为 NB vs Poisson 比较，未涉及可识别性量化、覆盖率审计、实时推断或稀疏报告失败边界。"
    )
    para("EpiRadar 定位：把 k(t) 提升为独立监测对象，并回答「何时该信、何时不该报」。", bold=True)

    cw = [w * 0.22, w * 0.39, w * 0.39]
    row(["维度", "Ho et al. 2023", "EpiRadar"], cw, header=True)
    for r in [
        ["k(t)角色", "辅助 R(t)", "独立监测指标"],
        ["推断", "离线贝叶斯", "NUTS+EAKF(0.007s)"],
        ["可识别性", "未量化", "Fisher网格|rho|=0.014"],
        ["区间", "未审计", "覆盖率63-71%->1.4x加宽"],
        ["失败边界", "未刻画", "稀疏1/20不可识别"],
        ["验证", "NB vs Poisson", "四场景真值+K-fold"],
    ]:
        row(r, cw)
    para("外部一致性：日本 k(t) 0.22-3.31，与 Ho 香港波初 k<0.5 一致（验证，非抢功）。")

    sect("2. 与 modelSSE 的关系（互补，非替代）")
    para("有密接追踪 -> modelSSE（个体级）；仅有汇总周报 -> EpiRadar（回应 modelSSE 自述局限）。")

    sect("3. 三个科学问题")
    cw2 = [w * 0.28, w * 0.72]
    row(["问题", "结论"], cw2, header=True)
    row(["Q1 k(t)可估吗?", "log-k RMSE 0.7-0.8; Fisher网格R-k近正交"], cw2)
    row(["Q2 边界在哪?", "94%零报告周; 覆盖率63-71%"], cw2)
    row(["Q3 能部署吗?", "EAKF 3100x; 1.4x校准+门控"], cw2)

    sect("4. 新增实证")
    para("Fisher网格热图(Figure S4) | Ho baseline并排(ho_baseline_comparison.csv) | 平滑偏倚1560x")

    sect("5. 请您把关")
    para("1) Table 1A / §4.2.1 对 Ho 差异化表述是否准确？")
    para("2) Fisher网格+四场景仿真是否足以支撑可识别性边界 claim？")

    sect("6. 下一步（6周）")
    para("审阅 v5.6 引言+Discussion | 定稿投 Epidemics | 竞赛与论文分轨")

    pdf.ln(2)
    para(
        "一句话：Ho 建立离线 joint 估计可行性；EpiRadar 将其操作化为可审计的 k(t) 监测标准。",
        bold=True,
        size=10,
    )
    pdf.ln(1)
    para("附件：Table 1A | Figure S4 | ho_baseline_comparison.csv", size=8)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    pdf.output(str(out_path))
    return out_path


def main():
    p1 = build_pdf(OUT_PROJECT)
    p2 = build_pdf(OUT_DESKTOP)
    print(f"Wrote {p1}")
    print(f"Wrote {p2}")


if __name__ == "__main__":
    main()
