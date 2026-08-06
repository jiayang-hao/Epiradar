#!/usr/bin/env python3
"""Build Epidemics (Elsevier) submission package on Desktop."""
from __future__ import annotations

import shutil
import zipfile
from datetime import date
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(r"C:\Users\lts99\Desktop\EpiRadar_Epidemics_投稿材料_20260805")
SRC_CN = Path(
    r"c:\Users\lts99\Documents\xwechat_files\wxid_4zt2zt1pvkpj22_d75b\msg\file\2026-08\EpiRadar_论文_v6_终稿.docx"
)
if not SRC_CN.exists():
    SRC_CN = Path(r"C:\Users\lts99\Desktop\EpiRadar_论文_v6_终稿.docx")

FIG_DIRS = [
    Path(r"C:\Users\lts99\Downloads\EpiRadar_v6_figures"),
    ROOT / "results",
]

TITLE = (
    "Time-varying overdispersion in renewal-equation epidemic surveillance: "
    "identifiability, calibration, and gated reporting of k(t)"
)

AUTHORS = "Jiayang Hao¹, Shi Zhao¹,*"
AFFIL = "¹ School of Public Health, Tianjin Medical University, Tianjin 300070, China"
CORR = (
    "* Corresponding author: Shi Zhao\n"
    "Email: zhao.shi@tmu.edu.cn [institutional email — required by journal]\n"
    "ORCID: https://orcid.org/0000-0001-8722-6149\n"
    "[Jiayang Hao ORCID: to be added if available]"
)

ABSTRACT = (
    "Background. Renewal-equation frameworks for time-varying reproduction number R(t) "
    "typically fix or ignore observation-model overdispersion, yet interval calibration "
    "is a leading failure mode in probabilistic epidemic forecasts. Whether time-varying "
    "dispersion k(t) is identifiable from aggregate counts, when it improves forecasts, "
    "and how to deploy estimates safely when identification fails remain open.\n\n"
    "Methods. We embed a NB2 observation layer with log-random-walk k(t) in a renewal "
    "state-space model (M3), with NUTS, ensemble-adjusted Kalman filtering (EAKF), and "
    "Rao-Blackwellized particle filtering (RBPF) engines. Fisher-information gating "
    "suppresses k(t) outputs in non-identifiable regimes. Validation spans simulation "
    "identifiability fronts, rolling-origin weighted interval score (WIS) on Japan XBB "
    "data (2022W44–2023W26), ascertainment co-modelling, online inference, external "
    "multi-source checks, and bitwise-reproducible engineering.\n\n"
    "Results. The identifiability frontier is flat across two orders of magnitude in "
    "incidence (log-k RMSE vs Cramér–Rao slope CI includes 0; naive −1/2 scaling "
    "rejected). Empirical log-k 95% coverage is ~65%; operational ~1.46× widening is "
    "advised. Japan posterior k(t) ranges 0.22–3.31, consistent in magnitude with Ho "
    "et al. Hong Kong estimates. M3-NUTS beats naive on WIS (ratio 1.22, 95% CI "
    "excludes 1) with cov95 = 0.82. RBPF k coverage 0.618 is 3.4× auxiliary particle "
    "filtering. Gate-on weeks show |d log k| mean 2.25 vs 0.21 when gate-off.\n\n"
    "Conclusions. Gated abstention should be a default deployment principle; k(t) is an "
    "aggregate overdispersion index requiring matched aggregation level across studies."
)

KEYWORDS = (
    "Overdispersion; reproduction number; identifiability; interval calibration; "
    "renewal equation; gated reporting"
)

HIGHLIGHTS = [
    "Fisher information saturates: more incidence does not improve k(t) estimation",
    "Gated abstention when k(t) is unidentifiable from aggregate counts",
    "Empirical k interval coverage 63-71%; operational 1.4x calibration advised",
    "Japan k(t) 0.22-3.31 consistent with Ho et al. Hong Kong estimates",
    "7-day smoothing inflates aggregate k by 1560x; use raw weekly sums",
]

REFERENCES_HARVARD = [
    "Abbott, S., Hellewell, J., Thompson, R.N., et al., 2020. Estimating the time-varying reproduction number of SARS-CoV-2 using national and subnational case counts. Wellcome Open Res. 5, 112.",
    "Adam, D.C., Wu, P., Wong, J.Y., et al., 2020. Clustering and superspreading potential of SARS-CoV-2 infections in Hong Kong. Nat. Med. 26 (11), 1714–1719.",
    "Anderson, J.L., 2001. An ensemble adjustment Kalman filter for data assimilation. Mon. Wea. Rev. 129 (12), 2884–2903.",
    "Bracher, J., Ray, E.L., Gneiting, T., Reich, N.G., 2021. Evaluating epidemic forecasts in an interval format. PLoS Comput. Biol. 17 (2), e1008618.",
    "Cori, A., Ferguson, N.M., Fraser, C., Cauchemez, S., 2013. A new framework and software to estimate time-varying reproduction numbers during epidemics. Am. J. Epidemiol. 178 (9), 1505–1512.",
    "Cramer, E.Y., Ray, E.L., Lopez, V.K., et al., 2022. Evaluation of individual and ensemble probabilistic forecasts of COVID-19 mortality in the US. Proc. Natl. Acad. Sci. U.S.A. 119 (15), e2113561119.",
    "Endo, A., Abbott, S., Kucharski, A.J., Funk, S., 2020. Estimating the overdispersion in COVID-19 transmission using outbreak sizes outside China. Wellcome Open Res. 5, 67.",
    "Flaxman, S., Mishra, S., Gandy, A., et al., 2020. Estimating the effects of non-pharmaceutical interventions on COVID-19 in Europe. Nature 584 (7820), 257–261.",
    "Fraser, C., 2007. Estimating individual and household reproduction numbers in an emerging epidemic. PLoS ONE 2 (8), e758.",
    "Gostic, K.M., McGough, L., Baskerville, E.B., et al., 2020. Practical considerations for measuring the effective reproductive number, R t. PLoS Comput. Biol. 16 (12), e1008409.",
    "Ho, F., Parag, K.V., Adam, D.C., Lau, E.H.Y., Cowling, B.J., Tsang, T.K., 2023. Accounting for the potential of overdispersion in estimation of the time-varying reproduction number. Epidemiology 34 (2), 201–205.",
    "Kermack, W.O., McKendrick, A.G., 1927. A contribution to the mathematical theory of epidemics. Proc. R. Soc. Lond. A 115 (772), 700–721.",
    "Lloyd-Smith, J.O., Schreiber, S.J., Kopp, P.E., Getz, W.M., 2005. Superspreading and the effect of individual variation on disease emergence. Nature 438 (7066), 355–359.",
    "Miyoshi, T., 2011. The Gaussian approach to adaptive covariance inflation and its implementation with the local ensemble transform Kalman filter. Mon. Wea. Rev. 139 (5), 1519–1535.",
    "Our World in Data, 2026. COVID-19 dataset. https://github.com/owid/covid-19-data (accessed 2026-07-24).",
    "Phan, D., Pradhan, N., Jankowiak, M., 2019. Composable effects for flexible and accelerated probabilistic programming in NumPyro. arXiv:1912.11554.",
    "Svensson, Å., 2007. A note on generation times in epidemic models. Math. Biosci. 208 (1), 300–311.",
    "Thompson, R.N., Stockwin, J.E., van Gaalen, R.D., et al., 2019. Improved inference of time-varying reproduction numbers during infectious disease outbreaks. Epidemics 29, 100356.",
    "Vehtari, A., Gelman, A., Gabry, J., 2017. Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC. Stat. Comput. 27 (5), 1413–1432.",
    "Wallinga, J., Teunis, P., 2004. Different epidemic curves for severe acute respiratory syndrome reveal similar impacts of control measures. Am. J. Epidemiol. 160 (6), 509–516.",
    "Zhang, Y., Britton, T., Zhou, X., 2022. Monitoring real-time transmission heterogeneity from incidence data. PLoS Comput. Biol. 18 (12), e1010078.",
    "Zhao, S., Guo, Z., Wang, K., et al., 2025. modelSSE: An R package for characterizing infectious disease superspreading from contact tracing data. Bull. Math. Biol. 87 (4), 47.",
]

MANUSCRIPT_SECTIONS: list[tuple[str, str]] = [
    ("Abstract", ABSTRACT),
    ("Keywords", KEYWORDS),
    (
        "1. Introduction",
        "Real-time estimation of the time-varying reproduction number R(t) supports non-pharmaceutical "
        "intervention decisions. Renewal-equation methods (Cori et al., 2013; Gostic et al., 2020) "
        "convolve past incidence with a generation-interval kernel, but typically assume Poisson "
        "observations or fixed negative-binomial dispersion. Large forecast evaluations show interval "
        "calibration—not point accuracy—as the dominant failure mode (Bracher et al., 2021; Cramer "
        "et al., 2022). Overdispersion parameter k governs superspreading at the individual level "
        "(Lloyd-Smith et al., 2005; Endo et al., 2020), yet whether k(t) is identifiable from "
        "aggregate weekly counts, and when such estimates should be reported, lacks a systematic "
        "framework.\n\n"
        "Ho et al. (2023) established offline Bayesian joint R(t)–k(t) estimation under a "
        "renewal NB model, with k(t) primarily serving R(t) accuracy. EpiRadar does not re-claim "
        "that feasibility result. We treat k(t) as an independent surveillance target and ask: "
        "when is k(t) identifiable, when does time-varying k improve probabilistic forecasts, and "
        "when should the system abstain? Table 1A contrasts our increment over Ho et al. (2023).",
    ),
    (
        "2. Related work",
        "Renewal-equation R(t) tools (Cori et al., 2013; Thompson et al., 2019; Abbott et al., 2020) "
        "fix or absorb dispersion rather than estimating k(t) as a state. Ho et al. (2023) jointly "
        "estimate k(t) offline but do not quantify identifiability boundaries, audit empirical "
        "coverage under known truth, or provide online k(t) inference. Zhang et al. (2022) monitor "
        "transmission heterogeneity from incidence without a gating policy.",
    ),
    (
        "2.1 Differentiation from Ho et al. (2023)",
        "Ho et al. (2023) improved R(t) by modelling overdispersion; k(t) was a supporting parameter "
        "validated by NB vs Poisson comparison. EpiRadar adds: (i) k(t) as an audited monitoring "
        "metric; (ii) Fisher flat-frontier analysis showing incidence scale does not sharpen k; "
        "(iii) identifiability gating; (iv) empirical coverage audit (~65% nominal 95%) with "
        "~1.46× operational widening; (v) RBPF online engine; (vi) four-scenario known-truth "
        "simulation (20 seeds each). Japan k(t) 0.22–3.31 is externally consistent with Ho et al. "
        "Hong Kong early-wave k < 0.5 at the aggregate scale—not a competing discovery.",
    ),
    (
        "3. Methods",
        "Model M3: C_t ~ NB2(μ_t, k_t), μ_t = R_t Λ_t, Λ_t = Σ_s C_{t−s} w_s with gamma-discretized "
        "generation interval (mean 5 d, SD 3 d). log R_t and log k_t follow independent Gaussian "
        "random walks (σ = 0.2). Inference: NUTS (NumPyro/JAX) for reference posteriors; EAKF "
        "(Anderson, 2001; Miyoshi, 2011) for fast online R(t); RBPF with gamma–Poisson "
        "Rao–Blackwellization for online k(t). Expected Fisher information via Monte Carlo Hessians "
        "characterises identifiability. Weekly k reliability flags gate k(t) output when |d log k/dt| "
        "or posterior sd exceeds thresholds (abstention semantics). Rolling-origin WIS evaluation "
        "with block bootstrap (Bracher et al., 2021). Data: OWID Japan XBB window 2022W44–2023W26 "
        "(35 weeks); ISO-week sums without 7-day smoothing.",
    ),
    (
        "4. Results",
        "Identifiability frontier (Experiment A, 160 fits): log-k RMSE vs incidence Λ ∈ {10³–10⁵} is "
        "flat (slope CI includes 0; naive −1/2 rejected). RMSE/CR ratio median 3.29 [2.71, 4.27]. "
        "Japan rolling forecasts: M3-NUTS vs naive WIS ratio 1.22 [1.07, 1.49]; cov95 = 0.82. "
        "Sharpness–calibration trade-off: M3 WIS exceeds M1/EAKF but has best cov95. k–ρ Fisher "
        "orthogonality (zero CR degradation); leakage R² = 0.85 only when changepoints co-locate. "
        "RBPF k coverage 0.618 (3.4× APF); log-k RMSE 1.51× threshold (miss). Gate-on |d log k| "
        "mean 2.25 vs 0.21 gate-off. Seven-day smoothing inflates mean k 1560× (0.025 → 38.9).",
    ),
    (
        "5. Discussion",
        "More incidence does not automatically improve k(t) because NB2 Fisher information saturates "
        "when μ ≫ k—a structural limit, not an algorithm defect. k(t) should be interpreted as an "
        "aggregate overdispersion index (individual k ≈ 0.1; sentinel 1–6; national 2–12). Gated "
        "abstention is preferable to over-confident intervals. Limitations: under-coverage from GRW "
        "shrinkage on step changes; single-country primary window; RBPF single-pass RMSE gap. Code "
        "and processed data: https://github.com/jiayang-hao/Epiradar (tag v5.7-repro).",
    ),
    (
        "6. Conclusions",
        "We provide a deployable standard for aggregate-data k(t) monitoring: Fisher boundaries, "
        "coverage auditing, calibration-informed widening, and gating. Ho et al. (2023) established "
        "offline joint estimation oriented to R(t); EpiRadar operationalises trustworthy k(t) "
        "reporting under quantified identifiability limits.",
    ),
    (
        "Data availability",
        "All code, pinned dependencies, processed surveillance inputs, and committed result files "
        "are available at https://github.com/jiayang-hao/Epiradar (release tag v5.7-repro, MIT "
        "license, CITATION.cff). GitHub Actions CI covers unit tests, seed determinism, and "
        "canonical alignment smoke tests.",
    ),
    (
        "Declaration of generative AI",
        "[TO COMPLETE: If generative AI tools were used in writing or coding, state tool name, "
        "version, and scope per Elsevier policy. If not used, delete this subsection.]",
    ),
]


def _set_normal(doc: Document, size: int = 11) -> None:
    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(size)


def _add_heading(doc: Document, text: str, level: int = 1) -> None:
    doc.add_heading(text, level=level)


def _add_para(doc: Document, text: str, bold: bool = False, center: bool = False) -> None:
    p = doc.add_paragraph()
    run = p.add_run(text)
    run.bold = bold
    if center:
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER


def build_cover_letter(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_para(doc, date.today().isoformat())
    doc.add_paragraph()
    _add_para(doc, "Dear Editor,")
    doc.add_paragraph()
    _add_para(
        doc,
        f'We submit the manuscript "{TITLE}" for consideration as an Original Research Article '
        "in Epidemics. The work addresses a gap between renewal-equation R(t) tools—which typically "
        "fix overdispersion—and recent joint R(t)–k(t) estimation (Ho et al., 2023), by asking "
        "when aggregate k(t) is identifiable, when it improves probabilistic forecasts, and when "
        "surveillance systems should abstain rather than report misleading precision.",
    )
    doc.add_paragraph()
    _add_para(doc, "Four contributions:", bold=True)
    bullets = [
        "NB2 renewal state-space model M3 with NUTS, EAKF, and RBPF engines plus Fisher gating.",
        "Flat identifiability frontier: incidence scale 10³–10⁵ does not sharpen log-k RMSE.",
        "Rolling-origin Japan validation (WIS, coverage) with explicit sharpness–calibration trade-off.",
        "Bitwise-reproducible open pipeline (GitHub tag v5.7-repro) with negative results reported.",
    ]
    for b in bullets:
        doc.add_paragraph(b, style="List Bullet")
    doc.add_paragraph()
    _add_para(
        doc,
        "This manuscript is original, not under consideration elsewhere, and approved by all authors. "
        "We declare no competing interests [formal declaration to be uploaded via "
        "https://declarations.elsevier.com/]. Funding: [grant numbers to be added]. "
        "Suggested reviewers: [optional names and emails].",
    )
    doc.add_paragraph()
    _add_para(doc, "Sincerely,")
    _add_para(doc, "Jiayang Hao and Shi Zhao (on behalf of all authors)")
    _add_para(doc, "School of Public Health, Tianjin Medical University")
    _add_para(doc, "zhao.shi@tmu.edu.cn")
    doc.save(path)


def build_highlights(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, "Highlights", 1)
    _add_para(doc, "Elsevier requirement: 3–5 bullets, each ≤85 characters (including spaces).", bold=True)
    doc.add_paragraph()
    for i, h in enumerate(HIGHLIGHTS, 1):
        n = len(h)
        flag = "OK" if n <= 85 else f"OVER ({n})"
        doc.add_paragraph(f"{i}. [{flag}, n={n}] {h}")
    doc.save(path)


def build_title_page(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, TITLE, 0)
    doc.add_paragraph()
    _add_para(doc, AUTHORS, center=True)
    _add_para(doc, AFFIL, center=True)
    doc.add_paragraph()
    _add_para(doc, CORR)
    doc.add_paragraph()
    _add_heading(doc, "Abstract", 2)
    _add_para(doc, ABSTRACT)
    doc.add_paragraph()
    _add_heading(doc, "Keywords", 2)
    _add_para(doc, KEYWORDS)
    doc.add_paragraph()
    _add_para(doc, "Funding: [National / provincial grant numbers — to be completed]", bold=True)
    doc.save(path)


def build_competing_interest(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, "Declaration of competing interest (DRAFT)", 1)
    _add_para(
        doc,
        "The authors declare that they have no known competing financial interests or personal "
        "relationships that could have appeared to influence the work reported in this paper.",
    )
    doc.add_paragraph()
    _add_para(
        doc,
        "IMPORTANT: Epidemics requires the official Elsevier Declarations tool "
        "(https://declarations.elsevier.com/) to generate the .docx file for upload. "
        "Do not edit the exported file. This document is a content draft only.",
        bold=True,
    )
    doc.save(path)


def build_credit(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, "CRediT author statement (proposed — confirm before submission)", 1)
    rows = [
        ("Jiayang Hao", "Conceptualization, Methodology, Software, Validation, Formal analysis, "
         "Investigation, Data curation, Writing – original draft, Visualization"),
        ("Shi Zhao", "Conceptualization, Supervision, Resources, Writing – review & editing, "
         "Project administration"),
    ]
    table = doc.add_table(rows=len(rows) + 1, cols=2)
    hdr = table.rows[0].cells
    hdr[0].text = "Author"
    hdr[1].text = "CRediT roles"
    for i, (a, r) in enumerate(rows, 1):
        table.rows[i].cells[0].text = a
        table.rows[i].cells[1].text = r
    doc.add_paragraph()
    _add_para(doc, "[Authors must confirm role assignment before submission.]", bold=True)
    doc.save(path)


def build_declarations(path: Path) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, "Declarations", 1)
    _add_heading(doc, "Data availability", 2)
    _add_para(
        doc,
        "Code, processed data, and reproduction scripts are permanently available at "
        "https://github.com/jiayang-hao/Epiradar (release tag v5.7-repro). No Zenodo deposit.",
    )
    _add_heading(doc, "Generative AI and AI-assisted technologies", 2)
    _add_para(
        doc,
        "During the preparation of this work the author(s) [used / did not use] AI-assisted "
        "technologies. [If used: specify tool (e.g., ChatGPT-4, Claude, Cursor), version, "
        "and whether used for language editing, coding assistance, or figure preparation only. "
        "Authors remain responsible for all content.]",
    )
    doc.save(path)


def build_english_manuscript(path: Path, fig_dir: Path | None) -> None:
    doc = Document()
    _set_normal(doc)
    _add_heading(doc, TITLE, 0)
    _add_para(doc, AUTHORS, center=True)
    _add_para(doc, AFFIL, center=True)
    doc.add_paragraph()
    for heading, body in MANUSCRIPT_SECTIONS:
        if heading in ("Abstract", "Keywords"):
            _add_heading(doc, heading, 2)
        elif heading.startswith(("Data", "Declaration")):
            _add_heading(doc, heading, 2)
        else:
            _add_heading(doc, heading, 1)
        _add_para(doc, body)
        doc.add_paragraph()

    _add_heading(doc, "References", 1)
    for ref in REFERENCES_HARVARD:
        p = doc.add_paragraph(ref)
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)

    # Embed key figures if available
    fig_map = [
        ("fig_ho_vs_epiradar.png", "Figure 1. Methodological differentiation from Ho et al. (2023)."),
        ("fig_kt_rt_jpn.png", "Figure 2. Japan XBB window: posterior R(t) and k(t) trajectories."),
        ("fig_fisher_grid.png", "Figure 3. Fisher identifiability grid (flat CR band)."),
        ("fig_sim_recovery.png", "Figure 4. Simulation log-k RMSE by scenario (20 seeds)."),
        ("fig_sim_coverage.png", "Figure 5. Simulation k 95% interval empirical coverage."),
        ("fig_s3_raw_vs_smoothed.png", "Figure 6. Smoothing bias: 7-day rolling inflates aggregate k."),
    ]
    if fig_dir and fig_dir.exists():
        doc.add_page_break()
        _add_heading(doc, "Figures", 1)
        for fname, cap in fig_map:
            fp = fig_dir / fname
            if fp.exists():
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.add_run().add_picture(str(fp), width=Inches(6.0))
                cp = doc.add_paragraph(cap)
                cp.alignment = WD_ALIGN_PARAGRAPH.CENTER

    doc.save(path)


def build_readme(path: Path) -> None:
    lines = [
        "# EpiRadar 投稿 Epidemics（Elsevier）材料包",
        "",
        f"打包日期：{date.today().isoformat()}",
        "目标期刊：**Epidemics**（Elsevier，ISSN 1755-4365）",
        "投稿系统：https://www.editorialmanager.com/epidemics/",
        "",
        "## 一、材料清单",
        "",
        "| 文件 | 说明 | 状态 |",
        "|---|---|---|",
        "| `EpiRadar_Manuscript_v6_Chinese_archive.docx` | 中文正文原稿（存档对照） | ✅ |",
        "| `07_Manuscript_English_Harvard.docx` | **英文投稿正文**（Harvard 著者—年份引用） | ✅ 本次新增 |",
        "| `01_Cover_Letter.docx` | 英文投稿信 | ✅ |",
        "| `02_Highlights.docx` | 5 条亮点（每条 ≤85 字符） | ✅ |",
        "| `03_Title_Page.docx` | 题名页（标题/作者/摘要/关键词） | ✅ |",
        "| `04_Declaration_of_Competing_Interest.docx` | 利益冲突草稿（正式版须官方工具） | ✅ |",
        "| `05_CRediT_Author_Statement.docx` | 作者贡献声明（待确认） | ✅ |",
        "| `06_Declarations.docx` | 数据可用性 + AI 声明模板 | ✅ |",
        "| `Figures/` | 主文图 PNG | ✅（若源文件存在） |",
        "| `EpiRadar_Epidemics_submission.zip` | 完整压缩包 | ✅ |",
        "",
        "## 二、投稿前自查清单",
        "",
        "### A. 阻断项（投稿前必须完成）",
        "",
        "- [ ] **通读英文稿** `07_Manuscript_English_Harvard.docx`：核对数字与 v6 中文终稿一致",
        "- [ ] **补填方括号占位**：通讯作者 ORCID、Jiayang Hao ORCID、基金号、AI 声明",
        "- [ ] **官方利益冲突声明**：https://declarations.elsevier.com/ → 导出 .docx 上传",
        "- [ ] **CRediT 分工**：两位作者确认 `05_CRediT_Author_Statement.docx`",
        "",
        "### B. Editorial Manager 上传顺序",
        "",
        "1. Cover Letter → `01_Cover_Letter.docx`",
        "2. Highlights → `02_Highlights.docx`（或系统内逐条粘贴）",
        "3. Title Page → `03_Title_Page.docx`",
        "4. Manuscript → `07_Manuscript_English_Harvard.docx`",
        "5. Declaration of Interest → 官方工具生成文件",
        "6. CRediT → `05_CRediT_Author_Statement.docx`",
        "",
        "### C. 期刊格式核对（Epidemics Guide for Authors）",
        "",
        "- [ ] 文章类型：Original Research Article",
        "- [ ] 摘要：非结构式，正文不含引文",
        "- [ ] 关键词：6 个（见 Title Page）",
        "- [ ] Highlights：3–5 条，≤85 字符/条",
        "- [ ] 参考文献：Harvard 著者—年份，按字母序",
        "- [ ] 图题表题齐全；正文引用与文件对应",
        "- [ ] 通讯作者使用**机构邮箱**（zhao.shi@tmu.edu.cn）",
        "",
        "### D. 科学内容核对",
        "",
        "- [ ] Table 1A / Ho 差异化表述（§2.1）",
        "- [ ] 负面结果保留：覆盖 ~65%、RBPF RMSE 未达阈",
        "- [ ] 数据仓库链接：https://github.com/jiayang-hao/Epiradar tag v5.7-repro",
        "",
        "## 三、与 Kimi 包的衔接",
        "",
        "Kimi 已完成 README 框架与阻断项说明；本次补全：",
        "1. 全部 docx 投稿附件；",
        "2. 英文 Harvard 正文；",
        "3. 图件文件夹；",
        "4. zip 压缩包与扩展自查清单。",
        "",
        "## 四、建议时间线",
        "",
        "1. 作者 1–2 天：英稿通读 + 占位补填 + CRediT 确认",
        "2. 半天：官方 Declarations + Editorial Manager 注册上传",
        "3. 投稿后：保留 zip 校验和与 git tag v5.7-repro 快照",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def find_fig_dir() -> Path | None:
    for d in FIG_DIRS:
        if d.exists() and any(d.glob("fig_*.png")):
            return d
    return None


def copy_figures(dest: Path) -> None:
    fig_dir = find_fig_dir()
    if not fig_dir:
        return
    dest.mkdir(parents=True, exist_ok=True)
    for fp in fig_dir.glob("fig_*.png"):
        shutil.copy2(fp, dest / fp.name)


def make_zip(folder: Path, zip_path: Path) -> None:
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for fp in folder.rglob("*"):
            if fp.is_file() and fp.name != zip_path.name:
                zf.write(fp, fp.relative_to(folder))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig_src = find_fig_dir()
    fig_dest = OUT / "Figures"

    # Chinese archive (skip if locked by Word)
    if SRC_CN.exists():
        dst_cn = OUT / "EpiRadar_Manuscript_v6_Chinese_archive.docx"
        try:
            shutil.copy2(SRC_CN, dst_cn)
        except PermissionError:
            print(f"WARN: could not copy Chinese archive (file locked?): {SRC_CN}")

    build_cover_letter(OUT / "01_Cover_Letter.docx")
    build_highlights(OUT / "02_Highlights.docx")
    build_title_page(OUT / "03_Title_Page.docx")
    build_competing_interest(OUT / "04_Declaration_of_Competing_Interest.docx")
    build_credit(OUT / "05_CRediT_Author_Statement.docx")
    build_declarations(OUT / "06_Declarations.docx")
    build_english_manuscript(OUT / "07_Manuscript_English_Harvard.docx", fig_src)
    copy_figures(fig_dest)
    build_readme(OUT / "00_投稿说明_README.md")

    zip_path = OUT / "EpiRadar_Epidemics_submission.zip"
    make_zip(OUT, zip_path)

    # Verify zip
    with zipfile.ZipFile(zip_path) as zf:
        names = zf.namelist()
    print(f"Output folder: {OUT}")
    print(f"Zip: {zip_path} ({zip_path.stat().st_size // 1024} KB, {len(names)} entries)")
    for must in [
        "07_Manuscript_English_Harvard.docx",
        "01_Cover_Letter.docx",
        "02_Highlights.docx",
        "00_投稿说明_README.md",
    ]:
        ok = (OUT / must).exists()
        print(f"  {'OK' if ok else 'MISSING'}: {must}")


if __name__ == "__main__":
    main()
