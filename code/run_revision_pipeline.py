"""一键执行评审修订清单（1–2 周任务）

用法:
  python run_revision_pipeline.py              # 全量（模拟 20×4 较慢）
  python run_revision_pipeline.py --quick      # 模拟 6×4 + 其余全跑
  python run_revision_pipeline.py --skip-sim   # 跳过模拟，仅汇总/图表/基准
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / "code"
PY = sys.executable


def run(cmd: list[str], desc: str) -> None:
    print(f"\n{'=' * 60}\n{desc}\n{'=' * 60}", flush=True)
    subprocess.run(cmd, cwd=CODE, check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="模拟 6 重复/场景")
    ap.add_argument("--skip-sim", action="store_true")
    args = ap.parse_args()
    n = 6 if args.quick else 20

    if not args.skip_sim:
        run([PY, "run_simulation_study.py", "all", "1", str(n)],
            f"CRITICAL #1: 模拟研究 4 场景 × {n} 重复")
    run([PY, "aggregate_simulation.py"], "汇总模拟 + fig_sim_*")
    run([PY, "run_benchmark_timing.py"], "MAJOR: 速度基准")
    run([PY, "run_sensitivity_extended.py"], "MAJOR #6: raw vs smoothed 敏感性")

    china_npy = ROOT / "data" / "china_xbb_cases.npy"
    if not china_npy.is_file():
        run([PY, "prep_china_xbb_npy.py"], "生成 china_xbb_cases.npy")
    run([PY, "-c", f"""
import numpy as np, pandas as pd, sys
from pathlib import Path
ROOT = Path(r'{ROOT}')
sys.path.insert(0, str(ROOT / 'code'))
from epiradar_v5_final_package import AblationStudy, SensitivityMatrix, PublicationFigures
C = np.load(ROOT / 'data' / 'china_xbb_cases.npy')
df = AblationStudy(C).run_all()
df.to_csv(ROOT / 'results' / 'ablation_study.csv', index=False)
sens = SensitivityMatrix(C).run_all_dimensions()
PublicationFigures.fig_ablation_study(df, str(ROOT / 'results' / 'fig_s1_ablation.png'))
PublicationFigures.fig_sensitivity_heatmap(sens, str(ROOT / 'results' / 'fig_s2_sensitivity.png'))
print('ablation + fig_s1/s2 done')
"""], "消融 + 敏感性热图")

    print(f"\n修订流水线完成 → {ROOT / 'results'}")
    print("对照表 → docs/REVISION_CHECKLIST.md")


if __name__ == "__main__":
    main()
