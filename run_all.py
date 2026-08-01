#!/usr/bin/env python3
"""One-command verification entry point (repo-relative paths).

    python run_all.py              # test + determinism + smoke-gi + align
    python run_all.py --quick      # skip determinism (NUTS, ~2 min saved)
    python run_all.py --full       # include slow pytest integration test
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable


def run(cmd: list[str], desc: str) -> None:
    print(f"\n{'=' * 60}\n{desc}\n{'=' * 60}", flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="EpiRadar verification pipeline")
    ap.add_argument("--quick", action="store_true", help="skip determinism NUTS check")
    ap.add_argument("--full", action="store_true", help="include pytest -m slow")
    args = ap.parse_args()

    pytest_cmd = [PY, "-m", "pytest", "tests/test_suite.py", "-q"]
    if not args.full:
        pytest_cmd.extend(["-m", "not slow"])
    run(pytest_cmd, "pytest")
    if not args.quick:
        run([PY, "experiments/determinism_check.py"], "seed determinism")
    run([PY, "experiments/smoke_gi.py"], "canonical GI smoke")
    run([PY, "experiments/align_japan.py"], "align Japan results")
    run([PY, "experiments/align_fisher.py"], "align Fisher grid")
    print(f"\nrun_all: all checks passed → {ROOT}")


if __name__ == "__main__":
    main()
