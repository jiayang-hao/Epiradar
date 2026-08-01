#!/usr/bin/env python3
"""One-command verification + optional simulation runs (repo-relative paths).

    python run_all.py                    # test + determinism + smoke-gi + align
    python run_all.py --quick            # skip determinism NUTS
    python run_all.py S d 1 20           # scenario d, seeds 1-20 (supplement)
    python run_all.py fetch-mhlw         # MHLW Japan PCR tests weekly
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
PY = sys.executable


def run(cmd: list[str], desc: str, cwd: Path | None = None) -> None:
    print(f"\n{'=' * 60}\n{desc}\n{'=' * 60}", flush=True)
    subprocess.run(cmd, cwd=cwd or ROOT, check=True)


def verify(args: argparse.Namespace) -> None:
    pytest_cmd = [PY, "-m", "pytest", "tests/test_suite.py", "-q"]
    if not args.full:
        pytest_cmd.extend(["-m", "not slow"])
    run(pytest_cmd, "pytest")
    if not args.quick:
        run([PY, "experiments/determinism_check.py"], "seed determinism")
    run([PY, "experiments/smoke_gi.py"], "canonical GI smoke")
    run([PY, "experiments/align_japan.py"], "align Japan results")
    run([PY, "experiments/align_fisher.py"], "align Fisher grid")


def main() -> None:
    ap = argparse.ArgumentParser(description="EpiRadar verification & optional tasks")
    ap.add_argument("--quick", action="store_true", help="skip determinism NUTS check")
    ap.add_argument("--full", action="store_true", help="include pytest -m slow")
    ap.add_argument("command", nargs="*", help="S <scenario> <lo> <hi> | fetch-mhlw")
    args = ap.parse_args()

    if not args.command:
        verify(args)
        print(f"\nrun_all: all checks passed → {ROOT}")
        return

    cmd = args.command[0].lower()
    if cmd == "fetch-mhlw":
        run([PY, str(CODE / "fetch_mhlw_jpn_tests.py")], "MHLW Japan PCR tests")
        return

    if cmd == "s" and len(args.command) == 4:
        scenario, lo, hi = args.command[1], args.command[2], args.command[3]
        run(
            [PY, "run_simulation_study.py", scenario, lo, hi],
            f"simulation scenario {scenario} seeds {lo}-{hi}",
            cwd=CODE,
        )
        run([PY, "aggregate_simulation.py"], "aggregate simulation", cwd=CODE)
        return

    ap.error("usage: run_all.py | run_all.py S <a|b|c|d|all> <lo> <hi> | run_all.py fetch-mhlw")


if __name__ == "__main__":
    main()
