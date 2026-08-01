"""Repository-root paths — import from any script under code/ or experiments/."""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / "code"
DATA = ROOT / "data"
DATA_PUBLIC = DATA / "public"
DATA_PROCESSED = DATA_PUBLIC / "processed"
DATA_RAW = DATA_PUBLIC / "raw"
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
EXPERIMENTS = ROOT / "experiments"
TESTS = ROOT / "tests"
