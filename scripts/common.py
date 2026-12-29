"""Shared deterministic, optimization-refusing utilities for PC-1434."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

# Refuse Python optimization flags (-O, -OO, PYTHONOPTIMIZE) so assertions stay active.
if sys.flags.optimize != 0 or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write(
        "ERROR: Refusing to run under Python optimization (-O/-OO/PYTHONOPTIMIZE).\n"
    )
    sys.exit(2)

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
sys.dont_write_bytecode = True

import flint  # type: ignore
import mpmath as mp  # type: ignore

flint.ctx.dps = 80
mp.mp.dps = 80

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def arb(x: Any) -> flint.arb:
    return flint.arb(x)


def arb_mid_str(x: flint.arb, digits: int = 30) -> str:
    return mp.nstr(mp.mpf(x.mid().str(digits + 12, radius=False)), digits)


def arb_rad_str(x: flint.arb) -> str:
    return f"{float(x.rad()):.3e}"


def arb_rec(x: flint.arb, digits: int = 24) -> dict[str, str]:
    lo = x.lower()
    hi = x.upper()
    return {
        "mid": arb_mid_str(x, digits),
        "rad": arb_rad_str(x),
        "lo": mp.nstr(mp.mpf(lo.str(digits + 12, radius=False)), digits),
        "hi": mp.nstr(mp.mpf(hi.str(digits + 12, radius=False)), digits),
    }


def write_json_det(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
