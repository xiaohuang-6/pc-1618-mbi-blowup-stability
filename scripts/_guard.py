"""Shared integrity guards and high-precision helpers for PC-1618 verification."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any


def refuse_python_optimize() -> None:
    """Exit with literal code 2 if Python optimization (-O / PYTHONOPTIMIZE) is active."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or (opt_env != "" and opt_env != "0"):
        sys.stderr.write("ERROR: Python optimization (-O / PYTHONOPTIMIZE) is forbidden; exiting with code 2.\n")
        sys.exit(2)


def repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def write_deterministic_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def arb_str(x: Any, digits: int = 25) -> str:
    return x.str(digits, radius=False)


def arb_mid_float(x: Any) -> float:
    return float(x.mid())


def arb_rad_float(x: Any) -> float:
    return float(x.rad())


def check_zero_expr(expr: Any, label: str) -> str:
    import sympy as sp
    simplified = sp.simplify(sp.trigsimp(sp.expand(expr)))
    if simplified != 0:
        raise AssertionError(f"SymPy residual nonzero for {label}: {simplified}")
    return str(simplified)
