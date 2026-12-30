#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization flags with literal exit code 2
opt_val="${PYTHONOPTIMIZE:-}"
if [[ -n "$opt_val" && "$opt_val" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE=$opt_val is forbidden; exiting with code 2." >&2
  exit 2
fi
for arg in "$@"; do
  if [[ "$arg" == "-O" || "$arg" == "-OO" ]]; then
    echo "ERROR: $arg is forbidden; exiting with code 2." >&2
    exit 2
  fi
done

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "=== [1/8] Checking theorem scripts T1-T5 ==="
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py

echo "=== [2/8] Dynamic primary-source audit ==="
python3 -B scripts/audit_literature.py

echo "=== [3/8] Zero-warning ISO C++17 cross-check ==="
python3 -B scripts/compare_cpp.py

echo "=== [4/8] Manifest SHA-256 verification ==="
python3 -B scripts/build_manifest.py --verify

echo "=== [5/8] 39 adversarial tamper tests ==="
python3 -B scripts/tamper_tests.py

echo "=== [6/8] Re-checking manifest (tamper_report.json unchanged) ==="
python3 -B scripts/build_manifest.py --verify

echo "=== [7/8] Hygiene checks (PYC_COUNT, LEAK_HITS, forbidden files) ==="
PYC_COUNT=$(find . -path ./.git -prune -o \( -name "*.pyc" -o -name "*.pyo" -o -name "__pycache__" \) -print | wc -l)
FORBIDDEN_COUNT=$(find . -path ./.git -prune -o \( -name "*.pdf" -o -name "*.tex" \) -print | wc -l)
K1="answer""_keys"
K2="physics-commons/aud""it"
K3="BEGIN [A-Z]+ PRIVATE ""KEY"
K4="gh""p_[A-Za-z0-9]{20,}"
K5="s""k-[A-Za-z0-9]{20,}"
LEAK_HITS=$(grep -rnE "${K1}|${K2}|${K3}|${K4}|${K5}" . --exclude-dir=.git --exclude=verify.sh || true)
LEAK_COUNT=$(printf '%s' "$LEAK_HITS" | sed '/^$/d' | wc -l)
echo "PYC_COUNT=$PYC_COUNT"
echo "FORBIDDEN_COUNT=$FORBIDDEN_COUNT"
echo "LEAK_HITS=$LEAK_COUNT"
if [[ "$PYC_COUNT" -ne 0 || "$FORBIDDEN_COUNT" -ne 0 || "$LEAK_COUNT" -ne 0 ]]; then
  echo "ERROR: Hygiene gate failed!" >&2
  exit 1
fi

echo "=== [8/8] VERIFY_ALL=PASS ==="
