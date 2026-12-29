#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# 1. Verify optimization flags are refused with exit code 2
set +e
python3 -O scripts/common.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 scripts/common.py >/dev/null 2>&1
RC_ENV=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_ENV" -ne 2 ]]; then
    echo "ERROR: Expected exit 2 for -O ($RC_O) and PYTHONOPTIMIZE=1 ($RC_ENV)" >&2
    exit 1
fi
echo "OPT_GUARD=PASS (-O -> $RC_O, PYTHONOPTIMIZE=1 -> $RC_ENV)"

# 2. Verify SHA-256 manifest before running (if present and not regenerating)
if [[ "${SKIP_PRE_MANIFEST:-0}" != "1" ]]; then
    python3 -B scripts/check_manifest.py verify
fi

# 3. Recompute all theorems and dynamic audit deterministically
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/audit_literature.py

# 4. Compile and run independent zero-dependency ISO C++17 cross-check in temp dir
TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o "$TMPBIN/crosscheck"
"$TMPBIN/crosscheck"

# 5. Re-verify SHA-256 manifest (confirms byte-identical regeneration of data/*.json!)
if [[ "${SKIP_POST_MANIFEST:-0}" != "1" ]]; then
    python3 -B scripts/check_manifest.py verify
    python3 -B scripts/tamper_suite.py
fi

# 6. Markdown math delimiters, forbidden files, pyc, and leak checks
python3 -B scripts/check_md.py

echo "VERIFY_SH=PASS"
