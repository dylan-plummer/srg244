#!/usr/bin/env bash
# Verification for srg(244,108,42,52). Needs Python 3.10+ with numpy and python-igraph (bliss).
# Usage: ./verify_all.sh (about 10 minutes); FULL=1 ./verify_all.sh adds the 4096-graph classification.
# Every check exits nonzero on failure, so the script stops at the first failed check.
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
export MPLCONFIGDIR=${MPLCONFIGDIR:-$(mktemp -d)}
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
echo "== original generator and pair-by-pair check (standard library)"
cd "$ROOT/construct"
$PY -I construct.py "$TMP/main.g6" >/dev/null
cmp "$TMP/main.g6" ../graphs/srg244_108_42_52.g6 || { echo "FAIL: construct.py does not reproduce graphs/srg244_108_42_52.g6"; exit 1; }
echo "construct.py reproduces graphs/srg244_108_42_52.g6 byte for byte"
$PY -I verify.py
$PY -I verify.py ../graphs/family.g6
echo "== independent rebuild from the note (Theorem 1.1, Proposition 3.3)"
cd "$ROOT/verify"
$PY rebuild.py
echo "== Lemma 3.1 (16 maps); Lemma 3.4 and negation (all 4096 choices)"
$PY sep_check.py
$PY extra_checks.py
echo "== README further properties"
$PY props.py
$PY extra_props.py
if [ "${FULL:-0}" = 1 ]; then
  echo "== Proposition 1.2: classification of all 4096 choices"
  $PY family_check.py
fi
echo "ALL DONE"
