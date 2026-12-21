#!/usr/bin/env bash
# Syntax checks only. They do not test the analysis.
set -euo pipefail
cd "$(dirname "$0")/../scripts"
fail=0
for f in *.sh; do [ -e "$f" ] || continue; bash -n "$f" || { echo "bash -n failed: $f"; fail=1; }; done
for f in *.py; do [ -e "$f" ] || continue; python3 -I -m py_compile "$f" || { echo "py_compile failed: $f"; fail=1; }; done
if command -v Rscript >/dev/null; then for f in *.R; do [ -e "$f" ] || continue; Rscript -e "invisible(parse('$f'))" || fail=1; done; fi
find . -name __pycache__ -prune -exec rm -rf {} + 2>/dev/null || true
[ "$fail" -eq 0 ] && echo "smoke OK"
exit "$fail"
