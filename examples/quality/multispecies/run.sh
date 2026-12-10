#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
staci_bin="${STACI_BIN:-$here/../../../build/staci}"
validate_bin="${STACI_QUALITY_VALIDATE_BIN:-$here/../../../build/staci_quality_validate}"
mode="${1:-eps}"
case "$mode" in eps) suffix="" ;; equilibrium) suffix="-equilibrium" ;; *) echo "Usage: $0 [eps|equilibrium]" >&2; exit 2 ;; esac
for case_name in thesis-2-6 tracer water_age chlorine; do
  "$validate_bin" "$here/$case_name$suffix.json" --json
  "$staci_bin" --quality "$here/$case_name$suffix.json"
done
