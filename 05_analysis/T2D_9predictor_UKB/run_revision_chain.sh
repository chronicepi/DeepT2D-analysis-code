#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
: "${T2D9_OUTPUT_DIR:?Set an external prepared results directory}"
exec "${T2D9_PYTHON:-python3}" "$HERE/../run_analysis.py" revision --prepared --output "$T2D9_OUTPUT_DIR" "$@"
