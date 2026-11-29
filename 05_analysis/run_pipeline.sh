#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
exec "${T2D9_PYTHON:-python3}" "$HERE/run_analysis.py" "$@"
