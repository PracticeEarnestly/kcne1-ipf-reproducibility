#!/usr/bin/env bash
set -euo pipefail
: "${KCNE1_PYTHON:?Set KCNE1_PYTHON to the recorded Python interpreter}"
module_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if (( $# == 0 )); then set -- check-inputs; fi
exec "$KCNE1_PYTHON" "$module_dir/driver.py" "$@"
