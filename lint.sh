#!/usr/bin/env bash
set -euo pipefail

PYTHON="${PYTHON:-python3}"
if [[ -x ".venv/bin/python" ]]; then
  PYTHON=".venv/bin/python"
fi

if command -v ruff >/dev/null 2>&1; then
  ruff check openvax2 tests
elif "$PYTHON" -m ruff --version >/dev/null 2>&1; then
  "$PYTHON" -m ruff check openvax2 tests
fi
echo "Passes ruff check"

if command -v ty >/dev/null 2>&1; then
  ty check --error-on-warning openvax2
elif "$PYTHON" -m ty --version >/dev/null 2>&1; then
  "$PYTHON" -m ty check --error-on-warning openvax2
fi
echo "Passes ty check"
