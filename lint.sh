#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

if [[ -z "${PYTHON:-}" && -x .venv/bin/python ]]; then
  PYTHON=.venv/bin/python
fi
PYTHON="$(command -v "${PYTHON:-python3}")"
for tool in ruff ty; do
  if ! "$PYTHON" -m "$tool" --version >/dev/null; then
    echo "Cannot run $tool. Install the development tools with $PYTHON -m pip install -e '.[dev]'." >&2
    exit 1
  fi
done
"$PYTHON" -m ruff check openvax tests
"$PYTHON" -m ty check --python "$PYTHON" --error-on-warning openvax
