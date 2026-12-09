#!/usr/bin/env bash
# Project-local dependencies only. Existing Codex/authentication settings are preserved.
set -euo pipefail
as4_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd -- "$as4_root"
case "${1:-}" in
  "") ;;
  --check-tex) ;;
  *) echo 'Usage: bash scripts/bootstrap.sh [--check-tex]' >&2; exit 2 ;;
esac
if [[ ! -x .venv/bin/python ]]; then
  python3 -m venv .venv
fi
.venv/bin/python -m pip install -r requirements.txt
if [[ "${1:-}" == --check-tex ]]; then
  .venv/bin/python scripts/doctor.py --require-tex
else
  .venv/bin/python scripts/doctor.py
fi

