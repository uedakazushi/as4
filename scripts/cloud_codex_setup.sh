#!/usr/bin/env bash
# AS4 Cloud Codex environment preparation. No model calls or Git writes.
# Run from the checkout: bash scripts/cloud_codex_setup.sh
# Inspect only: bash scripts/cloud_codex_setup.sh --plan [--data-root PATH] [REPOSITORY_ROOT]
set -Eeuo pipefail
trap 'printf "AS4 setup failed at line %s. Resolve the reported dependency/access error, then rerun.\n" "$LINENO" >&2' ERR

as4_plan_only=0
as4_explicit_root=''
as4_data_root=''
as4_invocation_directory="$PWD"
while (( $# )); do
  case "$1" in
    --help|-h)
      printf '%s\n' 'Usage: bash cloud_codex_setup.sh [--plan] [--data-root PATH] [--root PATH | REPOSITORY_ROOT]' \
        'AS4_REPO_ROOT selects as4; default: the checkout containing this script.' \
        'Data lookup: --data-root, then AS4_DATA_ROOT, then sibling as4-data.' \
        'AS4_PYTHON selects an installed Python (Python 3.12 recommended).' \
        'No authentication, model, sandbox, remote, branch, or repository source is changed.'
      exit 0 ;;
    --plan) as4_plan_only=1; shift ;;
    --root|--data-root)
      if (( $# < 2 )) || [[ -z "$2" || "$2" == --* ]]; then printf '%s needs a path.\n' "$1" >&2; exit 2; fi
      if [[ "$1" == --root ]]; then
        if [[ -n "$as4_explicit_root" ]]; then printf 'Specify the as4 root only once.\n' >&2; exit 2; fi
        as4_explicit_root="$2"
      else
        as4_data_root="$2"
      fi
      shift 2 ;;
    --*) printf 'Unknown option: %s\n' "$1" >&2; exit 2 ;;
    *)
      if [[ -n "$as4_explicit_root" ]]; then printf 'Specify the as4 root only once.\n' >&2; exit 2; fi
      as4_explicit_root="$1"; shift ;;
  esac
done
as4_script_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
as4_start="${as4_explicit_root:-${AS4_REPO_ROOT:-$as4_script_root}}"
as4_start="$(cd -- "$as4_start" && pwd -P)"
as4_root="$(git -C "$as4_start" rev-parse --show-toplevel 2>/dev/null || true)"
if [[ -z "$as4_root" ]]; then as4_root="$as4_start"; fi
for as4_required in research/STATE.json research/plan_ja.tex requirements.txt scripts/check_project.py; do
  if [[ ! -f "$as4_root/$as4_required" ]]; then
    printf 'Not an AS4 checkout: missing %s. Pass its actual path.\n' "$as4_required" >&2
    exit 2
  fi
done
cd -- "$as4_root"
as4_python="${AS4_PYTHON:-python3}"
as4_location_args=(--root "$as4_root")
if [[ -n "$as4_data_root" ]]; then
  if [[ "$as4_data_root" != /* ]]; then as4_data_root="$as4_invocation_directory/$as4_data_root"; fi
  as4_location_args+=(--data-root "$as4_data_root")
fi
as4_packages=(
  ca-certificates git gh make python3 python3-venv python3-pip
  build-essential pkg-config libgmp-dev libmpfr-dev libflint-dev nodejs
  texlive-luatex texlive-lang-japanese texlive-latex-extra
  texlive-fonts-recommended lmodern latexmk poppler-utils
)
if (( as4_plan_only )); then
  printf 'Repository: %s\nPython selector: %s\n' "$as4_root" "$as4_python"
  printf 'Data checkout candidate: %s\n' "${as4_data_root:-${AS4_DATA_ROOT:-$(dirname -- "$as4_root")/as4-data}}"
  printf 'System package: %s\n' "${as4_packages[@]}"
  printf '%s\n' 'Python dependencies: use requirements.txt in a project-local .venv (binary wheels only).' \
    'Final gate: .venv/bin/python scripts/cloud_codex_check.py tangent --timeout 300' \
    'The gate checks core contracts, local asset metadata and two small tangent calculations.' \
    'Native/Japanese-PDF smoke is separate: scripts/cloud_codex_check.py smoke.' \
    'No asset download, Release credential check, nested Codex, full verify, manuscript build, or push.'
  exit 0
fi
if [[ ! -f scripts/cloud_codex_check.py ]]; then
  printf 'Copy the companion scripts/cloud_codex_check.py from the same kit first.\n' >&2
  exit 2
fi
if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  printf 'Run installation in the GitHub checkout selected by the Cloud environment.\n' >&2
  exit 2
fi
if ! command -v apt-get >/dev/null 2>&1 || ! command -v dpkg-query >/dev/null 2>&1; then
  printf 'This installer targets Debian/Ubuntu. Install the --plan dependencies through this environment\047s supported package manager, then run the smoke check.\n' >&2
  exit 2
fi
as4_missing=()
for as4_package in "${as4_packages[@]}"; do
  as4_status="$(dpkg-query -W -f='${db:Status-Status}' "$as4_package" 2>/dev/null || true)"
  if [[ "$as4_status" != installed ]]; then as4_missing+=("$as4_package"); fi
done
if (( ${#as4_missing[@]} )); then
  as4_elevate=()
  if (( EUID != 0 )); then
    if ! command -v sudo >/dev/null 2>&1; then
      printf 'System packages are missing, but no supported installer privilege is available. Ask the environment setup to install the listed packages.\n' >&2
      printf 'Missing: %s\n' "${as4_missing[@]}" >&2
      exit 3
    fi
    as4_elevate=(sudo -n)
  fi
  export DEBIAN_FRONTEND=noninteractive
  if [[ -x /usr/local/bin/cloud-agent-packages ]]; then
    "${as4_elevate[@]}" /usr/local/bin/cloud-agent-packages update
    "${as4_elevate[@]}" /usr/local/bin/cloud-agent-packages install "${as4_missing[@]}"
  else
    "${as4_elevate[@]}" apt-get -o Acquire::Retries=2 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 update
    "${as4_elevate[@]}" apt-get -o Acquire::Retries=2 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 \
      install -y --no-install-recommends "${as4_missing[@]}"
  fi
fi
if ! command -v "$as4_python" >/dev/null 2>&1; then
  printf 'Python executable unavailable: %s. Select an installed Python 3.12 in AS4_PYTHON.\n' "$as4_python" >&2
  exit 3
fi
"$as4_python" - <<'PY'
import json, pathlib, sys
if sys.version_info < (3, 10):
    raise SystemExit('Python 3.10 or later is required; Python 3.12 is recommended.')
state = json.loads(pathlib.Path('research/STATE.json').read_text(encoding='utf-8'))
if state.get('project_id') != 'as4-classification':
    raise SystemExit('This is not the expected AS4 project.')
PY
if [[ -e .venv && ! -x .venv/bin/python ]]; then
  printf 'Existing .venv is incomplete. Inspect it before repairing it; this script will not delete it.\n' >&2
  exit 3
fi
if [[ ! -x .venv/bin/python ]]; then "$as4_python" -m venv .venv; fi
.venv/bin/python -m pip install --disable-pip-version-check --only-binary=:all: -r requirements.txt
.venv/bin/python -m pip check
.venv/bin/python scripts/cloud_codex_check.py tangent "${as4_location_args[@]}" --timeout 300
.venv/bin/python scripts/cloud_research_start.py "${as4_location_args[@]}"
printf '%s\n' 'Core entry and the two small tangent calculations passed.' \
  'Native/Japanese-PDF execution and Release read/write credentials were not checked.' \
  'Prepare/publish the environment through its supported controls, then ask the active agent to complete the AS4 goal.' \
  'No second Codex process is needed. This setup result is not a classification completion certificate.'

