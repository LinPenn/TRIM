#!/usr/bin/env bash

set -euo pipefail

TRIM_BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck disable=SC1091
[[ -f "${TRIM_BASE_DIR}/config.sh" ]] && source "${TRIM_BASE_DIR}/config.sh"

PY="${CONDA_BASE:-}/envs/${CONDA_ENV:-}/bin/python"
[[ -x "$PY" ]] || PY="$(command -v python3 || command -v python)"

exec "$PY" "${TRIM_BASE_DIR}/web/server.py" "$@"
