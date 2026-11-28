#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="${1:-$PROJECT_ROOT/conf/Config.yaml}"

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

require_var() {
    local var_name="$1"
    if [[ -z "${!var_name:-}" ]]; then
        echo "[ERROR] Missing required config value: $var_name" >&2
        exit 1
    fi
}

require_var CFG_TOOLS_AWK_BIN
require_var CFG_TOOLS_XARGS_BIN

if ! command -v "$CFG_TOOLS_AWK_BIN" >/dev/null 2>&1; then
    echo "[ERROR] awk executable not found: $CFG_TOOLS_AWK_BIN" >&2
    exit 1
fi

if ! command -v "$CFG_TOOLS_XARGS_BIN" >/dev/null 2>&1; then
    echo "[ERROR] xargs executable not found: $CFG_TOOLS_XARGS_BIN" >&2
    exit 1
fi

if [[ -n "${CFG_TOOLS_PARALLEL_BIN:-}" ]] && command -v "$CFG_TOOLS_PARALLEL_BIN" >/dev/null 2>&1; then
    echo "[OK] Environment check passed. Execution backend: parallel"
    exit 0
fi

echo "[OK] Environment check passed. Execution backend: xargs"
