#!/usr/bin/env bash
# 通用环境检查：校验指定 conf YAML 中 tools 段声明的所有可执行文件均可用
# 用法：bash script/check_env.sh <config_path>
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="${1:-}"

if [[ -z "$CONFIG_PATH" ]]; then
    echo "[ERROR] 用法: bash script/check_env.sh <config_path>" >&2
    exit 1
fi

if [[ ! -f "$CONFIG_PATH" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_PATH" >&2
    exit 1
fi

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

require_cmd() {
    local cmd="$1"
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "[ERROR] Required command not found: $cmd" >&2
        exit 1
    fi
}

# 绝对路径要求可执行，非绝对路径则要求能在 PATH 中找到
check_tool() {
    local label="$1"
    local tool_path="$2"
    if [[ -z "$tool_path" ]]; then
        return 0
    fi
    if [[ "$tool_path" = /* ]]; then
        if [[ ! -x "$tool_path" ]]; then
            echo "[ERROR] $label 不可执行: $tool_path" >&2
            exit 1
        fi
    else
        require_cmd "$tool_path"
    fi
}

require_cmd bash
require_cmd awk
require_cmd flock

check_tool "python_bin"   "${CFG_TOOLS_PYTHON_BIN:-}"
check_tool "bcftools_bin" "${CFG_TOOLS_BCFTOOLS_BIN:-}"
check_tool "bgzip_bin"    "${CFG_TOOLS_BGZIP_BIN:-}"
check_tool "tabix_bin"    "${CFG_TOOLS_TABIX_BIN:-}"
check_tool "cxx_bin"      "${CFG_TOOLS_CXX_BIN:-}"

if [[ -n "${CFG_TOOLS_PYTHON_ENV_PREFIX:-}" && ! -d "$CFG_TOOLS_PYTHON_ENV_PREFIX" ]]; then
    echo "[ERROR] conda 环境前缀不存在: $CFG_TOOLS_PYTHON_ENV_PREFIX" >&2
    exit 1
fi

echo "[OK] Environment check passed."
