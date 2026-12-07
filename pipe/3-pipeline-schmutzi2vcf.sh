#!/usr/bin/env bash
# schmutzi 日志 → 单倍体群体 VCF 启动器：只做环境检查与日志，计算全部由 bin/schmutzi2vcf 完成。
#   bash pipe/3-pipeline-schmutzi2vcf.sh conf/3-pipeline-schmutzi2vcf.yaml [额外 schmutzi2vcf 参数...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -gt 0 && "$1" != -* ]]; then CONF="$1"; shift; else CONF="$ROOT/conf/3-pipeline-schmutzi2vcf.yaml"; fi
[[ -f "$CONF" ]] || { echo "config not found: $CONF" >&2; exit 1; }
# 读取配置 project 段的键值（去掉引号与行尾注释）
conf_get() {
    awk -v key="$1" '
        /^[^[:space:]#]/ { sec = $0; sub(/:.*/, "", sec) }
        sec == "project" && $0 ~ "^[[:space:]]+" key ":" {
            v = $0; sub(/^[^:]*:[[:space:]]*/, "", v); sub(/[[:space:]]+#.*$/, "", v)
            gsub(/^["\x27]|["\x27]$/, "", v); print v; exit
        }' "$CONF"
}
BASE="$(conf_get base_dir)"
CONF_DIR="$(cd "$(dirname "$CONF")" && pwd)"
if [[ -z "$BASE" ]]; then BASE="$(dirname "$CONF_DIR")"; elif [[ "$BASE" != /* ]]; then BASE="$CONF_DIR/$BASE"; fi
BIN="$(conf_get bin)"
BIN="${BIN:-bin/schmutzi2vcf}"
[[ "$BIN" == /* ]] || BIN="$BASE/$BIN"
# 自定义名称（top / ps 中显示的进程名）：不存在时建立指向编译产物的链接
BUILT="$ROOT/bin/schmutzi2vcf"
if [[ ! -e "$BIN" && -x "$BUILT" ]]; then
    mkdir -p "$(dirname "$BIN")"
    if [[ "$(cd "$(dirname "$BIN")" && pwd)" == "$ROOT/bin" ]]; then ln -s "schmutzi2vcf" "$BIN"; else ln -s "$BUILT" "$BIN"; fi
fi
[[ -x "$BIN" ]] || { echo "executable not found: $BIN (run: bash fasta2vcf/build.sh)" >&2; exit 1; }
LOG_DIR="$ROOT/logs"; mkdir -p "$LOG_DIR"
LOG="$LOG_DIR/schmutzi2vcf.$(date +%Y%m%d_%H%M%S).log"
echo "log: $LOG" >&2
set +e
"$BIN" --config "$CONF" "$@" 2> >(tee "$LOG" >&2)
rc=$?
set -e
wait
exit $rc
