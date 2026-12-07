#!/usr/bin/env bash
# 离线编译 fasta2vcf（minimap2 / htslib 源码包位于 third_party/，静态链接），可执行文件复制到项目根目录 bin/。
#   bash fasta2vcf/build.sh [--test] [-j N]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT="$(dirname "$ROOT")"
JOBS="$(nproc 2>/dev/null || echo 4)"; RUN_TEST=0
while [[ $# -gt 0 ]]; do
    case $1 in --test) RUN_TEST=1 ;; -j) JOBS=$2; shift ;; *) echo "unknown option $1" >&2; exit 1 ;; esac; shift
done
for t in cmake make cc c++ tar bzip2; do command -v "$t" >/dev/null || { echo "missing build tool: $t" >&2; exit 1; }; done
echo 'int main(){return 0;}' | c++ -std=c++17 -x c++ - -o /dev/null 2>/dev/null || { echo "C++17 compiler not usable" >&2; exit 1; }
printf '#include <zlib.h>\nint main(){return 0;}\n' | cc -x c - -lz -o /dev/null 2>/dev/null || { echo "zlib development files not found (zlib1g-dev / zlib-devel)" >&2; exit 1; }
# 项目目录移动后旧的 CMake 缓存指向原路径，重新配置
if [[ -f "$ROOT/build/CMakeCache.txt" ]] && ! grep -qxF "CMAKE_HOME_DIRECTORY:INTERNAL=$ROOT" "$ROOT/build/CMakeCache.txt"; then
    rm -rf "$ROOT/build"
fi
cmake -S "$ROOT" -B "$ROOT/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$ROOT/build" -j "$JOBS"
# 安装到配置文件 project.bin 指定的路径（即 top / ps 显示的进程名），未配置时为 bin/<程序名>
conf_bin() {   # conf 文件 -> project.bin 的值
    [[ -f "$1" ]] || return 0
    awk '/^[^[:space:]#]/ { sec = $0; sub(/:.*/, "", sec) }
         sec == "project" && /^[[:space:]]+bin:/ {
             v = $0; sub(/^[^:]*:[[:space:]]*/, "", v); sub(/[[:space:]]+#.*$/, "", v)
             gsub(/^["\x27]|["\x27]$/, "", v); print v; exit }' "$1"
}
for pair in fasta2vcf:1-pipeline-fasta2vcf gvcf2vcf:2-pipeline-gvcf2vcf schmutzi2vcf:3-pipeline-schmutzi2vcf; do
    tool=${pair%%:*}; conf="$PROJECT/conf/${pair#*:}.yaml"
    dest="$(conf_bin "$conf")"; dest="${dest:-bin/$tool}"
    [[ "$dest" == /* ]] || dest="$PROJECT/$dest"
    mkdir -p "$(dirname "$dest")"
    rm -f "$dest"
    install -m 755 "$ROOT/build/$tool" "$dest"
    echo "installed: $dest  ($("$dest" --version))"
done
if [[ $RUN_TEST == 1 ]]; then
    "$ROOT/build/f2v_unit_tests"
    bash "$ROOT/tests/run_tests.sh" "$ROOT/build" "$ROOT/tests/work"
fi
