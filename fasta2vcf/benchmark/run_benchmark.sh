#!/usr/bin/env bash
# 新旧流程基准测试：旧版 NUCmer 流程（解压自 Arc/archive.zip）vs fasta2vcf（同一输入、同一线程数）。
#
#   bash fasta2vcf/benchmark/run_benchmark.sh <WORK_DIR> [THREADS]
#
# 环境变量：
#   OLD_TOOLS  旧流程依赖的 conda bin 目录（nucmer、bcftools、python3、parallel 等）
#   DATASETS   要运行的数据集，空格分隔（默认 "mtb mt100 mt1000 hp20"）
#   SKIP_OLD   =1 时只运行新流程
# 结果：<WORK_DIR>/benchmark.tsv（每次运行一行）与 <WORK_DIR>/concordance.tsv
set -euo pipefail

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(dirname "$SRC")"
ARCHIVE="$ROOT/Arc/archive.zip"
WORK="${1:?usage: run_benchmark.sh WORK_DIR [THREADS]}"
T="${2:-8}"
OLD_TOOLS="${OLD_TOOLS:-/home/luolintao/miniconda3/envs/BigLin/bin}"
DATASETS="${DATASETS:-mtb mt100 mt1000 hp20}"
BIN="$SRC/build"
mkdir -p "$WORK"
WORK="$(cd "$WORK" && pwd)"
TSV="$WORK/benchmark.tsv"
CONC="$WORK/concordance.tsv"
[[ -s "$TSV" ]] || printf 'dataset\tpipeline\tsetting\tsamples\tref_bp\tthreads\twall_s\tuser_s\tsys_s\tcpu_s\tpeak_rss_kb\tread_bytes\twrite_bytes\ttemp_bytes\toutput_bytes\tsamples_per_s\tstage_timing\n' > "$TSV"
[[ -s "$CONC" ]] || printf 'dataset\tsetting\tcells_both_called\tconcordant\tdiscordant\tconcordance\tcalled_only_new\tcalled_only_old\tmissing_in_both\tindel_shared\tindel_only_new\tindel_only_old\tcallable_new\tcallable_old\n' > "$CONC"

LEGACY="$WORK/legacy"
if [[ "${SKIP_OLD:-0}" != 1 && ! -f "$LEGACY/pipe/1-pipeline-fasta→vcf.sh" ]]; then
    rm -rf "$LEGACY"; mkdir -p "$LEGACY"
    unzip -q "$ARCHIVE" -d "$LEGACY"
fi

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2; }

# 运行命令并记录 /usr/bin/time 与磁盘 I/O（WORK 所在块设备 /proc/diskstats 前后差值，设备级，扇区 512 B）
DEV="$(basename "$(df --output=source "$WORK" | tail -1)")"
disk_sectors() { awk -v d="$DEV" '$3==d{print $6, $10}' /proc/diskstats; }
measure() {
    local out="$1"; shift
    sync
    local b a
    b=$(disk_sectors)
    /usr/bin/time -v -o "$out.time" "$@"
    sync
    a=$(disk_sectors)
    printf '%s %s\n' "$b" "$a" | awk '{printf "read_bytes: %d\nwrite_bytes: %d\n", ($3-$1)*512, ($4-$2)*512}' > "$out.io"
}
tget() { grep -F "$2" "$1.time" | head -1 | awk -F': ' '{print $2}'; }
wall_s() { tget "$1" "Elapsed (wall clock)" | awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else print $1*60+$2 }'; }
io_get() { awk -v k="$2:" '$1==k{print $2}' "$1.io"; }

record() {   # dataset pipeline setting n ref_bp prefix temp_bytes output_bytes stage
    local ds=$1 pl=$2 set=$3 n=$4 rbp=$5 pre=$6 tmpb=$7 outb=$8 stage=$9
    local w u s r
    w=$(wall_s "$pre"); u=$(tget "$pre" "User time"); s=$(tget "$pre" "System time"); r=$(tget "$pre" "Maximum resident")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$pl" "$set" "$n" "$rbp" "$T" "$w" "$u" "$s" \
        "$(echo "$u + $s" | bc)" "$r" "$(io_get "$pre" read_bytes)" "$(io_get "$pre" write_bytes)" "$tmpb" "$outb" \
        "$(echo "scale=3; $n / $w" | bc)" "$stage" >> "$TSV"
}

prepare() {   # 生成数据集：DS_REF、DS_LIST、DS_CIRC、DS_SETTINGS
    local ds=$1 d="$WORK/data/$ds"
    mkdir -p "$d"
    case $ds in
        mtb)
            DS_REF="$ROOT/data/4-MTB/NC_000962.3.fna"; DS_CIRC=""; DS_SETTINGS="asm5"
            ls "$ROOT"/input/MTB/*.fasta > "$d/samples.list" ;;
        mt*)
            local n=${ds#mt}
            DS_REF="$d/chrM.fa"; DS_CIRC="--circular"; DS_SETTINGS="asm5"
            [[ -s "$DS_REF" ]] || cp "$ROOT/data/1-mtDNA/chrM.fasta" "$DS_REF"
            [[ -s "$d/sim/samples.list" ]] || "$BIN/f2v_simulate" random --ref "$DS_REF" --n "$n" --seed 7 --outdir "$d/sim" \
                --snp-rate 0.003 --indel-rate 0.0004 --nrun-rate 0.0001 --iupac-rate 0.0001 --cut-prob 0 --rc-prob 0.1 \
                --split-prob 0 --shared-sites 40 >/dev/null
            cut -f2 "$d/sim/samples.list" > "$d/samples.list" ;;
        hp*)
            local n=${ds#hp}
            DS_REF="$d/hp.fa"; DS_CIRC=""; DS_SETTINGS="asm5 asm10 asm20"
            [[ -s "$DS_REF" ]] || cp "$ROOT/data/2-HP/NC_000915.fasta" "$DS_REF"
            [[ -s "$d/sim/samples.list" ]] || "$BIN/f2v_simulate" random --ref "$DS_REF" --n "$n" --seed 11 --outdir "$d/sim" \
                --snp-rate 0.03 --indel-rate 0.002 --nrun-rate 0.0002 --iupac-rate 0.0001 --cut-prob 0.5 --rc-prob 0.5 \
                --split-prob 0.3 --shared-sites 2000 >/dev/null
            cut -f2 "$d/sim/samples.list" > "$d/samples.list" ;;
        *) log "unknown dataset $ds"; exit 1 ;;
    esac
    DS_LIST="$d/samples.list"
    DS_N=$(wc -l < "$DS_LIST")
    DS_BP=$(grep -v '^>' "$DS_REF" | tr -d '\n\r' | wc -c)
}

run_old() {   # dataset -> $WORK/runs/<ds>/old/out/Archive/merged_clean.vcf.gz
    local ds=$1 o="$WORK/runs/$ds/old"
    rm -rf "$o"; mkdir -p "$o/out" "$o/log"
    cp "$DS_LIST" "$o/list"; : > "$o/vcf2merge.txt"
    cat > "$o/conf.yaml" <<EOF
project:
  base_dir: "$LEGACY"
input:
  fasta_list: "$o/list"
paths:
  log_dir: "$o/log"
  reference: "$DS_REF"
  reference_csv: "$o/ref.csv"
  vcf_list: "$o/vcf2merge.txt"
scripts:
  fasta_to_csv: "pipe/script/1_fasta_to_csv.py"
  process: "pipe/script/2_process.py"
  vcf: "pipe/script/3_vcf.py"
output:
  base: "$o/out"
  delta: "Delta_files"
  coords: "Coords_files"
  snps: "Other_files"
  final_csv_n: "Final_CSV_N_files"
  vcf: "VCF_files"
  archive: "Archive"
tools:
  python_bin: "$OLD_TOOLS/python3"
  nucmer: "$OLD_TOOLS/nucmer"
  delta_filter: "$OLD_TOOLS/delta-filter"
  show_coords: "$OLD_TOOLS/show-coords"
  show_snps: "$OLD_TOOLS/show-snps"
  bgzip: "$OLD_TOOLS/bgzip"
  tabix: "$OLD_TOOLS/tabix"
  bcftools: "$OLD_TOOLS/bcftools"
  parallel: "$OLD_TOOLS/parallel"
  cxx_bin: "g++"
  run_filter: "src/5-1-run_filter.sh"
steps:
  step0: true
  step1: true
  step2: true
  step3: true
  step4: false
  step5: true
runtime:
  jobs_nucmer: $T
  jobs_process: $T
  batch_size: 500
  threads_bcftools: $T
  parallel_merge: $T
  threads_filter: $T
  keep_intermediate_vcf: true
  merge_mode: "all"
  missing_to_ref: false
  absent_sites: "ref"
  drop_all_missing: false
EOF
    log "old pipeline: $ds ($DS_N samples, T=$T)"
    (cd "$o" && PATH="$OLD_TOOLS:$PATH" measure "$o/m" bash "$LEGACY/pipe/1-pipeline-fasta→vcf.sh" "$o/conf.yaml" > "$o/run.log" 2>&1)
    local final="$o/out/Archive/merged_clean.vcf.gz"
    [[ -s "$final" ]] || { log "old pipeline produced no output for $ds"; return 1; }
    local tot outb stage
    tot=$(du -sb "$o/out" | cut -f1); outb=$(stat -c %s "$final")
    # 各阶段耗时：相邻 "=== Step" 标记之间的秒数
    stage=$(grep -E '^\[[0-9-]+ [0-9:]+\] \[INFO\]  === Step' "$o/run.log" | sed -E 's/^\[([^]]+)\].*=== (Step [0-9]+).*/\1\t\2/' |
        while IFS=$'\t' read -r ts st; do echo "$(date -d "$ts" +%s) ${st// /}"; done |
        awk -v end="$(date -r "$final" +%s)" '{t[NR]=$1; n[NR]=$2} END{for(i=1;i<=NR;i++){e=(i<NR?t[i+1]:end); printf "%s%s_s=%d", (i>1?";":""), n[i], e-t[i]}}')
    record "$ds" old nucmer "$DS_N" "$DS_BP" "$o/m" "$((tot - outb))" "$outb" "$stage"
}

run_new() {   # dataset preset -> $WORK/runs/<ds>/new_<preset>/out.vcf.gz
    local ds=$1 ps=$2 o="$WORK/runs/$ds/new_$2"
    rm -rf "$o"; mkdir -p "$o"
    log "fasta2vcf: $ds ($DS_N samples, preset $ps, T=$T)"
    # 带 --resume 时样本缓存写入磁盘，计入临时存储
    measure "$o/m" "$BIN/fasta2vcf" -r "$DS_REF" -l "$DS_LIST" -o "$o/out.vcf.gz" -t "$T" --preset "$ps" $DS_CIRC \
        --resume --log-dir "$o/log" --no-progress 2> "$o/run.log"
    local outb tmpb stage
    outb=$(( $(stat -c %s "$o/out.vcf.gz") + $(stat -c %s "$o/out.vcf.gz.tbi") ))
    tmpb=$(du -sb "$o/out.vcf.gz.f2v_cache" | cut -f1)
    stage=$(grep -o '\[timing\].*' "$o/run.log" | sed 's/\[timing\] //; s/ /;/g')
    record "$ds" fasta2vcf "$ps" "$DS_N" "$DS_BP" "$o/m" "$tmpb" "$outb" "$stage"
}

concord() {   # dataset preset
    local ds=$1 ps=$2 n="$WORK/runs/$ds/new_$2/out.vcf.gz" old="$WORK/runs/$ds/old/out/Archive/merged_clean.vcf.gz"
    [[ -s "$old" ]] || return 0
    "$BIN/f2v_compare" --a "$n" --b "$old" --diff "$WORK/runs/$ds/new_$ps/diff_vs_old.tsv" > "$WORK/runs/$ds/new_$ps/vs_old.txt"
    awk -F'\t' -v ds="$ds" -v ps="$ps" '{v[$1]=$2}
        END{tot=v["cells_both_called"]+v["called_only_in_a"]+v["called_only_in_b"]+v["missing_in_both"];
            cn=(v["cells_both_called"]+v["called_only_in_a"])/tot; co=(v["cells_both_called"]+v["called_only_in_b"])/tot;
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", ds, ps, v["cells_both_called"], v["concordant"],
            v["discordant"], v["concordance"], v["called_only_in_a"], v["called_only_in_b"], v["missing_in_both"],
            v["indel_events_shared"], v["indel_events_only_a"], v["indel_events_only_b"], cn, co}' \
        "$WORK/runs/$ds/new_$ps/vs_old.txt" >> "$CONC"
}

truth_eval() {   # 合成数据：与模拟真值比较
    local ds=$1 ps=$2 d="$WORK/data/$ds/sim"
    [[ -s "$d/truth.tsv" ]] || return 0
    "$BIN/f2v_validate" --vcf "$WORK/runs/$ds/new_$ps/out.vcf.gz" --ref "$DS_REF" --list "$d/samples.list" --truth "$d/truth.tsv" \
        --equiv 1 --report "$WORK/runs/$ds/new_$ps/truth_new.tsv" > /dev/null 2>&1 || true
}

for ds in $DATASETS; do
    prepare "$ds"
    for ps in $DS_SETTINGS; do run_new "$ds" "$ps"; truth_eval "$ds" "$ps"; done
    if [[ "${SKIP_OLD:-0}" != 1 ]]; then
        run_old "$ds" || true
        for ps in $DS_SETTINGS; do concord "$ds" "$ps"; done
    fi
done
log "results: $TSV"
column -t -s $'\t' "$TSV" | cut -c1-200 >&2
