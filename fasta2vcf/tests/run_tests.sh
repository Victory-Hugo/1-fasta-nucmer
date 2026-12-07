#!/usr/bin/env bash
# fasta2vcf 自动化测试：确定性场景 + 随机化测试 + 规范验证 + 续跑与缓存失效。
# 用法：bash tests/run_tests.sh [BUILD_DIR] [WORK_DIR]
set -uo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
BUILD=${1:-$ROOT/build}
WORK=${2:-$ROOT/tests/work}
F2V=$BUILD/fasta2vcf
SIM=$BUILD/f2v_simulate
VAL=$BUILD/f2v_validate
CHRM=$(dirname "$ROOT")/data/1-mtDNA/chrM.fasta
for b in "$F2V" "$SIM" "$VAL"; do [[ -x $b ]] || { echo "missing $b (run build.sh first)"; exit 1; }; done
rm -rf "$WORK"; mkdir -p "$WORK"
REPORT=$WORK/test_report.tsv
printf 'test\tresult\tdetail\n' > "$REPORT"
PASS=0; FAIL=0

record() {  # name status detail
    printf '%s\t%s\t%s\n' "$1" "$2" "$3" >> "$REPORT"
    if [[ $2 == PASS ]]; then PASS=$((PASS+1)); printf '  [PASS] %s\n' "$1"
    else FAIL=$((FAIL+1)); printf '  [FAIL] %s  %s\n' "$1" "$3"; fi
}

# 取参考某位点（1-based）的碱基，以及一个不同于它的碱基
refbase() { awk -v c="$2" -v p="$3" '/^>/{n=substr($1,2); next} n==c{l=length($0); if(p<=off+l){print substr($0,p-off,1); exit} off+=l}' "$1"; }
altof() { case $1 in A) echo C;; C) echo G;; G) echo T;; *) echo A;; esac; }
alt2of() { case $1 in A) echo G;; C) echo T;; G) echo A;; *) echo C;; esac; }
alt3of() { case $1 in A) echo T;; C) echo A;; G) echo C;; *) echo G;; esac; }

# run_case NAME REF "SPEC1|SPEC2|..." [fasta2vcf 选项...]：每个规格生成一个样本，运行并严格验证
run_case() {
    local name=$1 ref=$2 specs=$3; shift 3
    local d=$WORK/$name; mkdir -p "$d"; : > "$d/truth.tsv"; : > "$d/list"
    local i=0 IFS='|'
    for sp in $specs; do
        i=$((i+1)); printf '%b\n' "$sp" > "$d/s$i.spec"
        "$SIM" sample --ref "$ref" --spec "$d/s$i.spec" --name "${name}_s$i" --out "$d/${name}_s$i.fa" --truth "$d/truth.tsv" --seed $i
        echo "$d/${name}_s$i.fa" >> "$d/list"
    done
    unset IFS
    "$F2V" -r "$ref" -l "$d/list" -o "$d/out.vcf.gz" -t 4 --log-dir "$d/log" --no-progress "$@" 2> "$d/run.log" || { record "$name" FAIL "fasta2vcf exit $?"; return 1; }
    local mode=all-sites
    for a in "$@"; do [[ $a == snp-all-sites || $a == variants-only ]] && mode=$a; done
    "$VAL" --vcf "$d/out.vcf.gz" --ref "$ref" --list "$d/list" --truth "$d/truth.tsv" --mode $mode --strict 1 \
        --max-false-missing "${MAXFM:-0}" --recon "${RECON:-1}" --equiv "${EQUIV:-0}" > "$d/validate.tsv" 2> "$d/validate.err"
    local rc=$?
    local det; det=$(awk -F'\t' '$1~/^(wrong|false_ref|false_missing|called_in_truth_missing|spec_errors|snp_recall|indel_recall|equivalent_representation)$/{printf "%s=%s ", $1, $2}' "$d/validate.tsv")
    [[ $rc == 0 ]] && record "$name" PASS "$det" || record "$name" FAIL "$det $(head -3 "$d/validate.err" | tr '\n' ' ')"
}

gt_of() { zcat "$1" | awk -v p="$2" '!/^#/ && $2==p {print $4">"$5":"$10; exit}'; }

echo "== reference"
R=$WORK/ref.fa
"$SIM" ref --len 60000,30000 --seed 42 --out "$R"
RREP=$WORK/ref_repeat.fa
"$SIM" ref --len 60000 --seed 43 --repeat 3000:2 --out "$RREP" 2> "$WORK/repeat_pos.txt"
L1=60000; L2=30000
b1000=$(refbase "$R" ctg1 1000); b2000=$(refbase "$R" ctg1 2000)

echo "== deterministic scenarios"
run_case identical_sample "$R" " "
run_case all_identical "$R" "|EXTRA|"
run_case single_snp "$R" "SNP ctg1 1000 $(altof $b1000)"
SP=""; for p in 3000 3001 3002 3003 3004; do SP+="SNP ctg1 $p $(altof $(refbase "$R" ctg1 $p))\n"; done
run_case consecutive_snps "$R" "$SP"
run_case multiallelic_snp "$R" "SNP ctg1 1000 $(altof $b1000)|SNP ctg1 1000 $(alt2of $b1000)|SNP ctg1 1000 $(alt3of $b1000)|"
run_case single_insertion "$R" "INS ctg1 5000 G"
run_case multi_insertion "$R" "INS ctg1 5000 ACGTTGCAAGGCTTAACGTA"
run_case single_deletion "$R" "DEL ctg1 7000 1"
run_case multi_deletion "$R" "DEL ctg1 7000 30"
run_case snp_and_indel_same_pos "$R" "SNP ctg1 2000 $(altof $b2000)|DEL ctg1 2001 4|INS ctg1 2000 TTG|"
R1=$WORK/ref1.fa; "$SIM" ref --len 60000 --seed 42 --out "$R1"
EQUIV=1 run_case complex_overlap "$R1" "SNP ctg1 2000 $(altof $b2000)\nDEL ctg1 2001 3|DEL ctg1 1999 6|INS ctg1 2000 AC\nSNP ctg1 2003 $(altof $(refbase "$R" ctg1 2003))|"
run_case n_run "$R" "NRUN ctg1 9000 200\nSNP ctg1 1000 $(altof $b1000)"
run_case iupac "$R" "IUPAC ctg1 9500 R\nIUPAC ctg1 9600 Y\nIUPAC ctg1 9700 K\nIUPAC ctg1 9800 M\nIUPAC ctg1 9900 S\nIUPAC ctg1 9950 W"
run_case partial_coverage "$R" "CUT ctg1 1 5000\nCUT ctg1 20001 25000\nCUT ctg2 28001 30000\nSNP ctg1 10000 $(altof $(refbase "$R" ctg1 10000))"
run_case reverse_complement "$R" "SNP ctg1 1000 $(altof $b1000)\nDEL ctg1 7000 5\nINS ctg2 400 GGA|RC ctg1\nRC ctg2\nSNP ctg1 1000 $(altof $b1000)\nDEL ctg1 7000 5\nINS ctg2 400 GGA"
run_case multi_contig_sample "$R" "SPLIT ctg1 15000\nSPLIT ctg1 40000\nSPLIT ctg2 10000\nSNP ctg1 30000 $(altof $(refbase "$R" ctg1 30000))\nRC ctg2"
run_case multi_contig_reference "$R" "SNP ctg2 100 $(altof $(refbase "$R" ctg2 100))\nDEL ctg2 20000 7\nSNP ctg1 100 $(altof $(refbase "$R" ctg1 100))"
run_case reference_ends "$R" "SNP ctg1 1 $(altof $(refbase "$R" ctg1 1))\nSNP ctg1 $L1 $(altof $(refbase "$R" ctg1 $L1))\nSNP ctg2 3 $(altof $(refbase "$R" ctg2 3))\nSNP ctg2 $((L2-1)) $(altof $(refbase "$R" ctg2 $((L2-1))))"
# 全样本缺失位点：所有样本均缺失同一区段，记录必须保留（覆盖检查）
run_case all_missing_sites_kept "$R" "CUT ctg1 30001 31000|CUT ctg1 30001 31000\nSNP ctg1 1000 $(altof $b1000)|"
# 重复区：孤立的重复拷贝无法唯一定位，必须缺失而不是参考
RP=$(sed -n 's/repeat copy 1 at \([0-9]*\)-\([0-9]*\).*/\1 \2/p' "$WORK/repeat_pos.txt"); set -- $RP; RS=$1; RE=$2
MAXFM=100000 run_case repeat_isolated_copy "$RREP" "ISOLATE ctg1 $RS $RE\nSNP ctg1 $((RS+1500)) $(altof $(refbase "$RREP" ctg1 $((RS+1500))))"
run_case conflicting_alignments "$R" "DUPCONFLICT ctg1 12001 16000 14000 $(altof $(refbase "$R" ctg1 14000))"
# 重复区样本中孤立拷贝的位点应全部缺失
d=$WORK/repeat_isolated_copy
nr=$(zcat "$d/out.vcf.gz" | awk -v s=$RS -v e=$RE '!/^#/ && $2>=s+100 && $2<=e-100 && $10!="."' | wc -l)
[[ $nr == 0 ]] && record repeat_positions_missing PASS "isolated repeat copy fully missing" || record repeat_positions_missing FAIL "$nr called"
# 冲突比对：冲突位点为缺失
g=$(gt_of "$WORK/conflicting_alignments/out.vcf.gz" 14000)
[[ ${g##*:} == "." ]] && record conflict_site_missing PASS "$g" || record conflict_site_missing FAIL "$g"

# 完全无法比对的样本：明确记录，不填充为参考
d=$WORK/unmappable; mkdir -p "$d"
"$SIM" ref --len 20000 --seed 999 --prefix junk --out "$d/junk.fa"
echo "$WORK/single_snp/single_snp_s1.fa" > "$d/list"; echo "$d/junk.fa" >> "$d/list"
"$F2V" -r "$R" -l "$d/list" -o "$d/out.vcf.gz" -t 2 --log-dir "$d/log" --no-progress 2> "$d/run.log"
ncalled=$(zcat "$d/out.vcf.gz" | awk '!/^#/ && $11!="."' | wc -l)
st=$(awk -F'\t' '$1=="junk"{print $2}' "$d/log/sample_status.tsv")
[[ $ncalled == 0 && $st == no_alignment ]] && grep -q junk "$d/log/no_alignment.log" \
    && record unmappable_sample PASS "status=$st, 0 called genotypes" || record unmappable_sample FAIL "status=$st called=$ncalled"

# 反向互补与正向获得一致基因型
gf=$(zcat "$WORK/reverse_complement/out.vcf.gz" | awk '!/^#/ && $10!=$11' | wc -l)
[[ $gf == 0 ]] && record revcomp_equals_forward PASS "identical GT columns" || record revcomp_equals_forward FAIL "$gf differing records"

# gzip 输入
d=$WORK/gzip_input; mkdir -p "$d"
gzip -c "$WORK/single_snp/single_snp_s1.fa" > "$d/single_snp_s1.fa.gz"; echo "$d/single_snp_s1.fa.gz" > "$d/list"
"$F2V" -r "$R" -l "$d/list" -o "$d/out.vcf.gz" --no-progress 2> "$d/run.log"
"$VAL" --vcf "$d/out.vcf.gz" --ref "$R" --list "$d/list" --truth "$WORK/single_snp/truth.tsv" --strict 1 --max-false-missing 0 > "$d/v.tsv" 2>&1 \
    && record gzip_input PASS "" || record gzip_input FAIL "$(head -2 "$d/v.tsv")"

echo "== circular reference"
if [[ -f $CHRM ]]; then
    M=$WORK/chrM.fa; cp "$CHRM" "$M"; LM=$(awk '!/^>/{n+=length($0)} END{print n}' "$M")
    m100=$(refbase "$M" chrM 100); m16500=$(refbase "$M" chrM 16500); m8000=$(refbase "$M" chrM 8000)
    SPM="SNP chrM 100 $(altof $m100)\nSNP chrM 16500 $(altof $m16500)\nSNP chrM 8000 $(altof $m8000)\nDEL chrM 12000 2\nINS chrM 6000 CC"
    run_case circular_linear_unrotated "$M" "$SPM" --circular
    RECON=0 run_case circular_rotation "$M" "$SPM\nROTATE chrM 5000|$SPM\nROTATE chrM 16000\nRC chrM|$SPM" --circular
    # 原点两侧 20 bp 内的 indel：查询序列从原点起止，原点同时位于查询两端
    m2=$(refbase "$M" chrM 2)
    SPO="SNP chrM 2 $(altof $m2)\nINS chrM 7 GG\nDEL chrM 14 3\nDEL chrM 16555 3\nINS chrM 16566 TT"
    EQUIV=1 run_case circular_origin_indels "$M" "$SPO|INS chrM 3 A\nDEL chrM 16565 4|DEL chrM 1 2|INS chrM 16569 CA" --circular
    g=$(zcat "$WORK/circular_rotation/out.vcf.gz" | awk '!/^#/ && ($10!=$12 || $11!=$12)' | wc -l)
    [[ $g == 0 ]] && record circular_rotation_consistent PASS "rotated == unrotated genotypes" || record circular_rotation_consistent FAIL "$g records differ"
    # 线性模式下旋转样本：允许原点附近缺失，但不允许错误判定
    MAXFM=400 RECON=0 run_case linear_mode_rotated_sample "$M" "$SPM\nROTATE chrM 5000"
else
    record circular_rotation SKIP "chrM.fasta not found"
fi

echo "== randomized tests"
RS_DIR=$WORK/random; mkdir -p "$RS_DIR"
"$SIM" ref --len 400000,150000,50000 --seed 7 --out "$RS_DIR/ref.fa"
"$SIM" random --ref "$RS_DIR/ref.fa" --n 40 --seed 8 --outdir "$RS_DIR/sim" --shared-sites 60
"$F2V" -r "$RS_DIR/ref.fa" -l "$RS_DIR/sim/samples.list" -o "$RS_DIR/t1.vcf.gz" -t 1 --no-progress 2> "$RS_DIR/t1.log"
"$F2V" -r "$RS_DIR/ref.fa" -l "$RS_DIR/sim/samples.list" -o "$RS_DIR/t8.vcf.gz" -t 8 --log-dir "$RS_DIR/log" --no-progress 2> "$RS_DIR/t8.log"
"$VAL" --vcf "$RS_DIR/t8.vcf.gz" --ref "$RS_DIR/ref.fa" --list "$RS_DIR/sim/samples.list" --truth "$RS_DIR/sim/truth.tsv" \
    --strict 1 --report "$RS_DIR/random_metrics.tsv" > /dev/null 2> "$RS_DIR/val.err"
rc=$?
record random_all_sites $([[ $rc == 0 ]] && echo PASS || echo FAIL) "$(awk -F'\t' '$1~/precision|recall|^wrong|false_ref|false_missing|concordance|retention/{printf "%s=%s ",$1,$2}' "$RS_DIR/random_metrics.tsv")"
if cmp -s <(zcat "$RS_DIR/t1.vcf.gz" | grep -v '^##fasta2vcfCommand') <(zcat "$RS_DIR/t8.vcf.gz" | grep -v '^##fasta2vcfCommand'); then
    record threads_1_vs_8_identical PASS "byte-identical records"
else record threads_1_vs_8_identical FAIL "outputs differ"; fi
for mode in snp-all-sites variants-only; do
    "$F2V" -r "$RS_DIR/ref.fa" -l "$RS_DIR/sim/samples.list" -o "$RS_DIR/$mode.bcf" -m $mode -t 8 --no-progress 2> /dev/null
    "$VAL" --vcf "$RS_DIR/$mode.bcf" --ref "$RS_DIR/ref.fa" --list "$RS_DIR/sim/samples.list" --truth "$RS_DIR/sim/truth.tsv" \
        --mode $mode --strict 1 --report "$RS_DIR/$mode.tsv" > /dev/null 2> "$RS_DIR/$mode.err"
    rc=$?; [[ -f $RS_DIR/$mode.bcf.csi ]] || rc=9
    record "random_${mode}_bcf_csi" $([[ $rc == 0 ]] && echo PASS || echo FAIL) "$(awk -F'\t' '$1~/precision|recall|^wrong|spec_errors|index_ok/{printf "%s=%s ",$1,$2}' "$RS_DIR/$mode.tsv")"
done
# 标准输出
"$F2V" -r "$RS_DIR/ref.fa" -l "$RS_DIR/sim/samples.list" -t 4 --no-progress 2> /dev/null | gzip -c > "$RS_DIR/stdout.vcf.gz"
cmp -s <(zcat "$RS_DIR/stdout.vcf.gz" | grep -v '^##fasta2vcfCommand') <(zcat "$RS_DIR/t8.vcf.gz" | grep -v '^##fasta2vcfCommand') \
    && record stdout_output PASS "" || record stdout_output FAIL "stdout VCF differs"

echo "== resume and cache invalidation"
d=$WORK/resume; mkdir -p "$d"; L=$RS_DIR/sim/samples.list
cp "$RS_DIR"/sim/samples/*.fa "$d/" ; sed "s#$RS_DIR/sim/samples#$d#" "$L" > "$d/list"
head -n 15 "$d/list" > "$d/half.list"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/half.list" -o "$d/half.vcf.gz" --resume --cache-dir "$d/cache" -t 8 --no-progress 2> "$d/r0.log"
# 中断：运行中发送 SIGKILL，模拟异常退出
timeout -s KILL 0.4 "$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/out.vcf.gz" --resume --cache-dir "$d/cache" -t 2 --no-progress 2> "$d/r1.log"
leftover=$(ls "$d" | grep -c '\.tmp\.' || true)
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/out.vcf.gz" --resume --cache-dir "$d/cache" -t 8 --no-progress 2> "$d/r2.log"
reused=$(sed -n 's/.*resume: \([0-9]*\)\/.*/\1/p' "$d/r2.log")
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/fresh.vcf.gz" -t 8 --no-progress 2> /dev/null
same=$(cmp -s <(zcat "$d/out.vcf.gz" | grep -v '^##fasta2vcf') <(zcat "$d/fresh.vcf.gz" | grep -v '^##fasta2vcf') && echo yes || echo no)
[[ $same == yes && ${reused:-0} -ge 15 ]] && record resume_after_interrupt PASS "reused=$reused, output identical to fresh run, partial tmp files before rerun=$leftover" \
    || record resume_after_interrupt FAIL "reused=$reused same=$same"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/out.vcf.gz" --resume --cache-dir "$d/cache" -t 8 --no-progress 2> "$d/r3.log"
grep -q "up to date" "$d/r3.log" && record resume_complete_skip PASS "unchanged run skipped" || record resume_complete_skip FAIL ""
# 修改一个输入：只重算该样本，且结果更新
first=$(head -1 "$d/list")
awk 'NR==2{ $0 = (substr($0,1,10)=="AAAAAAAAAA" ? "CCCCCCCCCC" : "AAAAAAAAAA") substr($0,11) } {print}' "$first" > "$first.new" && mv "$first.new" "$first"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/out.vcf.gz" --resume --cache-dir "$d/cache" -t 8 --no-progress 2> "$d/r4.log"
reused=$(sed -n 's/.*resume: \([0-9]*\)\/.*/\1/p' "$d/r4.log"); n=$(wc -l < "$d/list")
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/fresh2.vcf.gz" -t 8 --no-progress 2> /dev/null
same=$(cmp -s <(zcat "$d/out.vcf.gz" | grep -v '^##fasta2vcf') <(zcat "$d/fresh2.vcf.gz" | grep -v '^##fasta2vcf') && echo yes || echo no)
[[ $reused == $((n-1)) && $same == yes ]] && record resume_input_changed PASS "reused=$reused/$n, stale cache not used" || record resume_input_changed FAIL "reused=$reused same=$same"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/out.vcf.gz" --resume --cache-dir "$d/cache" -t 8 -q 30 --no-progress 2> "$d/r5.log"
reused=$(sed -n 's/.*resume: \([0-9]*\)\/.*/\1/p' "$d/r5.log")
[[ $reused == 0 ]] && record resume_params_changed PASS "all samples recomputed after --min-mapq change" || record resume_params_changed FAIL "reused=$reused"
# 失败样本不得被静默忽略
echo "$d/does_not_exist.fa" >> "$d/list"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/fail.vcf.gz" --log-dir "$d/log" -t 4 --no-progress 2> "$d/r6.log"; rc=$?
[[ $rc == 2 && ! -f $d/fail.vcf.gz ]] && grep -q does_not_exist "$d/log/fail.log" && record failed_sample_reported PASS "exit 2, no output, listed in fail.log" || record failed_sample_reported FAIL "rc=$rc"
"$F2V" -r "$RS_DIR/ref.fa" -l "$d/list" -o "$d/fail.vcf.gz" --allow-failed -t 4 --no-progress 2> "$d/r7.log"; rc=$?
ns=$(zcat "$d/fail.vcf.gz" | awk '/^#CHROM/{print NF-9; exit}')
[[ $rc == 0 && $ns == $(( $(wc -l < "$d/list") - 1 )) ]] && record allow_failed_excludes PASS "samples=$ns" || record allow_failed_excludes FAIL "rc=$rc samples=$ns"

source "$ROOT/tests/gvcf_tests.sh"
source "$ROOT/tests/schmutzi_tests.sh"

if command -v bcftools > /dev/null; then
    echo "== independent check with bcftools"
    if bcftools view -H "$RS_DIR/t8.vcf.gz" 2>/dev/null | wc -l | grep -q . && bcftools index -n "$RS_DIR/t8.vcf.gz" > /dev/null 2>&1 \
        && [[ $(bcftools query -f '%POS\n' "$RS_DIR/t8.vcf.gz" | wc -l) == $(zcat "$RS_DIR/t8.vcf.gz" | grep -vc '^#') ]] \
        && bcftools norm -c e -f "$RS_DIR/ref.fa" "$RS_DIR/t8.vcf.gz" -Ou -o /dev/null 2> "$RS_DIR/norm.err"; then
        record bcftools_independent PASS "bcftools view/index/norm -c e accept output"
    else record bcftools_independent FAIL "$(head -2 "$RS_DIR/norm.err")"; fi
fi

echo
echo "passed: $PASS  failed: $FAIL   (report: $REPORT)"
[[ $FAIL == 0 ]]
