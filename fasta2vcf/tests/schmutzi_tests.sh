# schmutzi endoCaller 日志输入测试（由 run_tests.sh source；使用其 record / WORK / BUILD / VAL 变量）
#
# 参考 59 bp（第 26 位为 N）。样本 sA 的日志（坐标 1-based）：
#   5      SNV                                  → ALT
#   12     D（TTTTT 同聚物末位）                 → 左移为 7 锚定删除 8：REF=GT ALT=G，8 为 '*'
#   20i    单条插入 A                            → 插入
#   29     SNV 且 30-31 为 D                      → 锚点 SNV 并入删除：REF=r29r30r31 ALT=alt29
#   25     D，其后 26 为参考 N                    → 缺失
#   40     cov=0；41 qual=-nan；45 base=N          → 缺失
#   50i    两条候选（skip）                        → 连接未知：sB 在此有插入时 sA 缺失
#   55-56  --mask 55-56                          → 缺失
#   59     日志中没有（最后一位）                              → 缺失
# 样本 sB：全部参考，50i 单条插入 G。样本 sC：refBase 与参考不符 → 失败。

S2V=$BUILD/schmutzi2vcf
echo "== schmutzi log input"
SD=$WORK/schmutzi
rm -rf "$SD"; mkdir -p "$SD/in"
SREF=ACGTACGTTTTTGCATGCATCCAGTNACGATCGATTGACCAGTGCATGCAAGCTTACGA
printf '>chrM\n%s\n' "$SREF" > "$SD/ref.fa"
sr() { echo "${SREF:$(( $1 - 1 )):${2:-1}}"; }
salt() { case $1 in A) echo C;; C) echo G;; G) echo T;; *) echo A;; esac; }
slog() {  # 输出日志：$1=样本类型
    printf 'pos\trefBase\tbase\tqual\tavgmapq\tcov\tsupp\tpa\tpc\tpg\tpt\n'
    for ((p = 1; p <= ${#SREF}; p++)); do
        local rb b q=60 c=20
        rb=$(sr $p); b=$rb
        [[ $rb == N ]] && b=A
        [[ $1 == A && $p == "${#SREF}" ]] && continue
        if [[ $1 == A ]]; then
            case $p in
                5|29) b=$(salt "$rb") ;;
                12|25|30|31) b=D ;;
                40) c=0 ;;
                41) q=-nan ;;
                45) b=N ;;
            esac
        fi
        [[ $1 == C && $p == 10 ]] && rb=$(salt "$rb")
        printf '%d\t%s\t%s\t%s\t37\t%d\t%d\t0\t0\t0\t0\n' "$p" "$rb" "$b" "$q" "$c" "$c"
        if [[ $1 == A && $p == 20 ]]; then printf '20i\t-\tA\t90\t37\t20\t18\t0\t0\t0\t0\n'; fi
        if [[ $1 == A && $p == 50 ]]; then printf '50i\t-\tA\t40\t37\t20\t9\t0\t0\t0\t0\n50i\t-\tC\t40\t37\t20\t9\t0\t0\t0\t0\n'; fi
        if [[ $1 == B && $p == 50 ]]; then printf '50i\t-\tG\t90\t37\t20\t18\t0\t0\t0\t0\n'; fi
    done
}
slog A > "$SD/in/a.endo.log"
slog B | gzip > "$SD/in/b.endo.log.gz"
slog C > "$SD/c.endo.log"
# 列表使用旧流程的 "路径<TAB>样本名" 顺序
printf '%s\tsA\n%s\tsB\n' "$SD/in/a.endo.log" "$SD/in/b.endo.log.gz" > "$SD/path.tsv"

"$S2V" -r "$SD/ref.fa" -l "$SD/path.tsv" -o "$SD/all.vcf.gz" --mask 55-56 --log-dir "$SD/log" --no-progress -v 1 \
    2> "$SD/run.log"; rc=$?
sallele() {
    zcat "$1" | awk -F'\t' -v S="$2" '/^#CHROM/{for(i=10;i<=NF;i++) if($i==S) c=i} !/^#/{
        split($c,g,"/"); if(g[1]==".") a="."; else { split($5,al,","); a=(g[1]==0?$4:al[g[1]]) } print $2"\t"a"\t"$4}'
}
sallele "$SD/all.vcf.gz" sA > "$SD/sA.tsv"
sallele "$SD/all.vcf.gz" sB > "$SD/sB.tsv"
exp=(
    "1 $(sr 1)" "5 $(salt "$(sr 5)")" "7 $(sr 7)" "8 *" "12 $(sr 12)" "20 $(sr 20)A"
    "29 $(salt "$(sr 29)")" "30 *" "31 *" "25 ." "26 ." "40 ." "41 ." "45 ." "50 ." "55 ." "56 ." "${#SREF} ."
)
bad=""
for e in "${exp[@]}"; do
    p=${e%% *}; want=${e#* }
    got=$(awk -F'\t' -v p="$p" '$1==p{print $2}' "$SD/sA.tsv")
    [[ "$got" == "$want" ]] || bad+=" pos$p:got=${got:-<none>},want=$want"
done
r7=$(awk -F'\t' '$1==7{print $3}' "$SD/sA.tsv"); r29=$(awk -F'\t' '$1==29{print $3}' "$SD/sA.tsv")
[[ $r7 == "$(sr 7 2)" ]] || bad+=" ref7=$r7"
[[ $r29 == "$(sr 29 3)" ]] || bad+=" ref29=$r29"
[[ $rc == 0 && -z $bad ]] && record schmutzi_site_semantics PASS "18 positions (SNV, left-shifted deletion, SNV-anchored deletion, insertion, ref-N neighbour, filters, mask, gaps)" \
    || record schmutzi_site_semantics FAIL "rc=$rc$bad"
b50=$(awk -F'\t' '$1==50{print $2}' "$SD/sB.tsv"); b7=$(awk -F'\t' '$1==7{print $2}' "$SD/sB.tsv")
[[ $b50 == "$(sr 50)G" && $b7 == "$(sr 7 2)" ]] && record schmutzi_other_sample_alleles PASS "" \
    || record schmutzi_other_sample_alleles FAIL "pos50=$b50 pos7=$b7"
undec=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $1=="sA"{print $h["insertions_undecided"]"/"$h["masked_sites"]}' "$SD/log/sample_status.tsv")
[[ $undec == "1/2" ]] && record schmutzi_status_log PASS "insertions_undecided=1 masked=2" || record schmutzi_status_log FAIL "$undec"
"$VAL" --vcf "$SD/all.vcf.gz" --ref "$SD/ref.fa" > "$SD/v.tsv" 2>&1
grep -q "^spec_errors	0" "$SD/v.tsv" && record schmutzi_vcf_spec PASS "" || record schmutzi_vcf_spec FAIL "$(grep -m3 SPEC "$SD/v.tsv")"

# --ploidy 2：0/0、1/1、./.，AN 为等位基因数
"$S2V" -r "$SD/ref.fa" -l "$SD/path.tsv" -o "$SD/p2.vcf.gz" --mask 55-56 --ploidy 2 --no-progress -v 1 2>> "$SD/run.log"
p2=$(zcat "$SD/p2.vcf.gz" | awk -F'\t' '$2==5{print $10","$11","$8}')
p2m=$(zcat "$SD/p2.vcf.gz" | awk -F'\t' '$2==40{print $10}')
[[ $p2 == 1/1,0/0,AN=4\;AC=2* && $p2m == "./." ]] && record schmutzi_ploidy2 PASS "$p2" || record schmutzi_ploidy2 FAIL "$p2 $p2m"

# refBase 与参考不符 → 样本失败并记入 fail.log
printf '%s\tsA\n%s\tsC\n' "$SD/in/a.endo.log" "$SD/c.endo.log" > "$SD/mis.tsv"
"$S2V" -r "$SD/ref.fa" -l "$SD/mis.tsv" -o "$SD/mis.vcf.gz" --log-dir "$SD/mlog" --no-progress -v 0 2>/dev/null; rc=$?
[[ $rc != 0 ]] && grep -q "refBase differs" "$SD/mlog/fail.log" && record schmutzi_reference_mismatch PASS "rc=$rc" \
    || record schmutzi_reference_mismatch FAIL "rc=$rc"

# 目录输入：样本名取文件名去掉 .endo.log
"$S2V" -r "$SD/ref.fa" -l "$SD/in" -o "$SD/dir.vcf.gz" --no-progress -v 1 2>> "$SD/run.log"
[[ $(zcat "$SD/dir.vcf.gz" | awk '/^#CHROM/{print $10","$11}') == "a,b" ]] && record schmutzi_directory_input PASS "" \
    || record schmutzi_directory_input FAIL ""
