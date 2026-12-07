# gVCF 输入测试（由 run_tests.sh source；使用其 record / WORK / BUILD / VAL 变量）
#
# 手工构造两个单倍体 gVCF（坐标 1-based），逐位点核对样本 sA 的期望等位基因：
#   1-10   参考块 MIN_DP=5               → 参考
#   11     SNP，AD 0,10                  → ALT
#   20     删除 REF=r20r21r22 ALT=r20    → 锚定 indel；21、22 为 '*'
#   21     '*' 记录（与上游删除相容）      → 仍为 '*'
#   30     插入 ALT=r30GG，AD 1,20        → 插入
#   40     SNP 但 AD 5,10（ref/alt=0.5）  → 缺失
#   41-49  参考块 MIN_DP=0               → 缺失
#   50     GT=.                          → 缺失
#   51     GT=1/2                        → 缺失
#   52     FILTER=LowQual                → 缺失
#   53     DP=1                          → 缺失
#   54     GT=0 的变异记录                → 参考
#   55     多等位基因 GT=3，REF=r55r56，第 3 个 ALT 为 r55+B → 55 参考、56 为 B（MNP 拆分为 SNP）
#   61-80  无记录                         → 缺失
#   81-100 参考块                         → 参考
# 样本 sB：1-100 全部为参考块。染色体名使用 chrT1（参考为 T1，验证 chr 前缀兼容）。

G2V=$BUILD/gvcf2vcf
echo "== gVCF input"
GD=$WORK/gvcf
rm -rf "$GD"; mkdir -p "$GD/in"
GREF=ACGTTGCAAGCTTCGATCGGATCCATGCAGTCAGTACGATCGTAGCTAGCTTACGGATCGATCAGCTAGCATCGATCGACTAGCTAGCATGCATCGATTGCA
printf '>T1\n%s\n' "$GREF" > "$GD/ref.fa"
r() { echo "${GREF:$(( $1 - 1 )):${2:-1}}"; }
alt1() { case $1 in A) echo C;; C) echo G;; G) echo T;; *) echo A;; esac; }
hdr() {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chrT1,length=%d>\n' "${#GREF}"
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$1"
}
blk() { printf 'chrT1\t%d\t.\t%s\t<NON_REF>\t.\t.\tEND=%d\tGT:DP:GQ:MIN_DP:PL\t0:%d:30:%d:0,30\n' "$1" "$(r $1)" "$2" "$3" "$3"; }
var() {  # pos ref alts filter gt ad dp
    printf 'chrT1\t%d\t.\t%s\t%s,<NON_REF>\t100\t%s\t.\tGT:AD:DP:GQ:PL\t%s:%s:%s:60:0,60\n' "$1" "$2" "$3" "$4" "$5" "$6" "$7"
}
B11=$(alt1 "$(r 11)"); B40=$(alt1 "$(r 40)"); B56=$(alt1 "$(r 56)")
{
    hdr sA
    blk 1 10 5
    var 11 "$(r 11)" "$B11" . 1 0,10,0 10
    blk 12 19 5
    var 20 "$(r 20 3)" "$(r 20)" . 1 0,8,0 8
    var 21 "$(r 21)" "*" . 1 0,8,0 8
    blk 21 22 5
    blk 23 29 5
    var 30 "$(r 30)" "$(r 30)GG" . 1 1,20,0 21
    blk 31 39 3
    var 40 "$(r 40)" "$B40" . 1 5,10,0 15
    blk 41 49 0
    var 50 "$(r 50)" "$(alt1 "$(r 50)")" . . 0,9,0 9
    var 51 "$(r 51)" "$(alt1 "$(r 51)"),$(alt1 "$(alt1 "$(r 51)")")" . 1/2 0,5,5,0 10
    var 52 "$(r 52)" "$(alt1 "$(r 52)")" LowQual 1 0,9,0 9
    var 53 "$(r 53)" "$(alt1 "$(r 53)")" . 1 0,1,0 1
    var 54 "$(r 54)" "$(alt1 "$(r 54)")" . 0 9,0,0 9
    var 55 "$(r 55 2)" "$(r 55),$(r 55 2)$(r 55),$(r 55)$B56" . 3 0,0,0,9,0 9
    blk 57 60 5
    blk 81 100 5
} > "$GD/in/a.g.vcf"
{ hdr sB; blk 1 100 5; } > "$GD/in/b.g.vcf"

"$G2V" -r "$GD/ref.fa" -l "$GD/in" -o "$GD/all.vcf.gz" --log-dir "$GD/log" --no-progress -v 1 2> "$GD/run.log"; rc=$?
# 样本 sA 每个位点的等位基因（. 表示缺失）
allele_of() {
    zcat "$1" | awk -F'\t' -v S="$2" '/^#CHROM/{for(i=10;i<=NF;i++) if($i==S) c=i} !/^#/{
        g=$c; if(g==".") a="."; else { n=split($5,al,","); a=(g==0?$4:al[g]) } print $2"\t"a"\t"$4}'
}
allele_of "$GD/all.vcf.gz" sA > "$GD/sA.tsv"
allele_of "$GD/all.vcf.gz" sB > "$GD/sB.tsv"
exp=(
    "1 $(r 1)" "11 $B11" "20 $(r 20)" "21 *" "22 *" "30 $(r 30)GG" "40 ." "45 ." "50 ." "51 ." "52 ." "53 ."
    "54 $(r 54)" "55 $(r 55)" "56 $B56" "61 ." "70 ." "80 ." "81 $(r 81)" "100 $(r 100)" "101 ." "${#GREF} ."
)
bad=""
for e in "${exp[@]}"; do
    p=${e%% *}; want=${e#* }
    got=$(awk -F'\t' -v p="$p" '$1==p{print $2}' "$GD/sA.tsv")
    [[ "$got" == "$want" ]] || bad+=" pos$p:got=${got:-<none>},want=$want"
done
[[ $rc == 0 && -z $bad ]] && record gvcf_site_semantics PASS "22 positions checked (SNP, indel, '*', filters, gaps, multi-allelic, MNP)" \
    || record gvcf_site_semantics FAIL "rc=$rc$bad"
# 样本 sB 在删除位点为参考（完整 REF），在 '*' 位点为参考碱基
gb20=$(awk -F'\t' '$1==20{print $2"|"$3}' "$GD/sB.tsv"); gb21=$(awk -F'\t' '$1==21{print $2}' "$GD/sB.tsv")
[[ $gb20 == "$(r 20 3)|$(r 20 3)" && $gb21 == "$(r 21)" ]] && record gvcf_ref_sample_in_indel_records PASS "" \
    || record gvcf_ref_sample_in_indel_records FAIL "pos20=$gb20 pos21=$gb21"
# 样本名取自 gVCF 头部，chrT1 对应参考 T1，状态日志列出过滤计数
names=$(zcat "$GD/all.vcf.gz" | awk '/^#CHROM/{print $10","$11}')
filt=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} $1=="sA"{print $h["variant_filtered"]}' "$GD/log/sample_status.tsv")
[[ $names == "sA,sB" && $filt == 5 ]] && record gvcf_header_names_and_stats PASS "names=$names filtered=$filt" \
    || record gvcf_header_names_and_stats FAIL "names=$names filtered=$filt"
"$VAL" --vcf "$GD/all.vcf.gz" --ref "$GD/ref.fa" > "$GD/v.tsv" 2>&1
grep -q "^spec_errors	0" "$GD/v.tsv" && record gvcf_vcf_spec PASS "" || record gvcf_vcf_spec FAIL "$(grep -m3 SPEC "$GD/v.tsv")"

# informative-sites：省略的位点必须在 all-sites 中全部为参考
"$G2V" -r "$GD/ref.fa" -l "$GD/in" -o "$GD/inf.vcf.gz" -m informative-sites --no-progress -v 1 2>> "$GD/run.log"
inf_pos=$(zcat "$GD/inf.vcf.gz" | grep -v '^#' | cut -f2 | sort -n | tr '\n' ' ')
want_pos=$(zcat "$GD/all.vcf.gz" | awk -F'\t' '!/^#/{x=0; for(i=10;i<=NF;i++) if($i!="0") x=1; if(x) print $2}' | sort -n | tr '\n' ' ')
grep -q '##absentSites=<Model=hom_ref' <(zcat "$GD/inf.vcf.gz") && [[ "$inf_pos" == "$want_pos" ]] \
    && record gvcf_informative_sites PASS "$(echo $inf_pos | wc -w) records; absent = all-reference" \
    || record gvcf_informative_sites FAIL "positions differ"

# 列表中显式样本名优先；缺失文件 → 退出码 2 且记入 fail.log
printf 'X1\t%s\nX2\t%s\n' "$GD/in/a.g.vcf" "$GD/in/b.g.vcf" > "$GD/named.list"
"$G2V" -r "$GD/ref.fa" -l "$GD/named.list" -o "$GD/named.vcf.gz" --no-progress -v 1 2>> "$GD/run.log"
[[ $(zcat "$GD/named.vcf.gz" | awk '/^#CHROM/{print $10","$11}') == "X1,X2" ]] && record gvcf_explicit_names PASS "" \
    || record gvcf_explicit_names FAIL ""
printf '%s\n%s\n' "$GD/in/a.g.vcf" "$GD/in/missing.g.vcf" > "$GD/miss.list"
"$G2V" -r "$GD/ref.fa" -l "$GD/miss.list" -o "$GD/miss.vcf.gz" --log-dir "$GD/mlog" --no-progress -v 0 2>/dev/null; rc=$?
[[ $rc == 2 && ! -f $GD/miss.vcf.gz ]] && grep -q missing "$GD/mlog/fail.log" && record gvcf_missing_file PASS "exit 2, fail.log" \
    || record gvcf_missing_file FAIL "rc=$rc"

# 线程数无关、续跑跳过
"$G2V" -r "$GD/ref.fa" -l "$GD/in" -o "$GD/t1.vcf.gz" -t 1 --no-progress -v 1 2>> "$GD/run.log"
"$G2V" -r "$GD/ref.fa" -l "$GD/in" -o "$GD/t8.vcf.gz" -t 8 --resume --no-progress -v 1 2>> "$GD/run.log"
"$G2V" -r "$GD/ref.fa" -l "$GD/in" -o "$GD/t8.vcf.gz" -t 8 --resume --no-progress 2> "$GD/r2.log"
cmp -s <(zcat "$GD/t1.vcf.gz" | grep -v '^##fasta2vcfCommand') <(zcat "$GD/t8.vcf.gz" | grep -v '^##fasta2vcfCommand') \
    && grep -q "up to date" "$GD/r2.log" && record gvcf_threads_and_resume PASS "" || record gvcf_threads_and_resume FAIL ""
