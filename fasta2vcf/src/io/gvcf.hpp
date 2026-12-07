// 单样本 gVCF（GATK HaplotypeCaller -ERC GVCF，单倍体或二倍体 GT）→ 单倍体稀疏判定结果。
//
// 位点状态：
//   参考块（ALT 仅 <NON_REF> / <*>）：MIN_DP（无则 DP）≥ min_dp 且 GQ ≥ min_gq 时判为参考，否则缺失。
//   变异记录：GT 指向唯一的真实 ALT 且通过过滤（FILTER 为 PASS/.、DP ≥ min_variant_dp、
//            AD 中 ref/alt ≤ max_ref_alt_ratio、GQ ≥ min_gq、等位基因仅含 ACGT）时判为该 ALT；
//            GT 全为 0 时判为参考；其余（GT 缺失、多个不同 ALT、指向 <NON_REF> 或 '*'、未通过过滤）
//            整个 REF 区间判为缺失。
//   gVCF 中没有记录的位点、参考为非 ACGT 的位点：缺失。
// 变异按 VCF 规则拆分为 SNP（等长等位基因逐位比较）或锚定 indel（删除覆盖的位点记为 '*'），
// 与 FASTA 输入共用同一套群体记录构建逻辑。
#pragma once

#include <string>

#include "genotype/calls.hpp"
#include "io/fasta.hpp"

namespace f2v {

struct GvcfParams {
    int min_dp = 1;                    // 参考块最小深度（MIN_DP，缺省时用 DP）
    int min_variant_dp = 2;            // 变异记录最小深度（FORMAT DP）
    double max_ref_alt_ratio = 0.15;   // AD 中 ref / alt 读数比上限（单倍体纯合性检验）
    int min_gq = 0;                    // 最小 GQ
};

// 读取 gVCF 头部 #CHROM 行中的样本名；无样本列时返回空串。
std::string gvcf_sample_name(const std::string& path);

// 解析整个 gVCF，填充 sc（contigs 与 ref 一一对应）与统计量。
void gvcf_to_calls(const Reference& ref, const std::string& path, const GvcfParams& gp, SampleCalls& sc);

}  // namespace f2v
