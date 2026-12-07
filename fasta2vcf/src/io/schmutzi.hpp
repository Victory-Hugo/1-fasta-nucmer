// schmutzi endoCaller 日志（<sample>.endo.log，单倍体 mtDNA 判定）→ 单倍体稀疏判定结果。
//
// 日志为制表符分隔：pos refBase base qual avgmapq cov supp ...；pos 为 1-based 参考坐标，
// "Ni" 行为锚定在 N 之后的插入候选。日志不含染色体名，参考必须只有一条 contig。
//
// 位点状态：
//   被屏蔽、qual < min_qual（含 NaN）、cov < min_cov、base 非 ACGT/D、参考非 ACGT → 缺失；
//   base = 参考 → 参考；base ≠ 参考 → SNP；base = D → 删除（连续 D 合并为一个左锚定删除）。
//   删除的锚点（前一位）必须可靠判定且未被其它 indel 占用，删除段后紧邻参考非 ACGT（如 rCRS 3107）
//   视为参考占位造成的假象；不满足时整段缺失。
//   插入：同一锚点多条候选按 insertion_policy 处理（skip 不判定、best 取 qual 最高且唯一者、
//   concat 按出现顺序拼接）。未通过 qual/cov、含非 ACGT 或无法判定的插入不写成“无插入”，
//   而是标记该锚点之后的连接未知：其它样本在此有 indel 时该样本记为缺失。
//   日志中没有的位点 → 缺失。
// 在参考序列允许时，indel 左移到最左等价位置（与 VCF 规范化一致），使不同样本的同一 indel 合并为同一记录。
#pragma once

#include <string>

#include "genotype/calls.hpp"
#include "io/fasta.hpp"

namespace f2v {

enum class InsertionPolicy { kSkip, kBest, kConcat };

struct SchmutziParams {
    double min_qual = 0;          // qual 下限（含）；NaN 不通过
    int min_cov = 1;              // cov 下限（含）
    std::string mask;             // 屏蔽区间（1-based，闭区间），如 "3106-3107,303-315"
    InsertionPolicy insertion = InsertionPolicy::kSkip;
};

// 解析 "a-b,c" 形式的屏蔽区间为 0-based 半开区间；格式错误时抛出异常。
std::vector<Interval> parse_mask(const std::string& spec);

// 解析整个日志，填充 sc（contigs 与 ref 一一对应）与统计量。
void schmutzi_to_calls(const Reference& ref, const std::string& path, const SchmutziParams& sp, SampleCalls& sc);

}  // namespace f2v
