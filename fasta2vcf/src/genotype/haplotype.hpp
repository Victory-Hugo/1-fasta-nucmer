// 单倍体基因型重建：碱基级比对 → 规范化差异 → 多比对冲突解析 → 稀疏判定结果。
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "genotype/calls.hpp"
#include "io/fasta.hpp"

namespace f2v {

// 一条已定向的碱基级比对（与参考正链同向）。坐标属于比对所用的索引序列：
// rotated=false 时为原参考坐标；rotated=true 时为环状 contig 旋转副本的坐标，
// 旋转副本位置 j 对应原坐标 (j + rot_shift) mod L。
struct RawAlignment {
    int rid = -1;
    bool rotated = false;
    uint32_t rs = 0, re = 0;          // 比对参考区间 [rs, re)
    std::string qseq;                 // 比对覆盖的查询序列（反向比对已反向互补，非 ACGT 已为 N）
    std::vector<uint32_t> cigar;      // minimap2 编码：len<<4 | op，仅 M/I/D/=/X
    // 比对两端之外未比对的查询序列（同样已定向），用于参考末端无空位补救
    uint32_t qpre_len = 0, qsuf_len = 0;
    std::string qpre_tail, qsuf_head; // 各自最多保留 end_rescue 个碱基
    int mapq = 0;
    bool primary = true;
};

struct GenotypeParams {
    int min_mapq = 20;
    double min_identity = 0.90;
    int min_aln_len = 0;
    int end_rescue = 25;
};

uint32_t rot_shift(uint32_t len);   // 环状 contig 旋转副本的偏移：L/2

// 将一个样本的全部比对重建为单倍体判定结果（写入 sc.contigs 与统计量）。
void build_sample_calls(const Reference& ref, const std::vector<RawAlignment>& alns, const GenotypeParams& gp,
                        SampleCalls& sc);

}  // namespace f2v
