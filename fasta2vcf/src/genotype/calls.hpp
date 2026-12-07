// 单样本单倍体判定结果的稀疏表示与紧凑二进制编码。
//
// 每个参考位点 p 对一个样本只有以下几种状态：
//   * 缺失：不在 called 区间内（未比对、模糊碱基、冲突比对、参考为非 ACGT）。
//   * 可靠判定：在 called 区间内。若无事件，则该位点碱基与参考一致且无紧随其后的 indel；
//     若有事件：
//       SNP      该位点碱基不同于参考；
//       ANCHOR   该位点之后紧接插入或删除：allele 为样本在参考区间 [p, p+span) 上的序列，
//                首碱基即样本在 p 的碱基；flags&kEvUnknown 表示 indel 的范围未被完整观测；
//       DELETED  该位点碱基被上游的删除覆盖（VCF 中记为 '*'）。
//   * jbreak：p 已判定，但 p 与 p+1 之间的连接未被同一条比对连续观测
//     （区间末端、相邻比对拼接处）。此时不能断言 p 之后“没有插入或删除”。
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace f2v {

constexpr uint32_t kBlockSize = 65536;   // 缓存与群体扫描的参考坐标分块大小

struct Interval {
    uint32_t s, e;   // [s, e)
};

enum EventKind : uint8_t { kEvSnp = 1, kEvAnchor = 2, kEvDeleted = 3 };
enum EventFlag : uint8_t { kEvUnknown = 1 };

struct Event {
    uint32_t pos = 0;
    uint8_t kind = 0;
    char base = 0;          // SNP/ANCHOR：样本在 pos 的碱基
    uint8_t flags = 0;
    uint32_t span = 1;      // ANCHOR：allele 覆盖的参考长度
    std::string allele;     // ANCHOR：样本序列
};

struct ContigCalls {
    std::vector<Interval> called;
    std::vector<uint32_t> jbreak;
    std::vector<Event> events;
};

enum class SampleStatus : uint8_t { kOk = 0, kNoAlignment = 1, kFailed = 2 };
const char* status_name(SampleStatus s);

struct SampleStats {
    uint64_t query_contigs = 0, query_bp = 0, query_n_bp = 0;
    uint64_t aln_total = 0, aln_used = 0, aln_low_mapq = 0, aln_low_identity = 0, aln_short = 0;
    uint64_t called_bp = 0, missing_bp = 0, conflict_bp = 0, ambiguous_bp = 0;
    uint64_t n_snp = 0, n_indel = 0, n_deleted_bp = 0;
    // gVCF 输入：记录数、变异记录数、未通过过滤的变异记录数、参考中不存在的染色体上的记录数
    uint64_t gvcf_records = 0, gvcf_variants = 0, gvcf_filtered = 0, gvcf_other_contig = 0;
    // schmutzi 日志：位点行数、插入行数、低置信（含屏蔽）位点数、屏蔽位点数、无法判定的插入锚点数
    uint64_t log_sites = 0, log_insertion_lines = 0, log_lowconf = 0, log_masked = 0, log_ins_uncertain = 0;
    double align_sec = 0, genotype_sec = 0;
};

struct SampleCalls {
    SampleStatus status = SampleStatus::kOk;
    std::string message;
    SampleStats stats;
    std::vector<ContigCalls> contigs;   // 与参考 contig 一一对应
};

// 编码为按 (contig, 分块) 寻址的紧凑字节流；分块内坐标为相对偏移的变长整数。
void encode_calls(const SampleCalls& sc, const std::vector<uint32_t>& contig_len, std::vector<uint8_t>& out);
// 读取编码后数据中某个分块段在 body 中的 [begin, end) 偏移。
struct BlockSpan {
    uint32_t begin = 0, end = 0;
};
BlockSpan block_span(const uint8_t* body, size_t body_len, int contig, uint32_t block);

// 解码后的事件视图（allele 指向原字节流，不复制）。
struct EventView {
    uint32_t pos;
    uint8_t kind, flags;
    char base;
    uint32_t span;
    const char* allele;
    uint32_t allele_len;
};
struct BlockDecoded {
    std::vector<Interval> called;
    std::vector<uint32_t> jbreak;
    std::vector<EventView> events;
    void clear() { called.clear(); jbreak.clear(); events.clear(); }
};
// 解码一个分块段（追加到 out），坐标恢复为 contig 内绝对坐标。
void decode_block(const uint8_t* p, const uint8_t* end, uint32_t block_start, BlockDecoded& out);

// 完整解码（测试与验证用）。
SampleCalls decode_calls(const uint8_t* body, size_t len, const std::vector<uint32_t>& contig_len);

}  // namespace f2v
