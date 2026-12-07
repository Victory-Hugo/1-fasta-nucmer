// Minimap2 原生 C API 封装：参考索引只构建一次，多线程共享只读索引，
// 每个工作线程持有独立的 mm_tbuf_t。
#pragma once

#include <string>
#include <vector>

#include "genotype/haplotype.hpp"
#include "io/fasta.hpp"

struct mm_tbuf_s;

namespace f2v {

struct AlignerParams {
    std::string preset = "asm5";
    int k = 0, w = 0;          // 0：沿用预设
    int end_rescue = 25;
};

class Aligner {
public:
    Aligner(const Reference& ref, const AlignerParams& p);
    ~Aligner();
    Aligner(const Aligner&) = delete;
    Aligner& operator=(const Aligner&) = delete;

    struct ThreadBuf {
        mm_tbuf_s* a = nullptr;
        mm_tbuf_s* b = nullptr;
        ThreadBuf();
        ~ThreadBuf();
        ThreadBuf(const ThreadBuf&) = delete;
        ThreadBuf& operator=(const ThreadBuf&) = delete;
    };

    // 比对一条查询序列（大写，非 ACGT 已为 N），追加全部比对结果。
    void map(const std::string& seq, const std::string& name, ThreadBuf& tb, std::vector<RawAlignment>& out) const;

    uint64_t params_fingerprint() const { return params_fp_; }
    double index_seconds() const { return index_sec_; }

private:
    void collect(const void* idx, bool rotated, const std::string& seq, const std::string& name, mm_tbuf_s* tb,
                 const void* mopt, std::vector<RawAlignment>& out) const;

    const Reference& ref_;
    AlignerParams p_;
    void* idx_a_ = nullptr;      // 原参考
    void* idx_b_ = nullptr;      // 环状 contig 的旋转副本（无环状 contig 时为空）
    std::vector<int> b_rid_;      // 旋转索引序列号 → 参考 contig 序号
    std::vector<std::string> b_seq_;
    void* mopt_a_ = nullptr;
    void* mopt_b_ = nullptr;
    uint64_t params_fp_ = 0;
    double index_sec_ = 0;
};

}  // namespace f2v
