// 群体基因型构建：按参考坐标分块解码各样本稀疏判定结果，逐位点生成记录并按序写出。
// 不在内存中保存完整的样本 × 位点矩阵；工作单元大小与在途数量受内存预算约束。
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "genotype/calls.hpp"
#include "io/fasta.hpp"
#include "utils/config.hpp"
#include "utils/thread_pool.hpp"
#include "variant/vcf_writer.hpp"

namespace f2v {

// 一个样本的判定结果来源：内存中的编码字节流，或缓存文件中的一段。
struct SampleSource {
    const uint8_t* mem = nullptr;   // 非空表示在内存中
    size_t mem_len = 0;
    std::string file;               // 否则从缓存文件读取
    uint64_t file_offset = 0, file_len = 0;
};

struct CohortStats {
    uint64_t records = 0;
    uint64_t positions = 0;
    double seconds = 0;
    double decode_seconds = 0;
};

void build_cohort(const Reference& ref, const std::vector<SampleSource>& samples, const Options& opt, VcfWriter& w,
                  ThreadPool& pool, CohortStats& st);

}  // namespace f2v
