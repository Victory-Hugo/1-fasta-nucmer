// HTSlib 原生 API 输出 VCF / BGZF VCF / BCF，写出时同步建立 TBI/CSI 索引。
#pragma once

#include <string>
#include <vector>

#include "htslib/vcf.h"
#include "io/fasta.hpp"
#include "utils/config.hpp"

namespace f2v {

class VcfWriter {
public:
    // path 为 "-" 时写标准输出；否则写入 path 的临时文件，commit() 时原子改名。
    VcfWriter(const Options& opt, const Reference& ref, const std::vector<std::string>& samples, int hts_threads);
    ~VcfWriter();
    VcfWriter(const VcfWriter&) = delete;
    VcfWriter& operator=(const VcfWriter&) = delete;

    bcf_hdr_t* hdr() { return hdr_; }
    void write(bcf1_t* rec);
    void commit();          // 写索引、关闭并改名为最终文件
    uint64_t records() const { return n_rec_; }

    // 预先解析的头部 ID，避免逐记录查表
    int id_pass = -1;

private:
    void abort_files();
    std::string final_path_, tmp_path_, final_idx_, tmp_idx_;
    htsFile* fp_ = nullptr;
    bcf_hdr_t* hdr_ = nullptr;
    bool index_ = false, committed_ = false;
    uint64_t n_rec_ = 0;
};

}  // namespace f2v
