// FASTA 读取（普通 / gzip），参考序列与样本序列的内存表示。
#pragma once

#include "utils/config.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace f2v {

struct SeqRecord {
    std::string name;
    std::string seq;
};

// 读取整个 FASTA；to_upper 统一大写；mask_ambiguous 将非 ACGT 碱基改写为 N。
std::vector<SeqRecord> read_fasta(const std::string& path, bool mask_ambiguous);

struct RefContig {
    std::string name;
    std::string seq;       // 大写，保留参考中的 N/IUPAC，以保证 REF 与参考一致
    bool circular = false;
};

struct Reference {
    std::string path;
    std::vector<RefContig> contigs;
    std::unordered_map<std::string, int> by_name;
    uint64_t fingerprint = 0;   // 名称 + 序列 + 环状标志
    uint64_t total_len = 0;
};

Reference load_reference(const std::string& path, bool circular_all,
                         const std::vector<std::string>& circular_contigs);

struct SampleInput {
    std::string name;
    std::string path;
    bool explicit_name = false;   // 名称由列表文件 "样本名<TAB>路径" 指定
};
// 列表文件：每行一个路径（样本名取文件名去扩展名），或 "样本名<TAB>路径"；# 开头为注释。
// 若 path 为目录：读取其中全部输入文件，按文件名排序。
//   FASTA：.fa/.fasta/.fna/.fas/.fsa(.gz)；gVCF：.g.vcf/.gvcf/.vcf(.gz)；schmutzi：.endo.log/.log(.gz)
// 两列行中若第一列是存在的文件而第二列不是，则按 "路径<TAB>样本名" 读取。
std::vector<SampleInput> read_sample_list(const std::string& path, InputKind kind);
// 样本名非空、不含空白且互不重复
void check_sample_names(const std::vector<SampleInput>& in);
std::string sample_name_from_path(const std::string& path);

}  // namespace f2v
