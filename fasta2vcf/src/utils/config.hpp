// 运行参数：YAML 配置（C++ 内部解析）与命令行参数，命令行优先。
#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace f2v {

// all-sites：全部参考位点；snp-all-sites：全部位点但只含单碱基等位基因；
// variants-only：至少一个样本为非参考等位基因的记录；
// informative-sites：至少一个样本为非参考或缺失的记录（省略的位点 = 全部样本判定为参考）。
enum class OutputMode { kAllSites, kSnpAllSites, kVariantsOnly, kInformativeSites };
const char* mode_name(OutputMode m);

enum class InputKind { kFasta, kGvcf, kSchmutzi };

struct Options {
    InputKind input_kind = InputKind::kFasta;
    std::string tool = "fasta2vcf";

    // 输入输出
    std::string reference;
    std::string input_list;
    std::string output = "-";
    std::string out_format;      // vcf | vcf.gz | bcf；空表示按扩展名推断
    OutputMode mode = OutputMode::kAllSites;
    bool write_index = true;
    std::string log_dir;         // 空：不写样本状态日志
    std::string cache_dir;       // 空：<output>.f2v_cache

    // 比对
    std::string preset = "asm5";
    int min_mapq = 20;
    double min_identity = 0.90;
    int min_aln_len = 0;
    int end_rescue = 25;
    int mm_k = 0, mm_w = 0;      // 0：沿用预设
    bool circular_all = false;
    std::vector<std::string> circular_contigs;

    // gVCF 判定
    int gvcf_min_dp = 1;
    int gvcf_min_variant_dp = 2;
    double gvcf_max_ref_alt_ratio = 0.15;
    int gvcf_min_gq = 0;

    // schmutzi 日志判定
    double log_min_qual = 0;
    int log_min_cov = 1;
    std::string log_mask;              // 1-based 屏蔽区间，如 "3106-3107,303-315"
    std::string log_insertion = "skip";   // skip | best | concat

    // 输出 GT 倍性：1 → 0 / 1 / .；2 → 0/0 / 1/1 / ./.（同一单倍体判定的二倍体写法）
    int ploidy = 1;

    // 运行
    int threads = 1;
    uint64_t max_memory = 4ULL << 30;
    bool resume = false;
    bool force = false;
    bool allow_failed = false;
    bool progress = true;
    int verbose = 2;

    std::string config_path;
    std::string command_line;
};

// 解析命令行（含 --config），返回 0 继续运行，1 表示已打印帮助/版本并应退出。
// 调用前设置 opt.input_kind 与 opt.tool。
int parse_options(int argc, char** argv, Options& opt);
void print_usage(FILE* fp, const Options& opt);
std::string version_string();

// 精简 YAML：支持嵌套映射（缩进）、标量（可加引号）、行内与块列表、# 注释。
// 结果以 "section.key" 扁平化；列表以换行连接。
std::map<std::string, std::string> parse_yaml_file(const std::string& path);

}  // namespace f2v
