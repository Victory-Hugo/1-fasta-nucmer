#include <cstdlib>
#include "utils/config.hpp"

#include <getopt.h>

#include <cstdio>
#include <fstream>

#include "utils/common.hpp"
#include "utils/ui.hpp"

namespace f2v {

const char* mode_name(OutputMode m) {
    switch (m) {
        case OutputMode::kAllSites: return "all-sites";
        case OutputMode::kSnpAllSites: return "snp-all-sites";
        case OutputMode::kVariantsOnly: return "variants-only";
        case OutputMode::kInformativeSites: return "informative-sites";
    }
    return "?";
}

static OutputMode parse_mode(const std::string& s) {
    if (s == "all-sites") return OutputMode::kAllSites;
    if (s == "snp-all-sites") return OutputMode::kSnpAllSites;
    if (s == "variants-only") return OutputMode::kVariantsOnly;
    if (s == "informative-sites") return OutputMode::kInformativeSites;
    fail("unknown --mode '%s' (all-sites | snp-all-sites | variants-only | informative-sites)", s.c_str());
}

static bool parse_bool(const std::string& key, const std::string& v0) {
    std::string v = to_lower(trim(v0));
    if (v == "true" || v == "yes" || v == "1" || v == "on") return true;
    if (v == "false" || v == "no" || v == "0" || v == "off" || v.empty()) return false;
    fail("%s: expected true/false, got '%s'", key.c_str(), v0.c_str());
}

static long parse_int(const std::string& key, const std::string& v) {
    char* end = nullptr;
    long x = strtol(v.c_str(), &end, 10);
    if (v.empty() || *end) fail("%s: expected integer, got '%s'", key.c_str(), v.c_str());
    return x;
}

static double parse_double(const std::string& key, const std::string& v) {
    char* end = nullptr;
    double x = strtod(v.c_str(), &end);
    if (v.empty() || *end) fail("%s: expected number, got '%s'", key.c_str(), v.c_str());
    return x;
}

static std::string g_tool = "fasta2vcf";

std::string version_string() {
    return g_tool + " " + F2V_VERSION + " (minimap2 " + F2V_MM2_VERSION + ", htslib " + F2V_HTS_VERSION + ")";
}

void print_usage(FILE* fp, const Options& o) {
    using ui::HelpOption;
    const bool gv = o.input_kind == InputKind::kGvcf;
    const bool lg = o.input_kind == InputKind::kSchmutzi;
    const std::string t = o.tool;
    ui::HelpPage h;
    h.usage = {t + " -r ref.fa -l INPUT -o out.vcf.gz [options]", t + " --config conf.yaml [options]"};
    h.description = lg ? t + " - schmutzi endoCaller logs (*.endo.log) -> haploid population VCF/BCF in one pass "
                             "(no per-sample VCFs, no merge, no post-processing). / schmutzi 日志一步合成单倍体群体 "
                             "VCF/BCF，无需逐样本 VCF、合并与后处理。"
                  : gv ? t + " - Single-sample gVCFs -> haploid population VCF/BCF in one pass (no per-sample VCFs, "
                             "no merge, no post-filter). / 单样本 gVCF 一步合成单倍体群体 VCF/BCF，"
                             "无需逐样本 VCF、合并与事后过滤。"
                       : t + " - Haploid whole-genome FASTA -> population VCF/BCF (minimap2 + htslib, in-process). / "
                             "单倍体全基因组 FASTA 直接生成群体 VCF/BCF（进程内调用 minimap2 与 htslib）。";
    ui::HelpSection io{"Input / output / 输入输出", {}};
    io.options = {
        {"-r, --reference FILE",
         lg ? "Reference FASTA with exactly one sequence, the one schmutzi used (e.g. rCRS chrM) / 参考序列（单条，"
              "须与 schmutzi 使用的一致；日志的 refBase 会逐位核对）"
            : "Reference FASTA (.gz allowed, multi-contig) / 参考基因组 FASTA"},
        {"-l, --input-list PATH",
         lg ? "Directory of logs (*.endo.log[.gz]), or a list file: one path per line / 'name<TAB>path' / "
              "'path<TAB>name' / 日志目录或列表文件；样本名默认取文件名去掉 .endo.log"
         : gv ? "Directory of gVCFs (*.g.vcf.gz, *.gvcf.gz, *.vcf.gz), or a list file: one path per line / "
              "'name<TAB>path' / gVCF 目录或列表文件；样本名默认取 gVCF 头部"
            : "Directory of FASTA files, or a list file: one path per line / 'name<TAB>path' / FASTA 目录或列表文件"},
        {"-o, --output FILE", "Output .vcf / .vcf.gz / .bcf; '-' = VCF to stdout [-] / 输出文件"},
        {"-O, --output-type T", "v | z | b (VCF, BGZF VCF, BCF) [by extension] / 输出格式"},
        {"-m, --mode MODE",
         "all-sites | snp-all-sites | variants-only | informative-sites [all-sites] / 输出模式；"
         "informative-sites 只写至少一个样本非参考或缺失的位点"},
        {"--ploidy 1|2", "GT written as 0 / 1 / . (1) or 0/0 / 1/1 / ./. (2) [1] / GT 写法（单倍体判定）"},
        {"--no-index", "Do not write TBI/CSI index / 不建立索引"},
        {"--log-dir DIR", "Write sample_status.tsv, success.log, fail.log here / 样本状态日志目录"},
        {"--cache-dir DIR", "Per-sample cache for --resume [<output>.f2v_cache] / 续跑缓存目录"},
    };
    h.sections.push_back(io);
    if (lg) {
        h.sections.push_back(
            {"Log calling / 日志判定",
             {{"--min-qual F", "Min qual column (NaN never passes) [0] / qual 下限"},
              {"--min-cov INT", "Min cov column [1] / 覆盖深度下限"},
              {"--mask REGIONS", "1-based regions set to missing, e.g. 303-315,16180-16195 [none] / 屏蔽区间"},
              {"--insertion-policy P",
               "Several insertion lines at one anchor: skip | best | concat [skip]; undecided insertions make "
               "that junction missing, not 'no insertion' / 同一锚点多条插入的处理"}}});
    } else if (gv) {
        h.sections.push_back({"gVCF calling / gVCF 判定",
                              {{"--min-dp INT", "Min MIN_DP (or DP) of a reference block [1] / 参考块最小深度"},
                               {"--min-variant-dp INT", "Min DP of a variant record [2] / 变异记录最小深度"},
                               {"--max-ref-alt-ratio F",
                                "Max AD ref/alt ratio of a called ALT [0.15] / 判定 ALT 时 AD 中 ref/alt 上限"},
                               {"--min-gq INT", "Min GQ of blocks and variants [0] / 最小 GQ"}}});
    } else {
        h.sections.push_back(
            {"Alignment / 比对",
             {{"-x, --preset STR", "minimap2 preset asm5 | asm10 | asm20 [asm5] / 比对预设（高多样性物种用 asm20）"},
              {"-q, --min-mapq INT", "Min MAPQ of an alignment [20] / 最小比对质量"},
              {"--min-identity F", "Min alignment identity [0.90] / 最小比对一致性"},
              {"--min-aln-len INT", "Min reference span of an alignment [0] / 最小比对长度"},
              {"--end-rescue INT", "Gapless rescue of clipped linear ends, bp [25] / 线性末端无空位补救长度"},
              {"-k INT, -w INT", "Override minimizer k-mer / window size / 覆盖 minimizer 参数"},
              {"-c, --circular [LIST]", "Circular reference: all contigs or a comma list / 环状参考（全部或指定 contig）"}}});
    }
    h.sections.push_back({"Runtime / 运行",
                          {{"-t, --threads INT", "Total thread budget [1] / 总线程数"},
                           {"-M, --max-memory SIZE", "Memory budget, e.g. 8G [4G] / 内存预算"},
                           {"--resume", "Reuse valid caches; skip if output is current / 断点续跑"},
                           {"--force", "Ignore caches and recompute / 全部重算"},
                           {"--allow-failed", "Write output without failed samples (logged) / 排除失败样本后照常输出"},
                           {"--no-progress", "No progress bar / 不显示进度"},
                           {"-v, --verbose INT", "0=error 1=warn 2=info 3=debug [2] / 日志级别"},
                           {"--config FILE", "YAML configuration; command line takes precedence / YAML 配置"},
                           {"-h, --help", "Show this help and exit / 显示帮助"},
                           {"-V, --version", "Print the version and exit / 显示版本"}}});
    if (lg)
        h.examples = {
            {t + " -r chrM.fasta -l input/schmutzi -o mt.vcf.gz -t 16", "全部位点"},
            {t + " -r chrM.fasta -l path.tsv -o mt.vcf.gz --ploidy 2 --mask 303-315,16180-16195", "二倍体写法，屏蔽高变区"},
            {"bash pipe/3-pipeline-schmutzi2vcf.sh conf/3-pipeline-schmutzi2vcf.yaml", "使用配置文件"}};
    else if (gv)
        h.examples = {
            {t + " -r GRCh37_chrY.fna -l input/chrY -o chrY.vcf.gz -t 16", "全部位点"},
            {t + " -r GRCh37_chrY.fna -l input/chrY -o chrY.vcf.gz -m informative-sites -t 16",
             "只写有变异或缺失的位点"},
            {t + " -r ref.fa -l gvcf.list -o out.bcf -m variants-only --resume -t 16", "仅变异位点，BCF，断点续跑"},
            {"bash pipe/2-pipeline-gvcf2vcf.sh conf/2-pipeline-gvcf2vcf.yaml", "使用配置文件"}};
    else
        h.examples = {
            {t + " -r chrM.fasta -l input/mtDNA -o mtDNA.vcf.gz -t 16 --circular", "mtDNA（环状）"},
            {t + " -r NC_000962.3.fna -l mtb.list -o mtb.bcf -t 16", "结核分枝杆菌，BCF 输出"},
            {t + " -r NC_000915.fasta -l input/hp -o hp.vcf.gz -x asm20 -t 16", "幽门螺杆菌（高多样性）"},
            {t + " -r ref.fa -l list -o - -m variants-only | bcftools view -H | head", "VCF 写到标准输出"},
            {"bash pipe/1-pipeline-fasta2vcf.sh conf/1-pipeline-fasta2vcf.yaml", "使用配置文件"}};
    h.footer = "GT is a haploid call: 0 = reference, 1.. = ALT index, '*' = base removed by an upstream deletion, "
               ". = no reliable evidence (--ploidy 2 writes 0/0, 1/1, ./.). / GT 为单倍体判定：0 参考，1.. ALT，"
               "'*' 被上游删除覆盖，. 无可靠证据（--ploidy 2 写作 0/0、1/1、./.）。";
    ui::print_help(fp, h);
}

std::map<std::string, std::string> parse_yaml_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) fail("cannot open config: %s", path.c_str());
    std::map<std::string, std::string> kv;
    std::vector<std::pair<int, std::string>> stack;  // (indent, key)
    std::string line, list_key;
    int lineno = 0;
    auto strip_comment = [](const std::string& s) {
        bool sq = false, dq = false;
        for (size_t i = 0; i < s.size(); ++i) {
            char c = s[i];
            if (c == '\'' && !dq) sq = !sq;
            else if (c == '"' && !sq) dq = !dq;
            else if (c == '#' && !sq && !dq && (i == 0 || isspace((unsigned char)s[i - 1]))) return s.substr(0, i);
        }
        return s;
    };
    auto unquote = [](std::string v) {
        v = trim(v);
        if (v.size() >= 2 && ((v.front() == '"' && v.back() == '"') || (v.front() == '\'' && v.back() == '\'')))
            v = v.substr(1, v.size() - 2);
        return v;
    };
    while (std::getline(in, line)) {
        ++lineno;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::string body = strip_comment(line);
        if (trim(body).empty()) continue;
        int indent = 0;
        while (indent < (int)body.size() && body[indent] == ' ') ++indent;
        if (body[indent] == '\t') fail("%s:%d: tabs are not allowed for indentation", path.c_str(), lineno);
        std::string t = trim(body);
        if (t[0] == '-') {  // 块列表项
            if (list_key.empty()) fail("%s:%d: list item without a key", path.c_str(), lineno);
            std::string& v = kv[list_key];
            v += (v.empty() ? "" : "\n") + unquote(t.substr(1));
            continue;
        }
        size_t colon = t.find(':');
        if (colon == std::string::npos) fail("%s:%d: expected 'key: value'", path.c_str(), lineno);
        std::string key = trim(t.substr(0, colon));
        std::string val = trim(t.substr(colon + 1));
        while (!stack.empty() && stack.back().first >= indent) stack.pop_back();
        std::string full;
        for (auto& s : stack) full += s.second + ".";
        full += key;
        if (val.empty()) {
            stack.push_back({indent, key});
            list_key = full;
            continue;
        }
        list_key.clear();
        if (val.front() == '[' && val.back() == ']') {  // 行内列表
            std::string joined;
            for (auto& it : split(val.substr(1, val.size() - 2), ',')) {
                std::string u = unquote(it);
                if (!u.empty()) joined += (joined.empty() ? "" : "\n") + u;
            }
            kv[full] = joined;
        } else {
            kv[full] = unquote(val);
        }
    }
    return kv;
}

static void apply_config(const std::string& path, Options& o) {
    auto kv = parse_yaml_file(path);
    std::string base = path_dirname(path) + "/..";
    if (char* rp = realpath(base.c_str(), nullptr)) { base = rp; free(rp); }
    if (kv.count("project.base_dir") && !kv["project.base_dir"].empty()) {
        std::string b = kv["project.base_dir"];
        base = b[0] == '/' ? b : path_join(path_dirname(path), b);
    }
    auto P = [&](const std::string& p) { return p.empty() || p == "-" || p[0] == '/' ? p : path_join(base, p); };
    for (auto& [k, v] : kv) {
        if (k == "project.base_dir" || k == "project.bin") continue;   // project.bin 由启动脚本读取
        else if (k == "input.fasta_list" || k == "input.gvcf_list" || k == "input.log_list" || k == "input.path")
            o.input_list = P(v);
        else if (k == "reference.fasta") o.reference = P(v);
        else if (k == "reference.circular") {
            std::string lv = to_lower(trim(v));
            if (lv == "true" || lv == "all" || lv == "yes") o.circular_all = true;
            else if (lv == "false" || lv == "no" || lv.empty()) o.circular_all = false;
            else o.circular_contigs = split(v, '\n');
        } else if (k == "output.file") o.output = P(v);
        else if (k == "output.type") o.out_format = v;
        else if (k == "output.mode") o.mode = parse_mode(v);
        else if (k == "output.index") o.write_index = parse_bool(k, v);
        else if (k == "output.log_dir") o.log_dir = P(v);
        else if (k == "output.cache_dir") o.cache_dir = P(v);
        else if (k == "align.preset") o.preset = v;
        else if (k == "align.min_mapq") o.min_mapq = int(parse_int(k, v));
        else if (k == "align.min_identity") o.min_identity = parse_double(k, v);
        else if (k == "align.min_aln_len") o.min_aln_len = int(parse_int(k, v));
        else if (k == "align.end_rescue") o.end_rescue = int(parse_int(k, v));
        else if (k == "align.k") o.mm_k = int(parse_int(k, v));
        else if (k == "align.w") o.mm_w = int(parse_int(k, v));
        else if (k == "gvcf.min_dp") o.gvcf_min_dp = int(parse_int(k, v));
        else if (k == "gvcf.min_variant_dp") o.gvcf_min_variant_dp = int(parse_int(k, v));
        else if (k == "gvcf.max_ref_alt_ratio") o.gvcf_max_ref_alt_ratio = parse_double(k, v);
        else if (k == "gvcf.min_gq") o.gvcf_min_gq = int(parse_int(k, v));
        else if (k == "schmutzi.min_qual") o.log_min_qual = parse_double(k, v);
        else if (k == "schmutzi.min_cov") o.log_min_cov = int(parse_int(k, v));
        else if (k == "schmutzi.mask_region") o.log_mask = v;
        else if (k == "schmutzi.insertion_policy") o.log_insertion = v;
        else if (k == "output.ploidy") o.ploidy = int(parse_int(k, v));
        else if (k == "runtime.threads") o.threads = int(parse_int(k, v));
        else if (k == "runtime.max_memory") o.max_memory = parse_mem_size(v);
        else if (k == "runtime.resume") o.resume = parse_bool(k, v);
        else if (k == "runtime.force") o.force = parse_bool(k, v);
        else if (k == "runtime.allow_failed") o.allow_failed = parse_bool(k, v);
        else if (k == "runtime.progress") o.progress = parse_bool(k, v);
        else if (k == "runtime.verbose") o.verbose = int(parse_int(k, v));
        else fail("%s: unknown configuration key '%s'", path.c_str(), k.c_str());
    }
}

int parse_options(int argc, char** argv, Options& o) {
    g_tool = o.tool;
    for (int i = 0; i < argc; ++i) o.command_line += (i ? " " : "") + std::string(argv[i]);
    // 先找 --config，使命令行参数能覆盖配置文件
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--config" && i + 1 < argc) o.config_path = argv[i + 1];
        else if (starts_with(a, "--config=")) o.config_path = a.substr(9);
    }
    if (!o.config_path.empty()) apply_config(o.config_path, o);

    enum {
        kNoIndex = 1000, kLogDir, kCacheDir, kMinId, kMinLen, kEndRescue, kResume, kForce, kAllowFailed,
        kNoProgress, kConfig, kMinDp, kMinVarDp, kMaxRatio, kMinGq, kMinQual, kMinCov, kMask, kInsPolicy, kPloidy
    };
    static const struct option longopts[] = {
        {"reference", required_argument, 0, 'r'}, {"input-list", required_argument, 0, 'l'},
        {"output", required_argument, 0, 'o'},    {"output-type", required_argument, 0, 'O'},
        {"mode", required_argument, 0, 'm'},      {"no-index", no_argument, 0, kNoIndex},
        {"log-dir", required_argument, 0, kLogDir}, {"cache-dir", required_argument, 0, kCacheDir},
        {"preset", required_argument, 0, 'x'},    {"min-mapq", required_argument, 0, 'q'},
        {"min-identity", required_argument, 0, kMinId}, {"min-aln-len", required_argument, 0, kMinLen},
        {"end-rescue", required_argument, 0, kEndRescue}, {"circular", optional_argument, 0, 'c'},
        {"threads", required_argument, 0, 't'},   {"max-memory", required_argument, 0, 'M'},
        {"resume", no_argument, 0, kResume},      {"force", no_argument, 0, kForce},
        {"allow-failed", no_argument, 0, kAllowFailed}, {"no-progress", no_argument, 0, kNoProgress},
        {"verbose", required_argument, 0, 'v'},   {"config", required_argument, 0, kConfig},
        {"min-dp", required_argument, 0, kMinDp}, {"min-variant-dp", required_argument, 0, kMinVarDp},
        {"max-ref-alt-ratio", required_argument, 0, kMaxRatio}, {"min-gq", required_argument, 0, kMinGq},
        {"min-qual", required_argument, 0, kMinQual}, {"min-cov", required_argument, 0, kMinCov},
        {"mask", required_argument, 0, kMask},    {"insertion-policy", required_argument, 0, kInsPolicy},
        {"ploidy", required_argument, 0, kPloidy},
        {"help", no_argument, 0, 'h'},            {"version", no_argument, 0, 'V'},
        {0, 0, 0, 0}};
    optind = 1;
    int c;
    while ((c = getopt_long(argc, argv, "r:l:o:O:m:x:q:k:w:c::t:M:v:hV", longopts, nullptr)) != -1) {
        std::string v = optarg ? optarg : "";
        switch (c) {
            case 'r': o.reference = v; break;
            case 'l': o.input_list = v; break;
            case 'o': o.output = v; break;
            case 'O': o.out_format = v; break;
            case 'm': o.mode = parse_mode(v); break;
            case kNoIndex: o.write_index = false; break;
            case kLogDir: o.log_dir = v; break;
            case kCacheDir: o.cache_dir = v; break;
            case 'x': o.preset = v; break;
            case 'q': o.min_mapq = int(parse_int("--min-mapq", v)); break;
            case 'k': o.mm_k = int(parse_int("-k", v)); break;
            case 'w': o.mm_w = int(parse_int("-w", v)); break;
            case kMinId: o.min_identity = parse_double("--min-identity", v); break;
            case kMinLen: o.min_aln_len = int(parse_int("--min-aln-len", v)); break;
            case kEndRescue: o.end_rescue = int(parse_int("--end-rescue", v)); break;
            case 'c':
                if (!optarg && optind < argc && argv[optind][0] != '-') v = argv[optind++];
                if (v.empty() || v == "all") o.circular_all = true, o.circular_contigs.clear();
                else o.circular_all = false, o.circular_contigs = split(v, ',');
                break;
            case 't': o.threads = int(parse_int("--threads", v)); break;
            case 'M': o.max_memory = parse_mem_size(v); break;
            case kResume: o.resume = true; break;
            case kForce: o.force = true; break;
            case kAllowFailed: o.allow_failed = true; break;
            case kNoProgress: o.progress = false; break;
            case 'v': o.verbose = int(parse_int("--verbose", v)); break;
            case kConfig: break;
            case kMinDp: o.gvcf_min_dp = int(parse_int("--min-dp", v)); break;
            case kMinVarDp: o.gvcf_min_variant_dp = int(parse_int("--min-variant-dp", v)); break;
            case kMaxRatio: o.gvcf_max_ref_alt_ratio = parse_double("--max-ref-alt-ratio", v); break;
            case kMinGq: o.gvcf_min_gq = int(parse_int("--min-gq", v)); break;
            case kMinQual: o.log_min_qual = parse_double("--min-qual", v); break;
            case kMinCov: o.log_min_cov = int(parse_int("--min-cov", v)); break;
            case kMask: o.log_mask = v; break;
            case kInsPolicy: o.log_insertion = v; break;
            case kPloidy: o.ploidy = int(parse_int("--ploidy", v)); break;
            case 'h': print_usage(stdout, o); return 1;
            case 'V': printf("%s\n", version_string().c_str()); return 1;
            default: fail("invalid command line (see %s --help)", o.tool.c_str());
        }
    }
    if (optind < argc) fail("unexpected argument: %s", argv[optind]);
    if (o.reference.empty()) fail("--reference is required");
    if (o.input_list.empty()) fail("--input-list is required");
    if (o.threads < 1) o.threads = 1;
    if (o.preset != "asm5" && o.preset != "asm10" && o.preset != "asm20")
        fail("--preset must be asm5, asm10 or asm20 (got %s)", o.preset.c_str());
    if (o.min_identity < 0 || o.min_identity > 1) fail("--min-identity must be in [0,1]");
    if (o.end_rescue < 0) o.end_rescue = 0;
    if (o.out_format.empty()) {
        if (o.output == "-") o.out_format = "vcf";
        else if (ends_with(o.output, ".bcf")) o.out_format = "bcf";
        else if (ends_with(o.output, ".vcf.gz") || ends_with(o.output, ".vcf.bgz")) o.out_format = "vcf.gz";
        else o.out_format = "vcf";
    } else if (o.out_format == "v") o.out_format = "vcf";
    else if (o.out_format == "z") o.out_format = "vcf.gz";
    else if (o.out_format == "b") o.out_format = "bcf";
    if (o.out_format != "vcf" && o.out_format != "vcf.gz" && o.out_format != "bcf")
        fail("unknown output type '%s'", o.out_format.c_str());
    if (o.output == "-") o.write_index = false;
    if (o.out_format == "vcf") o.write_index = false;  // 未压缩 VCF 无法建立索引
    if (o.gvcf_max_ref_alt_ratio < 0) fail("--max-ref-alt-ratio must be >= 0");
    if (o.input_kind != InputKind::kFasta && (o.circular_all || !o.circular_contigs.empty()))
        fail("circular mode applies to FASTA alignment only; gVCF and log coordinates are taken as given");
    if (o.ploidy != 1 && o.ploidy != 2) fail("--ploidy must be 1 or 2");
    if (o.log_insertion != "skip" && o.log_insertion != "best" && o.log_insertion != "concat")
        fail("--insertion-policy must be skip, best or concat (got %s)", o.log_insertion.c_str());
    if (o.cache_dir.empty()) o.cache_dir = (o.output == "-" ? o.tool : o.output) + ".f2v_cache";
    return 0;
}

}  // namespace f2v
