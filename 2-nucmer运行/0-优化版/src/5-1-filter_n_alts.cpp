// ---------------------------------------------------------------------------
// N 等位基因过滤器（多线程，stdin → stdout）
//
// 剔除 ALT 中的 N，把指向 N 的基因型改写为 ./.。
//
// 不删除位点行：ALT 全为 N 时降级为 ALT=. 的单态行，其他样本的 0/0 得以保留；
// 输入中原有的 ALT=. 行原样透传。只有传 --drop-all-missing 且全部样本缺失时才丢行。
//
// 同步要求：本文件与 2-nucmer运行/0-优化版/src/5-1-filter_n_alts.cpp 内容必须一致。
//
// 已知限制：只清理 INFO 中 Number=A 的已知字段，样本列除 GT 外的 Number=A/R 字段
// （AD、PL）不重排。两条流水线的 FORMAT 只有 GT 或 GT:DP，不受影响。
// ---------------------------------------------------------------------------

#include <algorithm>
#include <cctype>
#include <condition_variable>
#include <cstdlib>
#include <iostream>
#include <map>
#include <mutex>
#include <queue>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

// 「未出现在本 VCF 中的位点」应如何解释，写入输出 VCF 的头部供下游查阅
enum class AbsentSitesModel {
    kNone,     // 不声明
    kHomRef,   // 未出现的位点在所有样本中均为 0/0（稀疏编码的 all-sites）
    kUnknown,  // 未出现的位点含义未定义
};

struct Options {
    std::size_t threads = std::max<std::size_t>(1, std::thread::hardware_concurrency());
    std::size_t chunk_size = 256;
    // 默认保留全缺失位点，使位点集合稳定、跨批次合并时行数可对齐
    bool drop_all_missing = false;
    AbsentSitesModel absent_sites = AbsentSitesModel::kNone;
};

struct Chunk {
    std::size_t id{};
    std::vector<std::string> lines;
};

struct ChunkResult {
    std::size_t id{};
    std::vector<std::string> processed;
};

// INFO 中 Number=A 的常见字段。剔除 ALT 后元素个数会与 ALT 列不匹配导致 bcftools
// 报错，故统一移除，需要时由下游 `bcftools +fill-tags` 重算。
const std::unordered_set<std::string>& per_alt_info_keys() {
    static const std::unordered_set<std::string> keys = {
        "AC", "AF", "MLEAC", "MLEAF", "AC_Hom", "AC_Het", "AC_Hemi",
    };
    return keys;
}

std::vector<std::string> split_keep_empty(const std::string& input, char delim) {
    std::vector<std::string> parts;
    std::size_t start = 0;
    while (true) {
        std::size_t pos = input.find(delim, start);
        if (pos == std::string::npos) {
            parts.emplace_back(input.substr(start));
            break;
        }
        parts.emplace_back(input.substr(start, pos - start));
        start = pos + 1;
    }
    if (!input.empty() && input.back() == delim) {
        parts.emplace_back("");
    }
    return parts;
}

std::string join_with(const std::vector<std::string>& parts, char delim) {
    if (parts.empty()) {
        return "";
    }
    std::size_t total = parts.size() - 1;
    for (const auto& p : parts) {
        total += p.size();
    }
    std::string out;
    out.reserve(total);
    for (std::size_t i = 0; i < parts.size(); ++i) {
        if (i != 0) {
            out.push_back(delim);
        }
        out.append(parts[i]);
    }
    return out;
}

std::string to_upper(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::toupper(c); });
    return s;
}

bool is_digits(const std::string& s) {
    if (s.empty()) {
        return false;
    }
    for (char c : s) {
        if (!std::isdigit(static_cast<unsigned char>(c))) {
            return false;
        }
    }
    return true;
}

// ALT 是否代表 N（缺失）。bcftools merge -m all 遇到同一 POS 上更长的 REF（如缺失型
// indel）时，会把 N 按合并后的 REF 补齐，例如 REF=GG 时 N 变为 NG；因此首碱基为 N、
// 其余部分与 REF 一致的等长等位同样视为 N，否则这些缺失会被误当作定型基因型。
bool is_n_allele(const std::string& alt, const std::string& ref) {
    if (alt.empty() || std::toupper(static_cast<unsigned char>(alt[0])) != 'N') {
        return false;
    }
    if (alt.size() == 1) {
        return true;
    }
    return alt.size() == ref.size() && to_upper(alt.substr(1)) == to_upper(ref.substr(1));
}

// 按 allele_map 重写单个 GT 串，映射到 -1 的等位（被剔除的 N）写为 "."。
// 出参 has_called 记录该 GT 是否仍含非缺失等位，供全缺失位点判定使用。
std::string remap_gt(const std::string& gt,
                     const std::unordered_map<int, int>& allele_map,
                     bool* has_called) {
    if (gt.empty() || gt == ".") {
        return ".";
    }
    char sep = '\0';
    if (gt.find('|') != std::string::npos) {
        sep = '|';
    } else if (gt.find('/') != std::string::npos) {
        sep = '/';
    }

    std::vector<std::string> alleles;
    if (sep == '\0') {
        alleles.push_back(gt);
    } else {
        alleles = split_keep_empty(gt, sep);
    }

    for (auto& token : alleles) {
        if (token.empty() || token == ".") {
            token = ".";
            continue;
        }
        if (!is_digits(token)) {
            // 非数字等位（异常输入）保持原样，且视为已定型，避免误删位点
            if (has_called != nullptr) {
                *has_called = true;
            }
            continue;
        }
        int allele = std::stoi(token);
        auto it = allele_map.find(allele);
        if (it == allele_map.end()) {
            // 映射表里没有的索引说明 GT 与 ALT 列不一致，保持原样并视为已定型
            if (has_called != nullptr) {
                *has_called = true;
            }
            continue;
        }
        int mapped = it->second;
        if (mapped >= 0) {
            token = std::to_string(mapped);
            if (has_called != nullptr) {
                *has_called = true;
            }
        } else {
            token = ".";
        }
    }

    if (sep == '\0') {
        return alleles.empty() ? "." : alleles.front();
    }
    return join_with(alleles, sep);
}

// 不做重映射时，仅判断 GT 是否含有非缺失等位
bool gt_has_called_allele(const std::string& gt) {
    for (char c : gt) {
        if (c != '.' && c != '/' && c != '|') {
            return true;
        }
    }
    return false;
}

// 移除 INFO 中所有 Number=A 的已知字段；INFO 被清空时写回 "."
std::string strip_per_alt_info(const std::string& info) {
    if (info.empty() || info == ".") {
        return ".";
    }
    auto entries = split_keep_empty(info, ';');
    std::vector<std::string> kept;
    kept.reserve(entries.size());
    for (const auto& entry : entries) {
        if (entry.empty()) {
            continue;
        }
        const std::size_t eq = entry.find('=');
        const std::string key = (eq == std::string::npos) ? entry : entry.substr(0, eq);
        if (per_alt_info_keys().count(key) != 0) {
            continue;
        }
        kept.push_back(entry);
    }
    if (kept.empty()) {
        return ".";
    }
    return join_with(kept, ';');
}

// 处理一条变异记录。返回空串表示该行应当丢弃。
std::string process_variant_line(const std::string& line, bool drop_all_missing) {
    auto columns = split_keep_empty(line, '\t');
    if (columns.size() < 5) {
        return {};
    }

    const std::string alt_field = columns[4];
    // ALT 为空或已是 "."：单态参考位点行，没有等位基因需要重映射，原样保留
    const bool needs_remap = !(alt_field.empty() || alt_field == ".");

    std::unordered_map<int, int> allele_map;
    bool alt_removed = false;

    if (needs_remap) {
        auto alts = split_keep_empty(alt_field, ',');
        std::vector<std::string> new_alts;
        new_alts.reserve(alts.size());
        allele_map.reserve(alts.size() + 1);
        allele_map.emplace(0, 0);

        int next_idx = 1;
        for (std::size_t i = 0; i < alts.size(); ++i) {
            const std::string& allele = alts[i];
            if (is_n_allele(allele, columns[3])) {
                allele_map.emplace(static_cast<int>(i + 1), -1);
                alt_removed = true;
                continue;
            }
            new_alts.push_back(allele);
            allele_map.emplace(static_cast<int>(i + 1), next_idx++);
        }

        // 所有 ALT 都是 N：位点降级为单态参考位点，而不是删除整行
        columns[4] = new_alts.empty() ? "." : join_with(new_alts, ',');

        if (alt_removed && columns.size() > 7) {
            columns[7] = strip_per_alt_info(columns[7]);
        }
    }

    // ---- 样本列：重映射 GT，并统计该位点是否还有任何定型基因型 ----
    bool any_called = false;
    if (columns.size() > 9) {
        auto format_fields = split_keep_empty(columns[8], ':');
        int gt_idx = -1;
        for (std::size_t i = 0; i < format_fields.size(); ++i) {
            if (format_fields[i] == "GT") {
                gt_idx = static_cast<int>(i);
                break;
            }
        }

        if (gt_idx >= 0) {
            for (std::size_t sample = 9; sample < columns.size(); ++sample) {
                auto parts = split_keep_empty(columns[sample], ':');
                if (static_cast<std::size_t>(gt_idx) >= parts.size()) {
                    continue;
                }
                if (needs_remap) {
                    parts[gt_idx] = remap_gt(parts[gt_idx], allele_map, &any_called);
                    columns[sample] = join_with(parts, ':');
                } else if (gt_has_called_allele(parts[gt_idx])) {
                    any_called = true;
                }
            }
        } else {
            // 没有 GT 字段时无从判断缺失，保守地保留该行
            any_called = true;
        }
    } else {
        // 没有样本列（如 sites-only VCF），保留该行
        any_called = true;
    }

    if (drop_all_missing && !any_called) {
        return {};
    }

    return join_with(columns, '\t');
}

std::vector<std::string> process_chunk(std::vector<std::string> lines, bool drop_all_missing) {
    std::vector<std::string> out;
    out.reserve(lines.size());
    for (auto& line : lines) {
        auto processed = process_variant_line(line, drop_all_missing);
        if (!processed.empty()) {
            out.emplace_back(std::move(processed));
        }
    }
    return out;
}

// 生成 absent-sites 语义声明行；返回空串表示不声明
std::string absent_sites_header(AbsentSitesModel model) {
    switch (model) {
        case AbsentSitesModel::kHomRef:
            return "##absentSites=<Model=hom_ref,Description=\"Positions absent from this VCF are "
                   "homozygous reference (0/0) in every sample; missing genotypes are always "
                   "written explicitly as ./. Do not treat absent positions as missing data.\">";
        case AbsentSitesModel::kUnknown:
            return "##absentSites=<Model=unknown,Description=\"The meaning of positions absent from "
                   "this VCF is undefined.\">";
        case AbsentSitesModel::kNone:
        default:
            return {};
    }
}

Options parse_args(int argc, char** argv) {
    Options opts;
    for (int i = 1; i < argc; ++i) {
        const std::string arg(argv[i]);
        if ((arg == "-t" || arg == "--threads") && i + 1 < argc) {
            opts.threads = std::max<std::size_t>(1, std::stoul(argv[++i]));
        } else if ((arg == "-c" || arg == "--chunk-size") && i + 1 < argc) {
            opts.chunk_size = std::max<std::size_t>(1, std::stoul(argv[++i]));
        } else if (arg == "--drop-all-missing") {
            opts.drop_all_missing = true;
        } else if (arg == "--absent-sites" && i + 1 < argc) {
            const std::string value(argv[++i]);
            if (value == "none") {
                opts.absent_sites = AbsentSitesModel::kNone;
            } else if (value == "ref") {
                opts.absent_sites = AbsentSitesModel::kHomRef;
            } else if (value == "unknown") {
                opts.absent_sites = AbsentSitesModel::kUnknown;
            } else {
                std::cerr << "Invalid --absent-sites value: " << value
                          << " (expected none|ref|unknown)\n";
                std::exit(1);
            }
        } else if (arg == "-h" || arg == "--help") {
            std::cerr << "Usage: filter_n_alts [options]\n"
                         "Reads VCF from stdin and writes to stdout.\n"
                         "Drops N alleles from ALT and rewrites the genotypes that pointed at\n"
                         "them to missing. Sites are never dropped unless --drop-all-missing\n"
                         "is given and every sample at that site is missing.\n"
                         "Options:\n"
                         "  -t, --threads <N>      Number of worker threads (default: hardware)\n"
                         "  -c, --chunk-size <N>   Number of records per chunk (default: 256)\n"
                         "      --drop-all-missing Drop sites where every genotype is missing\n"
                         "      --absent-sites <none|ref|unknown>\n"
                         "                         Declare in the header how positions absent from\n"
                         "                         the VCF should be read (default: none)\n";
            std::exit(0);
        } else {
            std::cerr << "Unknown argument: " << arg << "\n";
            std::exit(1);
        }
    }
    return opts;
}

}  // namespace

int main(int argc, char** argv) {
    const auto opts = parse_args(argc, argv);

    std::queue<Chunk> task_queue;
    std::mutex task_mutex;
    std::condition_variable task_cv;
    bool no_more_tasks = false;

    std::map<std::size_t, std::vector<std::string>> result_map;
    std::mutex result_mutex;
    std::condition_variable result_cv;

    auto worker_fn = [&]() {
        while (true) {
            Chunk chunk;
            {
                std::unique_lock lock(task_mutex);
                task_cv.wait(lock, [&]() { return !task_queue.empty() || no_more_tasks; });
                if (task_queue.empty()) {
                    if (no_more_tasks) {
                        return;
                    }
                    continue;
                }
                chunk = std::move(task_queue.front());
                task_queue.pop();
            }

            auto processed = process_chunk(std::move(chunk.lines), opts.drop_all_missing);
            {
                std::lock_guard lock(result_mutex);
                result_map.emplace(chunk.id, std::move(processed));
            }
            result_cv.notify_one();
        }
    };

    std::vector<std::thread> workers;
    workers.reserve(opts.threads);
    for (std::size_t i = 0; i < opts.threads; ++i) {
        workers.emplace_back(worker_fn);
    }

    std::size_t next_chunk_id = 0;
    std::size_t next_output_id = 0;
    std::vector<std::string> buffer;
    buffer.reserve(opts.chunk_size);

    auto flush_results = [&](bool wait_for_all) {
        std::unique_lock lock(result_mutex);
        while (true) {
            auto it = result_map.find(next_output_id);
            if (it != result_map.end()) {
                for (const auto& line : it->second) {
                    std::cout << line << '\n';
                }
                result_map.erase(it);
                ++next_output_id;
                continue;
            }
            if (wait_for_all && next_output_id < next_chunk_id) {
                result_cv.wait(lock);
                continue;
            }
            break;
        }
    };

    const std::string absent_decl = absent_sites_header(opts.absent_sites);
    bool absent_decl_written = false;

    std::string line;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line[0] == '#') {
            // 声明行必须排在 #CHROM 之前，否则不是合法的 VCF 头部
            if (!absent_decl.empty() && !absent_decl_written &&
                line.rfind("#CHROM", 0) == 0) {
                std::cout << absent_decl << '\n';
                absent_decl_written = true;
            }
            std::cout << line << '\n';
            continue;
        }
        buffer.push_back(line);
        if (buffer.size() >= opts.chunk_size) {
            {
                std::lock_guard lock(task_mutex);
                task_queue.push(Chunk{next_chunk_id++, std::move(buffer)});
            }
            buffer.clear();
            buffer.reserve(opts.chunk_size);
            task_cv.notify_one();
            flush_results(false);
        }
    }

    if (!buffer.empty()) {
        {
            std::lock_guard lock(task_mutex);
            task_queue.push(Chunk{next_chunk_id++, std::move(buffer)});
        }
        buffer = {};
        task_cv.notify_one();
    }

    {
        std::lock_guard lock(task_mutex);
        no_more_tasks = true;
    }
    task_cv.notify_all();

    flush_results(true);

    for (auto& worker : workers) {
        worker.join();
    }

    return 0;
}
