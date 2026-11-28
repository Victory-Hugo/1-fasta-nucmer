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
#include <vector>

namespace {

struct Options {
    std::size_t threads = std::max<std::size_t>(1, std::thread::hardware_concurrency());
    std::size_t chunk_size = 256;
};

struct Chunk {
    std::size_t id{};
    std::vector<std::string> lines;
};

struct ChunkResult {
    std::size_t id{};
    std::vector<std::string> processed;
};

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

std::string remap_gt(const std::string& gt, const std::unordered_map<int, int>& allele_map) {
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

    bool all_n = true;
    for (auto& token : alleles) {
        if (token.empty() || token == ".") {
            all_n = false;
            continue;
        }
        if (!is_digits(token)) {
            all_n = false;
            continue;
        }
        int allele = std::stoi(token);
        auto it = allele_map.find(allele);
        if (it == allele_map.end()) {
            all_n = false;
            continue;
        }
        int mapped = it->second;
        if (mapped >= 0) {
            token = std::to_string(mapped);
            all_n = false;
        } else {
            token = ".";
        }
    }

    if (all_n) {
        for (auto& token : alleles) {
            token = ".";
        }
    }

    if (sep == '\0') {
        return alleles.empty() ? "." : alleles.front();
    }
    return join_with(alleles, sep);
}

std::string process_variant_line(const std::string& line) {
    auto columns = split_keep_empty(line, '\t');
    if (columns.size() < 5) {
        return {};
    }

    const std::string& alt_field = columns[4];
    if (alt_field.empty() || alt_field == ".") {
        return {};
    }

    auto alts = split_keep_empty(alt_field, ',');
    std::vector<std::string> new_alts;
    new_alts.reserve(alts.size());
    std::unordered_map<int, int> allele_map;
    allele_map.reserve(alts.size() + 1);
    allele_map.emplace(0, 0);

    int next_idx = 1;
    for (std::size_t i = 0; i < alts.size(); ++i) {
        const std::string& allele = alts[i];
        if (to_upper(allele) == "N") {
            allele_map.emplace(static_cast<int>(i + 1), -1);
            continue;
        }
        new_alts.push_back(allele);
        allele_map.emplace(static_cast<int>(i + 1), next_idx++);
    }

    if (new_alts.empty()) {
        return {};
    }
    columns[4] = join_with(new_alts, ',');

    if (columns.size() > 8) {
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
                if (static_cast<std::size_t>(gt_idx) < parts.size()) {
                    parts[gt_idx] = remap_gt(parts[gt_idx], allele_map);
                }
                columns[sample] = join_with(parts, ':');
            }
        }
    }

    return join_with(columns, '\t');
}

std::vector<std::string> process_chunk(std::vector<std::string> lines) {
    std::vector<std::string> out;
    out.reserve(lines.size());
    for (auto& line : lines) {
        auto processed = process_variant_line(line);
        if (!processed.empty()) {
            out.emplace_back(std::move(processed));
        }
    }
    return out;
}

Options parse_args(int argc, char** argv) {
    Options opts;
    for (int i = 1; i < argc; ++i) {
        const std::string arg(argv[i]);
        if ((arg == "-t" || arg == "--threads") && i + 1 < argc) {
            opts.threads = std::max<std::size_t>(1, std::stoul(argv[++i]));
        } else if ((arg == "-c" || arg == "--chunk-size") && i + 1 < argc) {
            opts.chunk_size = std::max<std::size_t>(1, std::stoul(argv[++i]));
        } else if (arg == "-h" || arg == "--help") {
            std::cerr << "Usage: filter_n_alts [options]\n"
                         "Reads VCF from stdin and writes to stdout.\n"
                         "Options:\n"
                         "  -t, --threads <N>      Number of worker threads (default: hardware)\n"
                         "  -c, --chunk-size <N>   Number of records per chunk (default: 256)\n";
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

            auto processed = process_chunk(std::move(chunk.lines));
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

    std::string line;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line[0] == '#') {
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
