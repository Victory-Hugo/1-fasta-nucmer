#include "pipeline.hpp"

#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <fstream>
#include <memory>
#include <mutex>

#include "aligner/aligner.hpp"
#include "cohort/cohort.hpp"
#include "genotype/calls.hpp"
#include "genotype/haplotype.hpp"
#include "io/fasta.hpp"
#include "io/gvcf.hpp"
#include "io/schmutzi.hpp"
#include "io/sample_cache.hpp"
#include "utils/common.hpp"
#include "utils/thread_pool.hpp"
#include "utils/ui.hpp"
#include "variant/vcf_writer.hpp"

namespace f2v {

namespace {

struct SampleSlot {
    SampleInput in;
    uint64_t input_fp = 0;
    SampleStatus status = SampleStatus::kOk;
    std::string message;
    SampleStats stats;
    std::vector<uint8_t> body;     // 内存中的编码结果
    bool in_memory = false;
    std::string cache_path;        // 磁盘上的编码结果
    uint64_t body_offset = 0, body_len = 0;
    bool done = false;
    bool from_cache = false;
};

std::string safe_name(const std::string& s) {
    std::string r = s;
    for (auto& c : r)
        if (c == '/' || c == '\0') c = '_';
    return r;
}

void write_status_logs(const std::string& dir, const std::vector<SampleSlot>& slots, InputKind kind) {
    if (dir.empty()) return;
    if (!make_dirs(dir)) fail("cannot create log dir %s", dir.c_str());
    const bool fa = kind == InputKind::kFasta, gv = kind == InputKind::kGvcf, lg = kind == InputKind::kSchmutzi;
    std::ofstream t(path_join(dir, "sample_status.tsv"));
    std::ofstream ok(path_join(dir, "success.log")), bad(path_join(dir, "fail.log")), na(path_join(dir, "no_alignment.log"));
    t << "sample\tstatus\tfrom_cache\tmessage\tpath\t";
    if (gv) t << "records\tvariant_records\tvariant_filtered\tother_contig_records\t";
    if (lg) t << "log_sites\tinsertion_lines\tlowconf_sites\tmasked_sites\tinsertions_undecided\t";
    if (fa) t << "query_contigs\tquery_bp\tquery_N_bp\taln_total\taln_used\taln_low_mapq\taln_low_identity\taln_short\t";
    t << "called_bp\tmissing_bp\tcallable_fraction\tconflict_bp\t";
    if (fa) t << "ambiguous_bp\t";
    t << "n_snp\tn_indel\tdeleted_bp\t" << (fa ? "align_sec\tgenotype_sec" : "parse_sec") << "\n";
    std::string ts = now_iso();
    for (auto& s : slots) {
        const SampleStats& x = s.stats;
        double cf = x.called_bp + x.missing_bp ? double(x.called_bp) / double(x.called_bp + x.missing_bp) : 0;
        char buf[64];
        snprintf(buf, sizeof buf, "%.6f", cf);
        t << s.in.name << '\t' << status_name(s.status) << '\t' << (s.from_cache ? 1 : 0) << '\t'
          << (s.message.empty() ? "." : s.message) << '\t' << s.in.path << '\t';
        if (gv)
            t << x.gvcf_records << '\t' << x.gvcf_variants << '\t' << x.gvcf_filtered << '\t' << x.gvcf_other_contig << '\t';
        if (lg)
            t << x.log_sites << '\t' << x.log_insertion_lines << '\t' << x.log_lowconf << '\t' << x.log_masked << '\t'
              << x.log_ins_uncertain << '\t';
        if (fa)
            t << x.query_contigs << '\t' << x.query_bp << '\t' << x.query_n_bp << '\t' << x.aln_total << '\t' << x.aln_used
              << '\t' << x.aln_low_mapq << '\t' << x.aln_low_identity << '\t' << x.aln_short << '\t';
        t << x.called_bp << '\t' << x.missing_bp << '\t' << buf << '\t' << x.conflict_bp << '\t';
        if (fa) t << x.ambiguous_bp << '\t';
        t << x.n_snp << '\t' << x.n_indel << '\t' << x.n_deleted_bp << '\t';
        if (fa) t << x.align_sec << '\t' << x.genotype_sec << '\n';
        else t << x.genotype_sec << '\n';
        if (s.status == SampleStatus::kFailed) bad << s.in.name << '\t' << ts << '\t' << s.message << '\n';
        else if (s.status == SampleStatus::kNoAlignment) na << s.in.name << '\t' << ts << '\t' << s.message << '\n';
        else ok << s.in.name << '\t' << ts << '\n';
    }
}

std::string read_manifest(const std::string& p) {
    std::ifstream in(p);
    std::string k, v;
    while (in >> k >> v)
        if (k == "fingerprint") return v;
    return "";
}

}  // namespace

int run_pipeline(Options& opt) {
    Timer total;
    set_log_level(LogLevel(std::max(0, std::min(3, opt.verbose))));
    F2V_INFO("%s", version_string().c_str());

    // ------------------------------------------------------------ 参考与样本
    Timer t_ref;
    Reference ref = load_reference(opt.reference, opt.circular_all, opt.circular_contigs);
    double ref_sec = t_ref.seconds();
    F2V_INFO("reference: %zu contig(s), %llu bp, fingerprint %s", ref.contigs.size(),
             (unsigned long long)ref.total_len, hex64(ref.fingerprint).c_str());
    for (auto& c : ref.contigs)
        if (c.circular) F2V_INFO("circular contig: %s (%zu bp)", c.name.c_str(), c.seq.size());

    const bool gvcf = opt.input_kind == InputKind::kGvcf;
    const bool slog = opt.input_kind == InputKind::kSchmutzi;
    const bool parsed = gvcf || slog;   // 表格式输入：逐样本解析，无需比对
    const char* kind = gvcf ? "gVCF" : slog ? "schmutzi log" : "FASTA";
    std::vector<SampleInput> inputs = read_sample_list(opt.input_list, opt.input_kind);
    if (slog) {
        if (ref.contigs.size() != 1)
            fail("schmutzi logs carry no contig name: the reference must contain exactly one sequence (%s has %zu)",
                 opt.reference.c_str(), ref.contigs.size());
        parse_mask(opt.log_mask);
    }
    if (gvcf)   // 样本名默认取 gVCF 头部（与旧流程一致），列表中显式指定的名称优先
        for (auto& in : inputs)
            if (!in.explicit_name && access(in.path.c_str(), R_OK) == 0) {
                std::string h = gvcf_sample_name(in.path);
                if (!h.empty()) in.name = h;
            }
    check_sample_names(inputs);
    F2V_INFO("input: %s (%zu sample(s))", opt.input_list.c_str(), inputs.size());
    const size_t N = inputs.size();
    std::vector<SampleSlot> slots(N);
    for (size_t i = 0; i < N; ++i) {
        slots[i].in = inputs[i];
        slots[i].input_fp = input_fingerprint(inputs[i].path);
    }
    F2V_INFO("samples: %zu", N);
    {
        // 启动时检查全部输入文件，避免比对结束后才发现
        std::vector<size_t> bad;
        for (size_t i = 0; i < N; ++i)
            if (access(inputs[i].path.c_str(), R_OK) != 0) bad.push_back(i);
        if (!bad.empty()) {
            std::string ex;
            for (size_t k = 0; k < bad.size() && k < 3; ++k) ex += "\n    " + inputs[bad[k]].path;
            if (bad.size() > 3) ex += "\n    ...";
            if (!opt.allow_failed) {
                // 未运行任何样本：只写 fail.log（不写 success.log，避免把未处理样本记为成功）
                if (!opt.log_dir.empty()) {
                    if (!make_dirs(opt.log_dir)) fail("cannot create log dir %s", opt.log_dir.c_str());
                    std::ofstream bl(path_join(opt.log_dir, "fail.log"));
                    std::string ts = now_iso();
                    for (size_t i : bad) bl << inputs[i].name << '\t' << ts << "\tinput file missing or unreadable: " << inputs[i].path << '\n';
                }
                F2V_ERROR("%zu of %zu input %s file(s) do not exist or are not readable (input: %s):%s",
                          bad.size(), N, kind, opt.input_list.c_str(), ex.c_str());
                F2V_ERROR("no output written: regenerate the list, point input.fasta_list / -l at the FASTA directory, "
                          "or use --allow-failed to exclude them");
                return 2;
            }
            F2V_WARN("%zu of %zu input %s file(s) missing; recorded as failed:%s", bad.size(), N, kind, ex.c_str());
        }
    }

    AlignerParams ap;
    ap.preset = opt.preset;
    ap.k = opt.mm_k;
    ap.w = opt.mm_w;
    ap.end_rescue = opt.end_rescue;
    GenotypeParams gp;
    gp.min_mapq = opt.min_mapq;
    gp.min_identity = opt.min_identity;
    gp.min_aln_len = opt.min_aln_len;
    gp.end_rescue = opt.end_rescue;
    GvcfParams vp;
    vp.min_dp = opt.gvcf_min_dp;
    vp.min_variant_dp = opt.gvcf_min_variant_dp;
    vp.max_ref_alt_ratio = opt.gvcf_max_ref_alt_ratio;
    vp.min_gq = opt.gvcf_min_gq;
    SchmutziParams lp;
    lp.min_qual = opt.log_min_qual;
    lp.min_cov = opt.log_min_cov;
    lp.mask = opt.log_mask;
    lp.insertion = opt.log_insertion == "best"     ? InsertionPolicy::kBest
                   : opt.log_insertion == "concat" ? InsertionPolicy::kConcat
                                                   : InsertionPolicy::kSkip;

    // 参数指纹：比对与判定参数、软件版本、缓存格式
    Hasher ph;
    ph.add(opt.preset).add_u64(uint64_t(opt.mm_k)).add_u64(uint64_t(opt.mm_w)).add_u64(uint64_t(opt.min_mapq));
    ph.add_f64(opt.min_identity).add_u64(uint64_t(opt.min_aln_len)).add_u64(uint64_t(opt.end_rescue));
    ph.add(std::string(F2V_VERSION)).add(std::string(F2V_MM2_VERSION)).add_u64(kCacheFormatVersion);
    ph.add_u64(uint64_t(opt.input_kind)).add_u64(uint64_t(opt.gvcf_min_dp)).add_u64(uint64_t(opt.gvcf_min_variant_dp));
    ph.add_f64(opt.gvcf_max_ref_alt_ratio).add_u64(uint64_t(opt.gvcf_min_gq));
    ph.add_f64(opt.log_min_qual).add_u64(uint64_t(opt.log_min_cov)).add(opt.log_mask).add(opt.log_insertion);
    const uint64_t params_fp = ph.value();

    Hasher rh;
    rh.add_u64(ref.fingerprint).add_u64(params_fp).add(std::string(mode_name(opt.mode))).add(opt.out_format);
    rh.add_u64(opt.write_index).add_u64(opt.allow_failed).add_u64(uint64_t(opt.ploidy));
    for (auto& s : slots) rh.add(s.in.name).add_u64(s.input_fp);
    const std::string run_fp = hex64(rh.value());
    const std::string manifest = opt.output == "-" ? "" : opt.output + ".f2v.done";

    if (opt.resume && !opt.force && !manifest.empty() && file_exists(opt.output) && read_manifest(manifest) == run_fp) {
        F2V_INFO("output is up to date (reference, inputs, parameters and version unchanged): %s", opt.output.c_str());
        return 0;
    }
    if (!manifest.empty()) unlink(manifest.c_str());

    const bool use_cache = opt.resume || opt.force;   // --force 重算并刷新缓存
    if (use_cache && !make_dirs(opt.cache_dir)) fail("cannot create cache dir %s", opt.cache_dir.c_str());
    const CacheKey base_key{ref.fingerprint, params_fp, 0};
    auto cache_file = [&](const SampleSlot& s) { return path_join(opt.cache_dir, safe_name(s.in.name) + ".f2vc"); };

    // 内存预算：一半用于样本编码结果，其余用于在途比对与群体构建
    const uint64_t body_budget = opt.max_memory / 2;
    std::atomic<uint64_t> body_bytes{0};
    std::vector<std::string> spilled;
    std::mutex spill_mu;

    // ------------------------------------------------------------ 续跑：复用有效缓存
    size_t reused = 0;
    if (opt.resume && !opt.force) {
        for (auto& s : slots) {
            CacheKey key = base_key;
            key.input_fp = s.input_fp;
            CacheMeta meta;
            std::string cf = cache_file(s);
            bool load = body_bytes.load() < body_budget;
            std::vector<uint8_t> body;
            if (!read_cache(cf, key, meta, load ? &body : nullptr) || meta.sample != s.in.name) continue;
            s.status = meta.status;
            s.message = meta.message;
            s.stats = meta.stats;
            s.cache_path = cf;
            s.body_offset = meta.body_offset;
            s.body_len = meta.body_len;
            if (load) {
                body_bytes += body.size();
                s.body = std::move(body);
                s.in_memory = true;
            }
            s.done = s.from_cache = true;
            ++reused;
        }
        F2V_INFO("resume: %zu/%zu sample(s) reused from valid cache, %zu to %s", reused, N, N - reused,
                 parsed ? "parse" : "align");
    }

    // ------------------------------------------------------------ 逐样本判定（比对或 gVCF 解析）
    std::unique_ptr<Aligner> aligner;
    double index_sec = 0, align_wall = 0;
    std::atomic<uint64_t> align_us{0}, geno_us{0}, read_us{0};
    size_t pending = N - reused;
    std::vector<uint32_t> contig_len;
    for (auto& c : ref.contigs) contig_len.push_back(uint32_t(c.seq.size()));
    const int T = opt.threads;
    ThreadPool pool(T);

    // 判定结果编码后保存在内存；超出预算或启用缓存时写入磁盘
    auto store = [&](SampleSlot& s, SampleCalls& sc) {
        s.stats = sc.stats;
        s.status = sc.status;
        if (!sc.message.empty()) s.message = sc.message;
        else if (s.status == SampleStatus::kNoAlignment) s.message = "no reliable alignment";
        std::vector<uint8_t> body;
        encode_calls(sc, contig_len, body);
        bool spill = body_bytes.load() + body.size() > body_budget;
        if (use_cache || spill) {
            if (!use_cache) make_dirs(opt.cache_dir);
            std::string cf = cache_file(s);
            CacheKey key = base_key;
            key.input_fp = s.input_fp;
            CacheMeta meta;
            meta.sample = s.in.name;
            meta.status = s.status;
            meta.message = s.message;
            meta.stats = s.stats;
            write_cache(cf, key, meta, body);
            CacheMeta back;
            if (!read_cache(cf, key, back, nullptr)) fail("cache verification failed for %s", cf.c_str());
            s.cache_path = cf;
            s.body_offset = back.body_offset;
            s.body_len = back.body_len;
            if (!use_cache) {
                std::lock_guard<std::mutex> lk(spill_mu);
                spilled.push_back(cf);
            }
        }
        if (!spill) {
            body_bytes += body.size();
            s.body = std::move(body);
            s.in_memory = true;
        }
    };

    if (pending > 0) {
        ui::Progress bar(parsed ? "parse" : "align", pending, "samples", opt.progress && opt.verbose >= 2);
        std::atomic<size_t> finished{0};
        Timer t_align;
        Semaphore inflight(std::max(2, 2 * T));

        if (parsed) {
            for (size_t i = 0; i < N; ++i) {
                if (slots[i].done) continue;
                inflight.acquire();
                pool.submit([&, i](int) {
                    SampleSlot& s = slots[i];
                    Timer tg;
                    try {
                        SampleCalls sc;
                        if (gvcf) gvcf_to_calls(ref, s.in.path, vp, sc);
                        else schmutzi_to_calls(ref, s.in.path, lp, sc);
                        sc.stats.genotype_sec = tg.seconds();
                        store(s, sc);
                    } catch (const std::exception& ex) {
                        s.status = SampleStatus::kFailed;
                        s.message = ex.what();
                        F2V_ERROR("sample %s failed: %s", s.in.name.c_str(), ex.what());
                    }
                    geno_us += uint64_t(tg.seconds() * 1e6);
                    s.done = true;
                    inflight.release();
                    bar.update(++finished);
                });
            }
            pool.wait_idle();
        } else {
            aligner.reset(new Aligner(ref, ap));
            index_sec = aligner->index_seconds();
            F2V_INFO("minimap2 index built once in %.2f s (preset %s)", index_sec, opt.preset.c_str());
            std::vector<std::unique_ptr<Aligner::ThreadBuf>> tbufs;
            for (int i = 0; i < T; ++i) tbufs.emplace_back(new Aligner::ThreadBuf());

            struct Job {
                size_t idx = 0;
                std::vector<SeqRecord> contigs;
                std::vector<std::vector<RawAlignment>> parts;
                std::atomic<int> remaining{0};
                std::atomic<bool> failed{false};
                std::string err;
                std::mutex mu;
            };

            auto finish_job = [&](Job* job) {
                SampleSlot& s = slots[job->idx];
                Timer tg;
                try {
                    if (job->failed) throw Error(job->err);
                    std::vector<RawAlignment> all;
                    for (auto& p : job->parts)
                        for (auto& a : p) all.push_back(std::move(a));
                    job->parts.clear();
                    job->contigs.clear();
                    SampleCalls sc;
                    sc.stats = s.stats;
                    build_sample_calls(ref, all, gp, sc);
                    sc.stats.genotype_sec = tg.seconds();
                    store(s, sc);
                } catch (const std::exception& ex) {
                    s.status = SampleStatus::kFailed;
                    s.message = ex.what();
                    F2V_ERROR("sample %s failed: %s", s.in.name.c_str(), ex.what());
                }
                geno_us += uint64_t(tg.seconds() * 1e6);
                s.done = true;
                delete job;
                inflight.release();
                bar.update(++finished);
            };

            for (size_t i = 0; i < N; ++i) {
                SampleSlot& s = slots[i];
                if (s.done) continue;
                inflight.acquire();
                auto* job = new Job();
                job->idx = i;
                Timer tr;
                try {
                    job->contigs = read_fasta(s.in.path, true);
                    for (auto& c : job->contigs) {
                        s.stats.query_contigs++;
                        s.stats.query_bp += c.seq.size();
                        s.stats.query_n_bp += uint64_t(std::count(c.seq.begin(), c.seq.end(), 'N'));
                    }
                    if (job->contigs.empty()) throw Error("no sequences in FASTA");
                } catch (const std::exception& ex) {
                    job->failed = true;
                    job->err = ex.what();
                }
                read_us += uint64_t(tr.seconds() * 1e6);
                if (job->failed) {
                    finish_job(job);
                    continue;
                }
                // 将 contig 分组为约 2 Mb 的比对任务，使少量大样本也能利用多线程
                std::vector<std::pair<size_t, size_t>> groups;
                size_t g0 = 0;
                uint64_t acc = 0;
                for (size_t c = 0; c < job->contigs.size(); ++c) {
                    acc += job->contigs[c].seq.size();
                    if (acc >= 2000000 || c + 1 == job->contigs.size()) {
                        groups.push_back({g0, c + 1});
                        g0 = c + 1;
                        acc = 0;
                    }
                }
                job->parts.resize(groups.size());
                job->remaining = int(groups.size());
                for (size_t g = 0; g < groups.size(); ++g) {
                    pool.submit([&, job, g, groups](int tid) {
                        Timer ta;
                        try {
                            for (size_t c = groups[g].first; c < groups[g].second; ++c)
                                aligner->map(job->contigs[c].seq, job->contigs[c].name, *tbufs[tid], job->parts[g]);
                        } catch (const std::exception& ex) {
                            std::lock_guard<std::mutex> lk(job->mu);
                            job->failed = true;
                            job->err = ex.what();
                        }
                        double sec = ta.seconds();
                        align_us += uint64_t(sec * 1e6);
                        {
                            std::lock_guard<std::mutex> lk(job->mu);
                            slots[job->idx].stats.align_sec += sec;
                        }
                        if (--job->remaining == 0) finish_job(job);
                    });
                }
            }
            pool.wait_idle();
        }
        bar.finish();
        align_wall = t_align.seconds();
    }

    size_t n_fail = 0, n_noaln = 0;
    for (auto& s : slots) {
        if (s.status == SampleStatus::kFailed) ++n_fail;
        else if (s.status == SampleStatus::kNoAlignment) ++n_noaln;
    }
    write_status_logs(opt.log_dir, slots, opt.input_kind);
    const char* noaln_what = parsed ? "without callable sites" : "without reliable alignment";
    F2V_INFO("samples: %zu ok, %zu %s (all genotypes missing), %zu failed", N - n_fail - n_noaln, n_noaln, noaln_what,
             n_fail);
    if (n_noaln)
        for (auto& s : slots)
            if (s.status == SampleStatus::kNoAlignment)
                F2V_WARN("%s: %s (%s)", noaln_what, s.in.name.c_str(), s.message.c_str());
    if (n_fail && !opt.allow_failed) {
        for (auto& s : slots)
            if (s.status == SampleStatus::kFailed) F2V_ERROR("failed: %s (%s)", s.in.name.c_str(), s.message.c_str());
        F2V_ERROR("%zu sample(s) failed; no output written (use --allow-failed to exclude them)", n_fail);
        return 2;
    }

    // ------------------------------------------------------------ 群体矩阵与输出
    std::vector<std::string> names;
    std::vector<SampleSource> srcs;
    for (auto& s : slots) {
        if (s.status == SampleStatus::kFailed) {
            F2V_WARN("excluded failed sample: %s", s.in.name.c_str());
            continue;
        }
        names.push_back(s.in.name);
        SampleSource src;
        if (s.in_memory) src.mem = s.body.data(), src.mem_len = s.body.size();
        else src.file = s.cache_path, src.file_offset = s.body_offset, src.file_len = s.body_len;
        srcs.push_back(src);
    }
    if (names.empty()) fail("no samples left to write");
    if (opt.output != "-") {
        std::string d = path_dirname(opt.output);
        if (!make_dirs(d)) fail("cannot create output directory %s", d.c_str());
    }
    // 统一线程预算：HTSlib 压缩线程从总线程数中划出
    int hts_threads = opt.out_format == "vcf" ? 0 : std::max(1, T / 4);
    CohortStats cs;
    {
        VcfWriter w(opt, ref, names, hts_threads);
        build_cohort(ref, srcs, opt, w, pool, cs);
        Timer tc;
        w.commit();
        cs.seconds += tc.seconds();
    }
    for (auto& f : spilled) unlink(f.c_str());
    if (!use_cache) rmdir(opt.cache_dir.c_str());   // 仅在目录为空时成功
    if (!manifest.empty()) {
        std::ofstream m(manifest);
        m << "fingerprint\t" << run_fp << "\nversion\t" << F2V_VERSION << "\ncompleted\t" << now_iso() << "\n";
    }

    double wall = total.seconds();
    F2V_INFO("wrote %llu records for %zu samples (%s) -> %s", (unsigned long long)cs.records, names.size(),
             mode_name(opt.mode), opt.output.c_str());
    // 终端上由运行摘要呈现；重定向到日志文件时保留完整计时行
    log_msg(ui::color_enabled(stderr) ? LogLevel::kDebug : LogLevel::kInfo, "[timing] reference_load_s=%.3f index_build_s=%.3f fasta_read_s=%.3f %s=%.3f "
             "genotype_cpu_s=%.3f align_phase_wall_s=%.3f cohort_decode_s=%.3f cohort_write_wall_s=%.3f "
             "total_wall_s=%.3f cpu_s=%.3f peak_rss_kb=%ld",
             ref_sec, index_sec, read_us * 1e-6, parsed ? "parse_cpu_s" : "align_cpu_s",
             parsed ? geno_us * 1e-6 : align_us * 1e-6, parsed ? 0.0 : geno_us * 1e-6, align_wall, cs.decode_seconds,
             cs.seconds, wall, cpu_seconds(), peak_rss_kb());
    if (!opt.log_dir.empty()) {
        std::ofstream r(path_join(opt.log_dir, "run_summary.tsv"));
        r << "key\tvalue\nversion\t" << F2V_VERSION << "\nsamples\t" << N << "\nsamples_written\t" << names.size()
          << "\nsamples_failed\t" << n_fail << "\nsamples_no_alignment\t" << n_noaln << "\nsamples_from_cache\t"
          << reused << "\nrecords\t" << cs.records << "\nreference_load_s\t" << ref_sec << "\nindex_build_s\t"
          << index_sec << "\nfasta_read_s\t" << read_us * 1e-6 << "\nalign_cpu_s\t" << align_us * 1e-6
          << "\ngenotype_cpu_s\t" << geno_us * 1e-6 << "\nalign_phase_wall_s\t" << align_wall
          << "\ncohort_decode_s\t" << cs.decode_seconds << "\ncohort_write_wall_s\t" << cs.seconds
          << "\ntotal_wall_s\t" << wall << "\ncpu_s\t" << cpu_seconds() << "\npeak_rss_kb\t" << peak_rss_kb() << "\n";
    }
    if (opt.verbose >= 2 && ui::color_enabled(stderr)) {
        uint64_t snp = 0, indel = 0;
        for (auto& s : slots)
            if (s.status != SampleStatus::kFailed) snp += s.stats.n_snp, indel += s.stats.n_indel;
        char b1[256], b2[256], b3[256], b4[256];
        snprintf(b1, sizeof b1, "%zu ok · %zu %s · %zu failed%s", N - n_fail - n_noaln, n_noaln,
                 parsed ? "no callable sites" : "no alignment", n_fail, reused ? "" : "");
        snprintf(b2, sizeof b2, "%llu (%s)", (unsigned long long)cs.records, mode_name(opt.mode));
        snprintf(b3, sizeof b3, "%llu SNP · %llu indel (per-sample events)", (unsigned long long)snp,
                 (unsigned long long)indel);
        snprintf(b4, sizeof b4, "%s wall · %s CPU · peak %s", ui::human_seconds(wall).c_str(),
                 ui::human_seconds(cpu_seconds()).c_str(), ui::human_bytes(uint64_t(peak_rss_kb()) * 1024).c_str());
        std::vector<ui::SummaryRow> rows = {{"samples", b1}, {"records", b2}, {"events", b3},
                                            {"output", opt.output == "-" ? "stdout" : opt.output}, {"time", b4}};
        if (reused) rows.insert(rows.begin() + 1, {"cache", std::to_string(reused) + " sample(s) reused"});
        if (!opt.log_dir.empty()) rows.push_back({"logs", opt.log_dir});
        ui::print_summary(opt.tool + " done / 完成", rows, true);
    }
    return 0;
}

}  // namespace f2v
