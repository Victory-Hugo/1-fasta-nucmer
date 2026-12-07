#include "cohort/cohort.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <map>
#include <memory>
#include <mutex>
#include <thread>

#include "io/sample_cache.hpp"
#include "utils/common.hpp"
#include "utils/ui.hpp"

namespace f2v {

namespace {

// 一个参考分块内全部样本的数据，按位点组织为 CSR（偏移 + 列表）
struct BlockCtx {
    int contig = 0;
    uint32_t b0 = 0, b1 = 0;
    std::vector<std::vector<uint8_t>> disk_bufs;   // 磁盘样本的分块字节（EventView 指向其中）
    std::vector<uint32_t> tog_off, tog;            // 位点处被判定状态翻转的样本
    std::vector<uint32_t> ev_off;
    std::vector<std::pair<uint32_t, EventView>> ev;
    std::vector<uint32_t> jb_off, jb;
};

struct Shard {
    std::vector<std::pair<uint32_t, uint32_t>> tog;   // (pos, sample)
    std::vector<std::pair<uint32_t, EventView>> ev;
    std::vector<std::pair<uint32_t, uint32_t>> jb;
};

std::shared_ptr<BlockCtx> decode_block_all(const std::vector<SampleSource>& samples, int contig, uint32_t blk,
                                           uint32_t L, ThreadPool& pool) {
    auto ctx = std::make_shared<BlockCtx>();
    ctx->contig = contig;
    ctx->b0 = blk * kBlockSize;
    ctx->b1 = std::min<uint64_t>(uint64_t(ctx->b0) + kBlockSize, L);
    const uint32_t n = uint32_t(samples.size());
    ctx->disk_bufs.resize(n);
    int nshard = std::max(1, std::min<int>(pool.size() * 2, int((n + 255) / 256)));
    std::vector<Shard> shards(nshard);
    std::mutex mu;
    std::condition_variable cv;
    int left = nshard;
    std::string err;
    for (int k = 0; k < nshard; ++k) {
        pool.submit([&, k](int) {
            uint32_t s0 = uint32_t(uint64_t(n) * k / nshard), s1 = uint32_t(uint64_t(n) * (k + 1) / nshard);
            Shard& sh = shards[k];
            BlockDecoded d;
            try {
                for (uint32_t s = s0; s < s1; ++s) {
                    const SampleSource& src = samples[s];
                    const uint8_t *p, *e;
                    if (src.mem) {
                        BlockSpan sp = block_span(src.mem, src.mem_len, contig, blk);
                        p = src.mem + sp.begin, e = src.mem + sp.end;
                    } else {
                        std::vector<uint8_t> head;
                        // 读取偏移表所需的头部，再读取分块段
                        size_t need = std::min<uint64_t>(src.file_len, 1 << 16);
                        read_cache_range(src.file, src.file_offset, uint32_t(need), head);
                        uint32_t nc = head.size() >= 4 ? uint32_t(head[0]) | head[1] << 8 | head[2] << 16 | uint32_t(head[3]) << 24 : 0;
                        size_t table_need = 4 + 4 * size_t(nc);
                        uint64_t tb = 0;
                        if (head.size() >= table_need)
                            for (uint32_t c = 0; c < nc; ++c) {
                                const uint8_t* q = head.data() + 4 + 4 * c;
                                tb += uint32_t(q[0]) | q[1] << 8 | q[2] << 16 | uint32_t(q[3]) << 24;
                            }
                        size_t full_need = table_need + 4 * (tb + 1);
                        if (head.size() < full_need) read_cache_range(src.file, src.file_offset, uint32_t(full_need), head);
                        BlockSpan sp = block_span(head.data(), src.file_len, contig, blk);
                        read_cache_range(src.file, src.file_offset + sp.begin, sp.end - sp.begin, ctx->disk_bufs[s]);
                        p = ctx->disk_bufs[s].data(), e = p + ctx->disk_bufs[s].size();
                    }
                    d.clear();
                    decode_block(p, e, ctx->b0, d);
                    for (auto& iv : d.called) {
                        sh.tog.push_back({iv.s, s});
                        if (iv.e < ctx->b1) sh.tog.push_back({iv.e, s});
                    }
                    for (auto& v : d.events) sh.ev.push_back({s, v});
                    for (uint32_t x : d.jbreak) sh.jb.push_back({x, s});
                }
            } catch (const std::exception& ex) {
                std::lock_guard<std::mutex> lk(mu);
                err = ex.what();
            }
            std::lock_guard<std::mutex> lk(mu);
            if (--left == 0) cv.notify_all();
        });
    }
    {
        std::unique_lock<std::mutex> lk(mu);
        cv.wait(lk, [&] { return left == 0; });
    }
    if (!err.empty()) fail("decoding sample data: %s", err.c_str());

    const uint32_t W = ctx->b1 - ctx->b0;
    // 计数排序为按位点 CSR；样本顺序在同一位点内保持递增（分片按样本区间有序）
    auto build = [&](auto get_list, std::vector<uint32_t>& off, auto& out, auto pos_of, auto val_of) {
        off.assign(W + 1, 0);
        size_t total = 0;
        for (auto& sh : shards)
            for (auto& x : get_list(sh)) ++off[pos_of(x) - ctx->b0 + 1], ++total;
        for (uint32_t i = 0; i < W; ++i) off[i + 1] += off[i];
        out.resize(total);
        std::vector<uint32_t> cur(off.begin(), off.end() - 1);
        for (auto& sh : shards)
            for (auto& x : get_list(sh)) out[cur[pos_of(x) - ctx->b0]++] = val_of(x);
    };
    build([](Shard& s) -> auto& { return s.tog; }, ctx->tog_off, ctx->tog,
          [](const std::pair<uint32_t, uint32_t>& x) { return x.first; },
          [](const std::pair<uint32_t, uint32_t>& x) { return x.second; });
    build([](Shard& s) -> auto& { return s.ev; }, ctx->ev_off, ctx->ev,
          [](const std::pair<uint32_t, EventView>& x) { return x.second.pos; },
          [](const std::pair<uint32_t, EventView>& x) { return x; });
    build([](Shard& s) -> auto& { return s.jb; }, ctx->jb_off, ctx->jb,
          [](const std::pair<uint32_t, uint32_t>& x) { return x.first; },
          [](const std::pair<uint32_t, uint32_t>& x) { return x.second; });
    return ctx;
}

// 等位基因排序：单碱基 ACGT 在前，随后按长度、字典序，'*' 最后——与样本顺序和线程数无关
bool allele_less(const std::string& a, const std::string& b) {
    bool sa = a == "*", sb = b == "*";
    if (sa != sb) return sb;
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
}

struct UnitOut {
    std::vector<bcf1_t*> recs;
    uint64_t positions = 0;
};

class RecordBuilder {
public:
    RecordBuilder(const Reference& ref, bcf_hdr_t* hdr, int id_pass, OutputMode mode, uint32_t nsamp, int ploidy)
        : ref_(ref), hdr_(hdr), id_pass_(id_pass), mode_(mode), n_(nsamp), ploidy_(ploidy), gt_(nsamp), mark_ev_(nsamp, 0),
          mark_jb_(nsamp, 0) {}

    void run(const BlockCtx& b, uint32_t u0, uint32_t u1, std::vector<uint8_t> state, UnitOut& out) {
        const std::string& seq = ref_.contigs[b.contig].seq;
        const int32_t G0 = bcf_gt_unphased(0), GM = bcf_gt_missing;
        std::vector<int32_t> gt0(n_);
        uint32_t ncalled = 0;
        for (uint32_t s = 0; s < n_; ++s) {
            gt0[s] = state[s] ? G0 : GM;
            ncalled += state[s];
        }
        for (uint32_t p = u0; p < u1; ++p) {
            uint32_t k = p - b.b0;
            for (uint32_t i = b.tog_off[k]; i < b.tog_off[k + 1]; ++i) {
                uint32_t s = b.tog[i];
                state[s] ^= 1;
                gt0[s] = state[s] ? G0 : GM;
                ncalled += state[s] ? 1 : uint32_t(-1);
            }
            ++out.positions;
            uint32_t e0 = b.ev_off[k], e1 = b.ev_off[k + 1];
            if (e0 == e1) {
                if (mode_ == OutputMode::kVariantsOnly) continue;
                // informative-sites：全部样本判定为参考、或参考为非 ACGT（必然全缺失）的位点不写出
                if (mode_ == OutputMode::kInformativeSites && (ncalled == n_ || !is_acgt(seq[p]))) continue;
                char r[2] = {seq[p], 0};
                const char* al[1] = {r};
                out.recs.push_back(make_record(b.contig, p, al, 1, gt0.data(), ncalled, nullptr));
                continue;
            }
            std::copy(gt0.begin(), gt0.end(), gt_.begin());
            build_event_record(b, p, k, seq, state, out);
        }
    }

private:
    bcf1_t* make_record(int rid, uint32_t pos, const char** alleles, int nal, const int32_t* gt, uint32_t an,
                        const std::vector<int32_t>* ac) {
        bcf1_t* rec = bcf_init();
        rec->rid = rid;
        rec->pos = pos;
        bcf_float_set_missing(rec->qual);
        if (bcf_update_alleles(hdr_, rec, alleles, nal) < 0) fail("bcf_update_alleles failed");
        bcf_update_filter(hdr_, rec, &id_pass_, 1);
        // AN/AC 按写出的等位基因数计（--ploidy 2 时每个判定样本计 2 次）
        int32_t an_v = int32_t(an) * ploidy_;
        bcf_update_info_int32(hdr_, rec, "AN", &an_v, 1);
        if (nal > 1 && ac) {
            std::vector<int32_t> acv(*ac);
            for (auto& x : acv) x *= ploidy_;
            std::vector<float> af(nal - 1);
            for (int i = 0; i < nal - 1; ++i) af[i] = an ? float((*ac)[i]) / float(an) : 0.f;
            bcf_update_info_int32(hdr_, rec, "AC", acv.data(), nal - 1);
            if (an) bcf_update_info_float(hdr_, rec, "AF", af.data(), nal - 1);
        }
        float fm = n_ ? float(n_ - an) / float(n_) : 0.f;
        bcf_update_info_float(hdr_, rec, "F_MISSING", &fm, 1);
        if (ploidy_ == 1) {
            if (bcf_update_genotypes(hdr_, rec, gt, int(n_)) < 0) fail("bcf_update_genotypes failed");
        } else {
            gt2_.resize(size_t(n_) * 2);
            for (uint32_t s = 0; s < n_; ++s) gt2_[2 * s] = gt2_[2 * s + 1] = gt[s];
            if (bcf_update_genotypes(hdr_, rec, gt2_.data(), int(n_) * 2) < 0) fail("bcf_update_genotypes failed");
        }
        return rec;
    }

    void build_event_record(const BlockCtx& b, uint32_t p, uint32_t k, const std::string& seq,
                            const std::vector<uint8_t>& state, UnitOut& out) {
        const int32_t GM = bcf_gt_missing;
        uint32_t e0 = b.ev_off[k], e1 = b.ev_off[k + 1];
        // 每个有事件的样本的等位基因字符串；空串表示缺失
        tmp_.clear();
        bool complex = false;
        uint32_t span = 1;
        if (mode_ != OutputMode::kSnpAllSites)
            for (uint32_t i = e0; i < e1; ++i) {
                const EventView& v = b.ev[i].second;
                if (v.kind == kEvAnchor && !(v.flags & kEvUnknown)) {
                    complex = true;
                    span = std::max(span, v.span);
                }
            }
        std::string refs = seq.substr(p, span);
        ++stamp_;
        if (complex) {
            for (uint32_t i = e0; i < e1; ++i) mark_ev_[b.ev[i].first] = stamp_;
            for (uint32_t i = b.jb_off[k]; i < b.jb_off[k + 1]; ++i) {
                uint32_t s = b.jb[i];
                mark_jb_[s] = stamp_;
                // 无事件的样本：连接未观测则无法排除紧随其后的 indel
                if (mark_ev_[s] != stamp_ && state[s]) gt_[s] = GM;
            }
        }
        for (uint32_t i = e0; i < e1; ++i) {
            uint32_t s = b.ev[i].first;
            const EventView& v = b.ev[i].second;
            std::string a;
            if (!state[s]) {
            } else if (mode_ == OutputMode::kSnpAllSites) {
                if (v.kind != kEvDeleted) a.assign(1, v.base);
            } else if (v.kind == kEvDeleted) {
                a = "*";
            } else if (!complex) {
                a.assign(1, v.base);
            } else if (v.kind == kEvAnchor) {
                if (!(v.flags & kEvUnknown)) {
                    a.assign(v.allele, v.allele_len);
                    a.append(refs, v.span, std::string::npos);
                }
            } else if (mark_jb_[s] != stamp_) {
                a.assign(1, v.base);
                a.append(refs, 1, std::string::npos);
            }
            tmp_.push_back({s, std::move(a)});
        }
        // 汇总 ALT，确定稳定顺序
        alts_.clear();
        for (auto& t : tmp_)
            if (!t.second.empty() && t.second != refs) alts_.push_back(t.second);
        std::sort(alts_.begin(), alts_.end(), allele_less);
        alts_.erase(std::unique(alts_.begin(), alts_.end()), alts_.end());
        if (mode_ == OutputMode::kVariantsOnly) {
            bool real = false;
            for (auto& a : alts_)
                if (a != "*") real = true;
            if (!real) return;
        }
        for (auto& t : tmp_) {
            if (t.second.empty()) gt_[t.first] = GM;
            else if (t.second == refs) gt_[t.first] = bcf_gt_unphased(0);
            else {
                int idx = int(std::lower_bound(alts_.begin(), alts_.end(), t.second, allele_less) - alts_.begin());
                gt_[t.first] = bcf_gt_unphased(idx + 1);
            }
        }
        // 去除全部等位基因（'*' 除外）共有的尾部参考碱基，得到最简表示
        std::vector<std::string> outal;
        outal.push_back(refs);
        for (auto& a : alts_) outal.push_back(a);
        size_t minlen = SIZE_MAX;
        for (auto& a : outal)
            if (a != "*") minlen = std::min(minlen, a.size());
        size_t t = 0;
        while (t + 1 < minlen) {
            char c = outal[0][outal[0].size() - 1 - t];
            bool same = true;
            for (auto& a : outal)
                if (a != "*" && a[a.size() - 1 - t] != c) { same = false; break; }
            if (!same) break;
            ++t;
        }
        if (t)
            for (auto& a : outal)
                if (a != "*") a.resize(a.size() - t);
        std::vector<int32_t> ac(alts_.size(), 0);
        uint32_t an = 0;
        for (uint32_t s = 0; s < n_; ++s) {
            int32_t g = gt_[s];
            if (bcf_gt_is_missing(g)) continue;
            ++an;
            int ai = bcf_gt_allele(g);
            if (ai > 0) ++ac[ai - 1];
        }
        if (mode_ == OutputMode::kInformativeSites && alts_.empty() && an == n_) return;
        std::vector<const char*> al;
        for (auto& a : outal) al.push_back(a.c_str());
        out.recs.push_back(make_record(b.contig, p, al.data(), int(al.size()), gt_.data(), an, &ac));
    }

    const Reference& ref_;
    bcf_hdr_t* hdr_;
    int id_pass_;
    OutputMode mode_;
    uint32_t n_;
    int ploidy_;
    std::vector<int32_t> gt2_;
    std::vector<int32_t> gt_;
    std::vector<uint32_t> mark_ev_, mark_jb_;
    uint32_t stamp_ = 0;
    std::vector<std::pair<uint32_t, std::string>> tmp_;
    std::vector<std::string> alts_;
};

}  // namespace

void build_cohort(const Reference& ref, const std::vector<SampleSource>& samples, const Options& opt, VcfWriter& w,
                  ThreadPool& pool, CohortStats& st) {
    Timer timer;
    const uint32_t N = uint32_t(samples.size());
    const int workers = pool.size();
    const long inflight = 2L * workers + 2;
    // 每个工作单元约占 positions × N × (1 字节 BCF GT + 记录开销)；按内存预算限定单元大小
    uint64_t budget = std::max<uint64_t>(opt.max_memory / 2, 64ULL << 20);
    uint64_t cells = std::max<uint64_t>(budget / uint64_t(inflight) / 3, 1ULL << 16);
    uint32_t unit_len = uint32_t(std::max<uint64_t>(1, std::min<uint64_t>(cells / std::max<uint32_t>(N, 1), 8192)));

    Semaphore slots(inflight);
    std::mutex mu;
    std::condition_variable cv;
    std::map<uint64_t, std::unique_ptr<UnitOut>> ready;
    uint64_t next_write = 0, submitted = 0;
    bool done_submitting = false;
    std::string err;
    std::atomic<uint64_t> positions{0};

    // 写出线程：严格按单元序号写出，保证位点顺序与线程数无关
    std::thread writer([&] {
        while (true) {
            std::unique_ptr<UnitOut> u;
            bool skip;
            {
                std::unique_lock<std::mutex> lk(mu);
                cv.wait(lk, [&] { return ready.count(next_write) || (done_submitting && next_write == submitted); });
                if (!ready.count(next_write)) return;
                u = std::move(ready[next_write]);
                ready.erase(next_write);
                skip = !err.empty();
            }
            try {
                for (auto*& r : u->recs) {
                    if (!skip) w.write(r);
                    bcf_destroy(r);
                    r = nullptr;
                }
            } catch (const std::exception& ex) {
                for (auto* r : u->recs)
                    if (r) bcf_destroy(r);
                std::lock_guard<std::mutex> lk(mu);
                if (err.empty()) err = ex.what();
            }
            {
                std::lock_guard<std::mutex> lk(mu);
                ++next_write;
            }
            slots.release();
            cv.notify_all();
        }
    });

    uint64_t done_len = 0;
    ui::Progress bar("write", (ref.total_len + 999) / 1000, "kb", opt.progress && opt.verbose >= 2);
    try {
        for (int c = 0; c < int(ref.contigs.size()); ++c) {
            const uint32_t L = uint32_t(ref.contigs[c].seq.size());
            const uint32_t nb = (L + kBlockSize - 1) / kBlockSize;
            for (uint32_t blk = 0; blk < nb; ++blk) {
                {
                    std::lock_guard<std::mutex> lk(mu);
                    if (!err.empty()) throw Error(err);
                }
                Timer td;
                auto ctx = decode_block_all(samples, c, blk, L, pool);
                st.decode_seconds += td.seconds();
                // 顺序扫描翻转列表，得到每个单元起点的判定状态快照
                std::vector<uint8_t> state(N, 0);
                for (uint32_t u0 = ctx->b0; u0 < ctx->b1; u0 += unit_len) {
                    uint32_t u1 = std::min(ctx->b1, u0 + unit_len);
                    auto snap = std::make_shared<std::vector<uint8_t>>(state);
                    for (uint32_t p = u0; p < u1; ++p) {
                        uint32_t k = p - ctx->b0;
                        for (uint32_t i = ctx->tog_off[k]; i < ctx->tog_off[k + 1]; ++i) state[ctx->tog[i]] ^= 1;
                    }
                    slots.acquire();
                    uint64_t seqno = submitted++;
                    pool.submit([&, ctx, snap, u0, u1, seqno](int) {
                        auto out = std::make_unique<UnitOut>();
                        try {
                            RecordBuilder rb(ref, w.hdr(), w.id_pass, opt.mode, N, opt.ploidy);
                            rb.run(*ctx, u0, u1, std::move(*snap), *out);
                        } catch (const std::exception& ex) {
                            std::lock_guard<std::mutex> lk(mu);
                            if (err.empty()) err = ex.what();
                        }
                        positions += out->positions;
                        {
                            std::lock_guard<std::mutex> lk(mu);
                            ready[seqno] = std::move(out);
                        }
                        cv.notify_all();
                    });
                }
                done_len += ctx->b1 - ctx->b0;
                bar.update(done_len / 1000);
            }
        }
    } catch (const std::exception& ex) {
        std::lock_guard<std::mutex> lk(mu);
        if (err.empty()) err = ex.what();
    }
    {
        std::lock_guard<std::mutex> lk(mu);
        done_submitting = true;
    }
    cv.notify_all();
    writer.join();
    pool.wait_idle();
    if (err.empty()) bar.finish();
    for (auto& kv : ready)
        for (auto* r : kv.second->recs) bcf_destroy(r);
    if (!err.empty()) fail("%s", err.c_str());
    st.records = w.records();
    st.positions = positions;
    st.seconds = timer.seconds();
}

}  // namespace f2v
