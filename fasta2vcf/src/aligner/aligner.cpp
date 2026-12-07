#include "aligner/aligner.hpp"

#include <cstdlib>
#include <cstring>

#include "minimap.h"
#include "utils/common.hpp"

namespace f2v {

namespace {
char comp(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}
std::string revcomp(const std::string& s, size_t b, size_t e) {
    std::string r(e - b, 'N');
    for (size_t i = 0; i < e - b; ++i) r[i] = comp(s[e - 1 - i]);
    return r;
}
}  // namespace

Aligner::ThreadBuf::ThreadBuf() : a(mm_tbuf_init()), b(mm_tbuf_init()) {}
Aligner::ThreadBuf::~ThreadBuf() {
    mm_tbuf_destroy(a);
    mm_tbuf_destroy(b);
}

Aligner::Aligner(const Reference& ref, const AlignerParams& p) : ref_(ref), p_(p) {
    Timer t;
    mm_verbose = 1;
    mm_idxopt_t iopt;
    mm_mapopt_t mopt;
    mm_set_opt(0, &iopt, &mopt);
    if (mm_set_opt(p.preset.c_str(), &iopt, &mopt) < 0) fail("unknown minimap2 preset: %s", p.preset.c_str());
    if (p.k > 0) iopt.k = short(p.k);
    if (p.w > 0) iopt.w = short(p.w);
    mopt.flag |= MM_F_CIGAR;
    if (mm_check_opt(&iopt, &mopt) < 0) fail("invalid minimap2 options");

    std::vector<const char*> seqs, names;
    for (auto& c : ref.contigs) seqs.push_back(c.seq.c_str()), names.push_back(c.name.c_str());
    mm_idx_t* ia = mm_idx_str(iopt.w, iopt.k, iopt.flag & MM_I_HPC, iopt.bucket_bits, int(seqs.size()), seqs.data(), names.data());
    if (!ia) fail("failed to build minimap2 index");
    idx_a_ = ia;
    auto* ma = new mm_mapopt_t(mopt);
    mm_mapopt_update(ma, ia);
    mopt_a_ = ma;

    std::vector<std::string> bnames;
    for (size_t i = 0; i < ref.contigs.size(); ++i) {
        const auto& c = ref.contigs[i];
        if (!c.circular) continue;
        uint32_t h = rot_shift(uint32_t(c.seq.size()));
        b_seq_.push_back(c.seq.substr(h) + c.seq.substr(0, h));
        bnames.push_back(c.name + "#rotated");
        b_rid_.push_back(int(i));
    }
    if (!b_seq_.empty()) {
        std::vector<const char*> bs, bn;
        for (size_t i = 0; i < b_seq_.size(); ++i) bs.push_back(b_seq_[i].c_str()), bn.push_back(bnames[i].c_str());
        mm_idx_t* ib = mm_idx_str(iopt.w, iopt.k, iopt.flag & MM_I_HPC, iopt.bucket_bits, int(bs.size()), bs.data(), bn.data());
        if (!ib) fail("failed to build rotated minimap2 index");
        idx_b_ = ib;
        auto* mb = new mm_mapopt_t(mopt);
        mm_mapopt_update(mb, ib);
        mopt_b_ = mb;
    }
    Hasher h;
    h.add(p.preset).add_u64(uint64_t(iopt.k)).add_u64(uint64_t(iopt.w)).add_u64(uint64_t(p.end_rescue));
    h.add(std::string(MM_VERSION));
    params_fp_ = h.value();
    index_sec_ = t.seconds();
}

Aligner::~Aligner() {
    if (idx_a_) mm_idx_destroy(static_cast<mm_idx_t*>(idx_a_));
    if (idx_b_) mm_idx_destroy(static_cast<mm_idx_t*>(idx_b_));
    delete static_cast<mm_mapopt_t*>(mopt_a_);
    delete static_cast<mm_mapopt_t*>(mopt_b_);
}


namespace {

// 将比对裁剪到参考窗口 [lo, hi)（比对自身坐标系），切点只落在匹配列上；返回 false 表示窗口内无比对
bool trim_to_window(RawAlignment& a, uint32_t lo, uint32_t hi) {
    if (a.rs >= lo && a.re <= hi) return true;
    std::vector<uint32_t> nc;
    uint32_t r = a.rs, q = 0, ns = 0, nqs = 0, nre = 0, nqe = 0;
    bool started = false;
    for (uint32_t c : a.cigar) {
        uint32_t len = c >> 4, op = c & 0xf;
        bool m = op == 0 || op == 7 || op == 8;
        if (m) {
            uint32_t s0 = started ? r : std::max(r, lo);
            uint32_t e0 = std::min(r + len, hi);
            if (s0 < e0) {
                if (!started) started = true, ns = s0, nqs = q + (s0 - r);
                nc.push_back((e0 - s0) << 4 | op);
                nre = e0, nqe = q + (e0 - r);
            }
            r += len, q += len;
            if (r >= hi) break;
        } else if (op == 1) {
            if (started) nc.push_back(c);
            q += len;
        } else if (op == 2) {
            if (started) nc.push_back(c);
            r += len;
            if (r >= hi) break;
        }
    }
    while (!nc.empty() && !((nc.back() & 0xf) == 0 || (nc.back() & 0xf) == 7 || (nc.back() & 0xf) == 8)) nc.pop_back();
    if (nc.empty()) return false;
    a.qseq = a.qseq.substr(nqs, nqe - nqs);
    a.rs = ns, a.re = nre;
    a.cigar.swap(nc);
    a.qpre_len = a.qsuf_len = 0;
    a.qpre_tail.clear(), a.qsuf_head.clear();
    return true;
}

}  // namespace

void Aligner::collect(const void* idx_v, bool rotated, const std::string& seq, const std::string& name,
                      mm_tbuf_s* tb, const void* mopt_v, std::vector<RawAlignment>& out) const {
    const mm_mapopt_t* mopt = static_cast<const mm_mapopt_t*>(mopt_v);
    const mm_idx_t* idx = static_cast<const mm_idx_t*>(idx_v);
    int n_reg = 0;
    mm_reg1_t* regs = mm_map(idx, int(seq.size()), seq.c_str(), &n_reg, tb, mopt, name.c_str());
    const size_t K = size_t(p_.end_rescue);
    const size_t qlen = seq.size();
    for (int j = 0; j < n_reg; ++j) {
        mm_reg1_t* r = &regs[j];
        if (r->p) {
            RawAlignment a;
            a.rid = rotated ? b_rid_[r->rid] : r->rid;
            a.rotated = rotated;
            a.rs = uint32_t(r->rs);
            a.re = uint32_t(r->re);
            a.mapq = r->mapq;
            a.primary = r->id == r->parent;
            a.cigar.assign(r->p->cigar, r->p->cigar + r->p->n_cigar);
            size_t qs = size_t(r->qs), qe = size_t(r->qe);
            if (!r->rev) {
                a.qseq = seq.substr(qs, qe - qs);
                a.qpre_len = uint32_t(qs);
                a.qpre_tail = seq.substr(qs - std::min(K, qs), std::min(K, qs));
                a.qsuf_len = uint32_t(qlen - qe);
                a.qsuf_head = seq.substr(qe, std::min(K, qlen - qe));
            } else {
                a.qseq = revcomp(seq, qs, qe);
                a.qpre_len = uint32_t(qlen - qe);
                a.qpre_tail = revcomp(seq, qe, qe + std::min(K, qlen - qe));
                a.qsuf_len = uint32_t(qs);
                a.qsuf_head = revcomp(seq, qs - std::min(K, qs), qs);
            }
            out.push_back(std::move(a));
        }
        free(r->p);
    }
    free(regs);
}

void Aligner::map(const std::string& seq, const std::string& name, ThreadBuf& tb, std::vector<RawAlignment>& out) const {
    size_t n0 = out.size();
    collect(idx_a_, false, seq, name, tb.a, mopt_a_, out);
    if (!idx_b_) return;
    // 触及环状 contig 原点附近的查询序列，再比对到旋转副本，以获得跨原点的连续比对。
    // 若查询本身是从原点附近起止的完整环状序列（如常规 mtDNA FASTA），原点同时位于查询两端，
    // 将查询也旋转半圈后比对，使原点附近（含该处 indel）位于比对中段而不被截断。
    bool near_origin = false, full_circle = false;
    const size_t qlen = seq.size();
    for (size_t i = n0; i < out.size(); ++i) {
        const auto& a = out[i];
        const auto& c = ref_.contigs[a.rid];
        if (!c.circular || !a.primary) continue;
        uint32_t L = uint32_t(c.seq.size());
        uint32_t M = std::min<uint32_t>(L / 4, 10000);
        if (a.rs < M || a.re + M > L) near_origin = true;
        if (a.rs < M && a.re + M > L && a.qpre_len < M && a.qsuf_len < M && qlen >= L / 2) full_circle = true;
    }
    if (full_circle) {
        size_t h = qlen / 2;
        std::string rq = seq.substr(h) + seq.substr(0, h);
        collect(idx_b_, true, rq, name, tb.b, mopt_b_, out);
        // 两条近全长比对各保留远离自身末端的中间一半（两侧各留重叠），合起来覆盖整个环：
        // 原始比对窗口 [L/4-O, 3L/4+O) 与旋转比对的同一窗口（旋转坐标）恰好互补并在两处重叠
        std::vector<RawAlignment> kept;
        for (size_t i = n0; i < out.size(); ++i) {
            RawAlignment& a = out[i];
            const auto& c = ref_.contigs[a.rid];
            if (c.circular && a.primary) {
                uint32_t L = uint32_t(c.seq.size());
                uint32_t O = std::min<uint32_t>(1000, L / 8);
                if (!trim_to_window(a, L / 4 - O, 3 * (L / 4) + O)) continue;
            }
            kept.push_back(std::move(a));
        }
        out.resize(n0);
        for (auto& a : kept) out.push_back(std::move(a));
    } else if (near_origin) {
        collect(idx_b_, true, seq, name, tb.b, mopt_b_, out);
    }
}

}  // namespace f2v
