#include "genotype/haplotype.hpp"

#include <algorithm>

#include "utils/common.hpp"

namespace f2v {

uint32_t rot_shift(uint32_t len) { return len / 2; }

namespace {

// 比对所用索引序列的字符访问：旋转副本按偏移取模映射回原参考。
struct RefView {
    const std::string* s;
    uint32_t L, shift;
    char at(uint32_t i) const {
        uint32_t j = i + shift;
        if (j >= L) j -= L;
        return (*s)[j];
    }
};

struct Op {
    uint8_t t;      // 0=M 1=I 2=D
    uint32_t len;
};

// 样本在一个参考位点上相对参考的差异：base 为样本碱基（'-' 表示该参考碱基被删除），
// ins 为紧随该位点之后插入的序列；missing 表示该位点不可判定（查询为 N 等）。
struct Diff {
    uint32_t pos;
    char base;
    bool missing;
    std::string ins;
};

struct Piece {
    uint32_t s, e;
};

struct ProcAln {
    std::vector<Piece> pieces;   // 原参考坐标下的覆盖区间（跨越环状原点时为两段）
    bool wrap = false;           // 连续观测了 L-1 与 0 之间的连接
    std::vector<Diff> diffs;     // 原参考坐标，按位置排序
};

bool cigar_to_ops(const std::vector<uint32_t>& cigar, std::vector<Op>& ops) {
    ops.clear();
    for (uint32_t c : cigar) {
        uint32_t len = c >> 4, op = c & 0xf;
        uint8_t t;
        if (op == 0 || op == 7 || op == 8) t = 0;
        else if (op == 1) t = 1;
        else if (op == 2) t = 2;
        else return false;
        if (len == 0) continue;
        if (!ops.empty() && ops.back().t == t) ops.back().len += len;
        else ops.push_back({t, len});
    }
    return !ops.empty();
}

// 将每个 indel 在其前方的完全匹配列中尽量左移（保持至少一个锚定匹配列），
// 使同一 indel 在不同样本中获得一致的坐标，等价于 VCF 左对齐规范化。
void left_align(std::vector<Op>& ops, const RefView& ref, const std::string& q, uint32_t rs) {
    uint32_t r = rs, qi = 0;
    for (size_t i = 0; i < ops.size(); ++i) {
        Op& op = ops[i];
        if (op.t != 0 && i > 0 && i + 1 < ops.size() && ops[i - 1].t == 0 && ops[i + 1].t == 0) {
            while (ops[i - 1].len >= 2) {
                char pr = ref.at(r - 1), pq = q[qi - 1];
                if (pr != pq || !is_acgt(pr)) break;    // 前一列须为确定碱基的匹配
                char last = op.t == 2 ? ref.at(r + op.len - 1) : q[qi + op.len - 1];
                if (last != pr) break;
                --r, --qi;
                --ops[i - 1].len;
                ++ops[i + 1].len;
            }
        }
        if (op.t == 0) r += op.len, qi += op.len;
        else if (op.t == 1) qi += op.len;
        else r += op.len;
    }
}

// 处理一条比对：过滤、末端补救、左对齐、提取差异并换算到原参考坐标。
bool process_alignment(const RefContig& rc, const RawAlignment& a, const GenotypeParams& gp, ProcAln& out,
                       SampleStats& st) {
    const uint32_t L = uint32_t(rc.seq.size());
    if (!a.primary) return false;
    ++st.aln_total;
    if (a.mapq < gp.min_mapq) { ++st.aln_low_mapq; return false; }
    std::vector<Op> ops;
    if (!cigar_to_ops(a.cigar, ops)) return false;
    RefView ref{&rc.seq, L, a.rotated ? rot_shift(L) : 0u};
    uint32_t rs = a.rs, re = a.re;
    // 去除首尾的空位操作（正常比对不会出现）
    uint32_t qb = 0, qe = uint32_t(a.qseq.size());
    while (!ops.empty() && ops.front().t != 0) {
        if (ops.front().t == 1) qb += ops.front().len; else rs += ops.front().len;
        ops.erase(ops.begin());
    }
    while (!ops.empty() && ops.back().t != 0) {
        if (ops.back().t == 1) qe -= ops.back().len; else re -= ops.back().len;
        ops.pop_back();
    }
    if (ops.empty() || qe <= qb || re <= rs) return false;
    std::string q = a.qseq.substr(qb, qe - qb);
    bool pre_ok = qb == 0, suf_ok = qe == a.qseq.size();

    // 线性参考两端的无空位补救：比对在参考起点/终点前被局部比对截断，且未比对的查询
    // 片段与参考末端等长（查询同样到达其末端）时，按无空位比对补回这些列。
    if (!rc.circular && !a.rotated && gp.end_rescue > 0) {
        uint32_t K = uint32_t(gp.end_rescue);
        auto mism = [&](const std::string& qs, uint32_t r0) {
            uint32_t m = 0;
            for (uint32_t i = 0; i < qs.size(); ++i)
                if (qs[i] != 'N' && qs[i] != ref.at(r0 + i)) ++m;
            return m;
        };
        uint32_t k = rs;
        if (pre_ok && k > 0 && k <= K && a.qpre_len == k && a.qpre_tail.size() == k && mism(a.qpre_tail, 0) <= 1 + k / 10) {
            q = a.qpre_tail + q;
            ops.front().len += k;
            rs = 0;
        }
        k = L - re;
        if (suf_ok && k > 0 && k <= K && a.qsuf_len == k && a.qsuf_head.size() == k && mism(a.qsuf_head, re) <= 1 + k / 10) {
            q += a.qsuf_head;
            ops.back().len += k;
            re = L;
        }
    }

    // 一致性：匹配列 / 全部比对列
    uint64_t cols = 0, matches = 0;
    {
        uint32_t r = rs, qi = 0;
        for (auto& op : ops) {
            cols += op.len;
            if (op.t == 0) {
                for (uint32_t k = 0; k < op.len; ++k)
                    if (q[qi + k] == ref.at(r + k) && is_acgt(q[qi + k])) ++matches;
                r += op.len, qi += op.len;
            } else if (op.t == 1) qi += op.len;
            else r += op.len;
        }
        if (r != re || qi != q.size()) return false;   // CIGAR 与区间不一致
    }
    if (cols == 0 || double(matches) / double(cols) < gp.min_identity) { ++st.aln_low_identity; return false; }
    if (int64_t(re - rs) < gp.min_aln_len) { ++st.aln_short; return false; }

    left_align(ops, ref, q, rs);

    std::vector<Diff>& d = out.diffs;
    d.clear();
    uint32_t r = rs, qi = 0;
    for (auto& op : ops) {
        if (op.t == 0) {
            for (uint32_t k = 0; k < op.len; ++k, ++r, ++qi) {
                char qc = q[qi];
                if (qc == 'N') d.push_back({r, 'N', true, {}});
                else if (qc != ref.at(r)) d.push_back({r, qc, false, {}});
            }
        } else if (op.t == 1) {
            uint32_t p = r - 1;
            if (d.empty() || d.back().pos != p) d.push_back({p, q[qi - 1], q[qi - 1] == 'N', {}});
            d.back().ins.append(q, qi, op.len);
            if (d.back().ins.find('N') != std::string::npos) d.back().missing = true;
            qi += op.len;
        } else {
            for (uint32_t k = 0; k < op.len; ++k, ++r) d.push_back({r, '-', false, {}});
        }
    }

    out.pieces.clear();
    out.wrap = false;
    if (!a.rotated) {
        out.pieces.push_back({rs, re});
    } else {
        uint32_t sh = rot_shift(L);
        uint32_t s0 = (rs + sh) % L, len = re - rs;
        if (uint64_t(s0) + len <= L) {
            out.pieces.push_back({s0, s0 + len});
        } else {
            out.pieces.push_back({0, uint32_t(uint64_t(s0) + len - L)});
            out.pieces.push_back({s0, L});
            out.wrap = true;
        }
        size_t cut = d.size();
        for (size_t i = 0; i < d.size(); ++i) {
            d[i].pos = (d[i].pos + sh) % L;
            if (i > 0 && cut == d.size() && d[i].pos < d[i - 1].pos) cut = i;
        }
        std::rotate(d.begin(), d.begin() + cut, d.end());
    }
    ++st.aln_used;
    return true;
}

const Diff* find_diff(const ProcAln& a, uint32_t pos) {
    auto it = std::lower_bound(a.diffs.begin(), a.diffs.end(), pos, [](const Diff& x, uint32_t p) { return x.pos < p; });
    return it != a.diffs.end() && it->pos == pos ? &*it : nullptr;
}

// 该比对是否连续观测了 pos 与下一位点之间的连接
bool observes_junction(const ProcAln& a, uint32_t pos, uint32_t L) {
    for (auto& pc : a.pieces) {
        if (pos >= pc.s && pos < pc.e) {
            if (pos + 1 < pc.e) return true;
            return pos == L - 1 && a.wrap;
        }
    }
    return false;
}

bool in_intervals(const std::vector<Interval>& iv, uint32_t p) {
    auto it = std::upper_bound(iv.begin(), iv.end(), p, [](uint32_t x, const Interval& y) { return x < y.s; });
    if (it == iv.begin()) return false;
    --it;
    return p < it->e;
}

void push_interval(std::vector<Interval>& iv, uint32_t s, uint32_t e) {
    if (s >= e) return;
    if (!iv.empty() && iv.back().e >= s) iv.back().e = std::max(iv.back().e, e);
    else iv.push_back({s, e});
}

void resolve_contig(const RefContig& rc, std::vector<ProcAln>& alns, ContigCalls& cc, SampleStats& st) {
    const uint32_t L = uint32_t(rc.seq.size());
    cc = ContigCalls();
    std::vector<Interval> covered;
    std::vector<Diff> fd;                 // 解析后的差异
    std::vector<Interval> removed;        // 不可判定位点
    std::vector<uint32_t> jb_cand;
    bool wrap_observed = false;

    // 按比对区间端点切分出覆盖集合恒定的基本片段
    struct Bp { uint32_t pos; int start; int aln; };
    std::vector<Bp> bps;
    for (int i = 0; i < int(alns.size()); ++i)
        for (auto& pc : alns[i].pieces) bps.push_back({pc.s, 1, i}), bps.push_back({pc.e, 0, i});
    std::sort(bps.begin(), bps.end(), [](const Bp& x, const Bp& y) { return x.pos < y.pos || (x.pos == y.pos && x.start < y.start); });

    std::vector<int> active, prev_cover, first_cover;
    uint32_t prev_end = UINT32_MAX;
    uint64_t ambiguous = 0, conflict = 0;
    std::vector<const Diff*> dv;
    for (size_t i = 0; i < bps.size();) {
        uint32_t pos = bps[i].pos;
        for (; i < bps.size() && bps[i].pos == pos; ++i) {
            if (bps[i].start) active.push_back(bps[i].aln);
            else active.erase(std::find(active.begin(), active.end(), bps[i].aln));
        }
        if (active.empty() || i == bps.size()) { continue; }
        uint32_t seg_e = bps[i].pos;
        if (seg_e <= pos) continue;
        std::vector<int> cover = active;
        std::sort(cover.begin(), cover.end());
        push_interval(covered, pos, seg_e);
        if (pos == 0) first_cover = cover;
        // 片段边界处的连接：前后两片段若无共同比对，则该连接未被连续观测
        if (prev_end == pos) {
            bool shared = false;
            for (int x : cover)
                if (std::binary_search(prev_cover.begin(), prev_cover.end(), x) && observes_junction(alns[x], pos - 1, L)) {
                    shared = true;
                    break;
                }
            if (!shared) jb_cand.push_back(pos - 1);
        }
        if (cover.size() == 1) {
            const ProcAln& a = alns[cover[0]];
            auto it = std::lower_bound(a.diffs.begin(), a.diffs.end(), pos, [](const Diff& x, uint32_t p) { return x.pos < p; });
            for (; it != a.diffs.end() && it->pos < seg_e; ++it) {
                if (it->missing) { push_interval(removed, it->pos, it->pos + 1); ++ambiguous; }
                else fd.push_back(*it);
            }
        } else {
            // 多条比对重叠：逐位点比较样本序列，一致则采纳，不一致标记为缺失
            std::vector<uint32_t> poss;
            for (int ai : cover) {
                const ProcAln& a = alns[ai];
                auto it = std::lower_bound(a.diffs.begin(), a.diffs.end(), pos, [](const Diff& x, uint32_t p) { return x.pos < p; });
                for (; it != a.diffs.end() && it->pos < seg_e; ++it) poss.push_back(it->pos);
            }
            std::sort(poss.begin(), poss.end());
            poss.erase(std::unique(poss.begin(), poss.end()), poss.end());
            for (uint32_t p : poss) {
                char rb = rc.seq[p];
                bool miss = false, bad = false;
                char base = 0;
                const std::string* ins = nullptr;
                bool ins_set = false;
                static const std::string kEmpty;
                for (int ai : cover) {
                    const Diff* df = find_diff(alns[ai], p);
                    if (df && df->missing) { miss = true; break; }
                    char b = df ? df->base : rb;
                    if (base == 0) base = b;
                    else if (b != base) bad = true;
                    if (observes_junction(alns[ai], p, L)) {
                        const std::string* s = df ? &df->ins : &kEmpty;
                        if (!ins_set) ins = s, ins_set = true;
                        else if (*s != *ins) bad = true;
                    }
                }
                if (miss) { push_interval(removed, p, p + 1); ++ambiguous; continue; }
                if (bad) { push_interval(removed, p, p + 1); ++conflict; continue; }
                std::string insv = ins_set ? *ins : std::string();
                if (base != rb || !insv.empty()) fd.push_back({p, base, false, insv});
            }
        }
        prev_cover = cover;
        prev_end = seg_e;
    }
    // 环状参考：L-1 与 0 之间的连接仅由跨原点的连续比对观测
    if (rc.circular && prev_end == L && !first_cover.empty()) {
        for (int x : prev_cover)
            if (std::binary_search(first_cover.begin(), first_cover.end(), x) && alns[x].wrap) wrap_observed = true;
    }

    // 参考中的非 ACGT 位点不可判定
    for (uint32_t p = 0; p < L;) {
        if (is_acgt(rc.seq[p])) { ++p; continue; }
        uint32_t q = p;
        while (q < L && !is_acgt(rc.seq[q])) ++q;
        // 与 removed 合并需保持有序：先收集，后统一排序合并
        removed.push_back({p, q});
        p = q;
    }
    std::sort(removed.begin(), removed.end(), [](const Interval& x, const Interval& y) { return x.s < y.s; });
    std::vector<Interval> rm;
    for (auto& x : removed) push_interval(rm, x.s, x.e);

    // called = covered − rm
    {
        size_t j = 0;
        for (auto& c : covered) {
            uint32_t cur = c.s;
            while (j < rm.size() && rm[j].e <= cur) ++j;
            size_t k = j;
            while (k < rm.size() && rm[k].s < c.e) {
                if (rm[k].s > cur) cc.called.push_back({cur, rm[k].s});
                cur = std::max(cur, rm[k].e);
                ++k;
            }
            if (cur < c.e) cc.called.push_back({cur, c.e});
        }
    }
    auto called = [&](uint32_t p) { return in_intervals(cc.called, p); };

    // 去掉落在不可判定位点上的差异
    {
        std::vector<Diff> keep;
        keep.reserve(fd.size());
        for (auto& x : fd)
            if (called(x.pos)) keep.push_back(std::move(x));
        fd.swap(keep);
    }

    // 连接未观测的位点：仅来自比对覆盖的端点；不可判定位点两侧的连接仍由比对连续观测
    for (auto& iv : covered) {
        uint32_t p = iv.e - 1;
        if (!called(p)) continue;
        if (iv.e < L) cc.jbreak.push_back(p);
        else if (!(rc.circular && wrap_observed && called(0))) cc.jbreak.push_back(p);
    }
    if (rc.circular && !wrap_observed && called(L - 1)) cc.jbreak.push_back(L - 1);
    for (uint32_t p : jb_cand)
        if (p + 1 < L && called(p) && called(p + 1)) cc.jbreak.push_back(p);
    std::sort(jb_cand.begin(), jb_cand.end());
    std::sort(cc.jbreak.begin(), cc.jbreak.end());
    cc.jbreak.erase(std::unique(cc.jbreak.begin(), cc.jbreak.end()), cc.jbreak.end());

    // 由逐位点差异构建事件
    auto diff_at = [&](uint32_t p) -> const Diff* {
        auto it = std::lower_bound(fd.begin(), fd.end(), p, [](const Diff& x, uint32_t v) { return x.pos < v; });
        return it != fd.end() && it->pos == p ? &*it : nullptr;
    };
    std::vector<uint32_t> anchors;
    std::vector<Event>& ev = cc.events;
    for (size_t i = 0; i < fd.size();) {
        if (fd[i].base != '-') { ++i; continue; }
        size_t j = i;
        while (j + 1 < fd.size() && fd[j + 1].base == '-' && fd[j + 1].pos == fd[j].pos + 1) ++j;
        uint32_t r0 = fd[i].pos, r1 = fd[j].pos;
        for (size_t k = i; k <= j; ++k) {
            Event e;
            e.pos = fd[k].pos;
            e.kind = kEvDeleted;
            ev.push_back(e);
        }
        st.n_deleted_bp += r1 - r0 + 1;
        if (r0 > 0 && called(r0 - 1)) {
            const Diff* ad = diff_at(r0 - 1);
            if (!ad || ad->base != '-') {
                Event e;
                e.pos = r0 - 1;
                e.kind = kEvAnchor;
                e.base = ad ? ad->base : rc.seq[r0 - 1];
                e.allele.push_back(e.base);
                if (ad) e.allele += ad->ins;
                for (size_t k = i; k <= j; ++k) e.allele += fd[k].ins;
                e.span = 1 + (r1 - r0 + 1);
                bool known = r1 + 1 < L ? in_intervals(covered, r1 + 1) && !std::binary_search(jb_cand.begin(), jb_cand.end(), r1) : rc.circular;
                if (!known) e.flags |= kEvUnknown;
                ev.push_back(std::move(e));
                anchors.push_back(r0 - 1);
                ++st.n_indel;
            }
        }
        i = j + 1;
    }
    std::sort(anchors.begin(), anchors.end());
    for (auto& x : fd) {
        if (x.base == '-' || std::binary_search(anchors.begin(), anchors.end(), x.pos)) continue;
        Event e;
        e.pos = x.pos;
        e.base = x.base;
        if (!x.ins.empty()) {
            e.kind = kEvAnchor;
            e.allele.push_back(x.base);
            e.allele += x.ins;
            e.span = 1;
            ++st.n_indel;
        } else if (x.base != rc.seq[x.pos]) {
            e.kind = kEvSnp;
            ++st.n_snp;
        } else {
            continue;
        }
        ev.push_back(std::move(e));
    }
    std::sort(ev.begin(), ev.end(), [](const Event& x, const Event& y) { return x.pos < y.pos; });

    uint64_t called_bp = 0;
    for (auto& iv : cc.called) called_bp += iv.e - iv.s;
    st.called_bp += called_bp;
    st.missing_bp += L - called_bp;
    st.conflict_bp += conflict;
    st.ambiguous_bp += ambiguous;
}

}  // namespace

void build_sample_calls(const Reference& ref, const std::vector<RawAlignment>& alns, const GenotypeParams& gp,
                        SampleCalls& sc) {
    std::vector<std::vector<ProcAln>> per(ref.contigs.size());
    for (const auto& a : alns) {
        if (a.rid < 0 || a.rid >= int(ref.contigs.size())) continue;
        ProcAln pa;
        if (process_alignment(ref.contigs[a.rid], a, gp, pa, sc.stats)) per[a.rid].push_back(std::move(pa));
    }
    sc.contigs.assign(ref.contigs.size(), ContigCalls());
    for (size_t c = 0; c < ref.contigs.size(); ++c) resolve_contig(ref.contigs[c], per[c], sc.contigs[c], sc.stats);
    if (sc.stats.aln_used == 0) sc.status = SampleStatus::kNoAlignment;
}

}  // namespace f2v
