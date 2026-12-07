#include "genotype/call_builder.hpp"

#include <algorithm>

#include "utils/common.hpp"

namespace f2v {

namespace {

std::vector<Interval> normalize(std::vector<Interval> v) {
    std::sort(v.begin(), v.end(), [](const Interval& x, const Interval& y) { return x.s < y.s; });
    std::vector<Interval> out;
    for (auto& x : v) {
        if (x.s >= x.e) continue;
        if (!out.empty() && out.back().e >= x.s) out.back().e = std::max(out.back().e, x.e);
        else out.push_back(x);
    }
    return out;
}

// 有序区间集合求差：a − b（两者均已排序合并）
std::vector<Interval> subtract(const std::vector<Interval>& a, const std::vector<Interval>& b) {
    std::vector<Interval> out;
    size_t j = 0;
    for (auto& c : a) {
        uint32_t cur = c.s;
        while (j < b.size() && b[j].e <= cur) ++j;
        size_t k = j;
        while (k < b.size() && b[k].s < c.e) {
            if (b[k].s > cur) out.push_back({cur, b[k].s});
            cur = std::max(cur, b[k].e);
            ++k;
        }
        if (cur < c.e) out.push_back({cur, c.e});
    }
    return out;
}

bool contains(const std::vector<Interval>& iv, uint32_t p) {
    auto it = std::upper_bound(iv.begin(), iv.end(), p, [](uint32_t v, const Interval& x) { return v < x.s; });
    return it != iv.begin() && p < std::prev(it)->e;
}

}  // namespace

CallBuilder::CallBuilder(const Reference& ref, SampleStats& st) : ref_(ref), st_(st), c_(ref.contigs.size()) {}

void CallBuilder::cover(int rid, uint32_t s, uint32_t e) {
    if (s < e) c_[rid].cov.push_back({s, e});
}

void CallBuilder::remove(int rid, uint32_t s, uint32_t e) {
    if (s < e) c_[rid].rm.push_back({s, e});
}

void CallBuilder::junction_unknown(int rid, uint32_t p) { c_[rid].jb.push_back(p); }

void CallBuilder::variant(int rid, uint32_t pos, std::string r, std::string a) {
    Contig& cb = c_[rid];
    while (r.size() > 1 && a.size() > 1 && r.back() == a.back()) r.pop_back(), a.pop_back();
    while (r.size() > 1 && a.size() > 1 && r[0] == a[0]) r.erase(0, 1), a.erase(0, 1), ++pos;
    if (r.size() == a.size()) {
        for (size_t i = 0; i < r.size(); ++i)
            if (r[i] != a[i]) {
                Event e;
                e.pos = pos + uint32_t(i);
                e.kind = kEvSnp;
                e.base = a[i];
                cb.ev.push_back(e);
                ++st_.n_snp;
            }
        return;
    }
    Event e;
    e.pos = pos;
    e.kind = kEvAnchor;
    e.base = a[0];
    e.span = uint32_t(r.size());
    e.allele = a;
    cb.ev.push_back(e);
    ++st_.n_indel;
    for (size_t j = 1; j < r.size(); ++j) {
        Event d;
        d.pos = pos + uint32_t(j);
        d.kind = kEvDeleted;
        cb.ev.push_back(d);
        ++st_.n_deleted_bp;
    }
}

void CallBuilder::finish(SampleCalls& sc, const char* empty_msg) {
    const size_t nc = ref_.contigs.size();
    sc.contigs.assign(nc, ContigCalls());
    uint64_t called_total = 0;
    for (size_t ci = 0; ci < nc; ++ci) {
        Contig& c = c_[ci];
        const std::string& seq = ref_.contigs[ci].seq;
        const uint32_t L = uint32_t(seq.size());
        std::vector<Interval> rm = c.rm;
        for (uint32_t p = 0; p < L;) {
            if (is_acgt(seq[p])) { ++p; continue; }
            uint32_t q = p;
            while (q < L && !is_acgt(seq[q])) ++q;
            rm.push_back({p, q});
            p = q;
        }
        rm = normalize(rm);
        std::vector<Interval> called = subtract(normalize(c.cov), rm);
        std::stable_sort(c.ev.begin(), c.ev.end(), [](const Event& a, const Event& b) { return a.pos < b.pos; });
        // 锚定事件所覆盖的区间必须完整可判定，否则锚点与删除位点一并作缺失
        std::vector<Interval> drop;
        for (auto& e : c.ev)
            if (e.kind == kEvAnchor)
                for (uint32_t p = e.pos; p < e.pos + e.span; ++p)
                    if (!contains(called, p)) {
                        drop.push_back({e.pos, e.pos + e.span});
                        break;
                    }
        if (!drop.empty()) called = subtract(called, normalize(drop));
        ContigCalls& cc = sc.contigs[ci];
        cc.called = called;
        for (auto& e : c.ev)
            if (contains(called, e.pos)) cc.events.push_back(std::move(e));
        for (auto& iv : called) {
            cc.jbreak.push_back(iv.e - 1);
            called_total += iv.e - iv.s;
        }
        for (uint32_t p : c.jb)
            if (contains(called, p)) cc.jbreak.push_back(p);
        std::sort(cc.jbreak.begin(), cc.jbreak.end());
        cc.jbreak.erase(std::unique(cc.jbreak.begin(), cc.jbreak.end()), cc.jbreak.end());
    }
    st_.called_bp = called_total;
    st_.missing_bp = ref_.total_len - called_total;
    st_.ambiguous_bp = 0;
    if (called_total == 0) {
        sc.status = SampleStatus::kNoAlignment;
        sc.message = empty_msg;
    }
}

}  // namespace f2v
