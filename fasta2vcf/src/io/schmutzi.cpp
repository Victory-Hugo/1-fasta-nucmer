#include "io/schmutzi.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <map>

#include "genotype/call_builder.hpp"
#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "utils/common.hpp"

namespace f2v {

namespace {

constexpr int kSepLine = 2;   // hts_getline 按行读取

enum SiteState : uint8_t { kAbsent = 0, kRef, kAlt, kDel, kLow };

struct InsLine {
    std::string base;
    double qual;
    long cov;
};

struct DelCall {
    uint32_t a, s, e;   // 锚点、删除段 [s, e]（0-based，闭区间）
};

struct InsCall {
    uint32_t a;
    std::string seq;
};

std::string field_upper_trim(const char* p, size_t n) {
    std::string s;
    for (size_t i = 0; i < n; ++i)
        if (!isspace((unsigned char)p[i])) s += char(toupper((unsigned char)p[i]));
    return s;
}

double to_double(const char* p, size_t n) {
    std::string s(p, n);
    char* end = nullptr;
    double v = strtod(s.c_str(), &end);
    return (end == s.c_str()) ? NAN : v;
}

long to_long0(const char* p, size_t n) {
    std::string s(p, n);
    char* end = nullptr;
    long v = strtol(s.c_str(), &end, 10);
    return (end == s.c_str() || *end) ? 0 : v;
}

bool acgt_str(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s)
        if (!is_acgt(c)) return false;
    return true;
}

}  // namespace

std::vector<Interval> parse_mask(const std::string& spec) {
    std::vector<Interval> out;
    for (auto& raw : split(spec, ',')) {
        std::string c = trim(raw);
        if (c.empty()) continue;
        size_t dash = c.find('-');
        char* e1 = nullptr;
        char* e2 = nullptr;
        long a = strtol(c.c_str(), &e1, 10), b = a;
        bool ok = e1 != c.c_str();
        if (dash != std::string::npos) {
            ok = ok && e1 == c.c_str() + dash;
            b = strtol(c.c_str() + dash + 1, &e2, 10);
            ok = ok && e2 != c.c_str() + dash + 1 && *e2 == 0;
        } else {
            ok = ok && *e1 == 0;
        }
        if (!ok || a < 1 || b < a) fail("invalid mask region '%s' (expected 1-based START-END or POS)", c.c_str());
        out.push_back({uint32_t(a - 1), uint32_t(b)});
    }
    return out;
}

void schmutzi_to_calls(const Reference& ref, const std::string& path, const SchmutziParams& sp, SampleCalls& sc) {
    if (ref.contigs.size() != 1)
        fail("schmutzi logs carry no contig name: the reference must contain exactly one sequence (has %zu)",
             ref.contigs.size());
    std::string seq = ref.contigs[0].seq;
    for (auto& ch : seq) ch = char(toupper((unsigned char)ch));
    const uint32_t L = uint32_t(seq.size());
    SampleStats& st = sc.stats;

    std::vector<uint8_t> state(L, kAbsent), masked(L, 0);
    std::vector<char> base(L, 0);
    for (auto& iv : parse_mask(sp.mask))
        for (uint32_t p = iv.s; p < std::min(iv.e, L); ++p) masked[p] = 1;
    std::map<uint32_t, std::vector<InsLine>> ins;

    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp) fail("cannot open schmutzi log: %s", path.c_str());
    kstring_t ks = {0, 0, nullptr};
    long lineno = 0;
    uint64_t mismatch = 0;
    std::string first_mismatch;
    auto close = [&]() {
        free(ks.s);
        hts_close(fp);
    };
    try {
        static const char* kHeader[] = {"pos", "refBase", "base", "qual", "avgmapq", "cov"};
        while (true) {
            int r = hts_getline(fp, kSepLine, &ks);
            if (r < -1) fail("read error in %s", path.c_str());
            if (r < 0) break;
            ++lineno;
            if (ks.l && ks.s[ks.l - 1] == '\r') ks.s[--ks.l] = 0;
            std::vector<std::pair<const char*, size_t>> f;
            {
                const char* b = ks.s;
                const char* e = ks.s + ks.l;
                while (true) {
                    const char* q = static_cast<const char*>(memchr(b, '\t', size_t(e - b)));
                    if (!q) { f.push_back({b, size_t(e - b)}); break; }
                    f.push_back({b, size_t(q - b)});
                    b = q + 1;
                }
            }
            if (lineno == 1) {
                bool ok = f.size() >= 6;
                for (int i = 0; ok && i < 6; ++i)
                    ok = f[i].second == strlen(kHeader[i]) && memcmp(f[i].first, kHeader[i], f[i].second) == 0;
                if (!ok)
                    fail("%s: not a schmutzi endoCaller log (header must start with "
                         "pos refBase base qual avgmapq cov)", path.c_str());
                continue;
            }
            if (ks.l == 0) continue;
            if (f.size() < 6) fail("%s:%ld: %zu columns (expected at least 6)", path.c_str(), lineno, f.size());
            std::string pos_s(f[0].first, f[0].second);
            std::string b = field_upper_trim(f[2].first, f[2].second);
            double qual = to_double(f[3].first, f[3].second);
            long cov = to_long0(f[5].first, f[5].second);
            bool is_ins = !pos_s.empty() && pos_s.back() == 'i';
            char* end = nullptr;
            long pos1 = strtol(pos_s.c_str(), &end, 10);
            if (end == pos_s.c_str() || (is_ins ? end != pos_s.c_str() + pos_s.size() - 1 : *end != 0) || pos1 < 0)
                fail("%s:%ld: invalid position '%s'", path.c_str(), lineno, pos_s.c_str());
            if (is_ins) {
                ++st.log_insertion_lines;
                if (pos1 > long(L)) fail("%s:%ld: insertion after %ld beyond reference length %u", path.c_str(), lineno, pos1, L);
                if (pos1 == 0) { ++st.log_ins_uncertain; continue; }   // 第一个碱基之前的插入无锚点
                ins[uint32_t(pos1 - 1)].push_back({b, qual, cov});
                continue;
            }
            if (pos1 < 1 || pos1 > long(L))
                fail("%s:%ld: position %ld outside the reference (1..%u)", path.c_str(), lineno, pos1, L);
            const uint32_t p = uint32_t(pos1 - 1);
            if (state[p] != kAbsent) fail("%s:%ld: position %ld appears twice", path.c_str(), lineno, pos1);
            ++st.log_sites;
            std::string rb = field_upper_trim(f[1].first, f[1].second);
            char rc = rb.size() == 1 ? rb[0] : 'N';
            if (rc != seq[p] && (is_acgt(rc) || is_acgt(seq[p]))) {
                if (!mismatch++) first_mismatch = std::to_string(pos1) + " (log " + rb + ", reference " + seq[p] + ")";
            }
            if (masked[p]) { state[p] = kLow; ++st.log_masked; continue; }
            if (!is_acgt(seq[p]) || !(qual >= sp.min_qual) || cov < sp.min_cov) { state[p] = kLow; continue; }
            if (b == "D") state[p] = kDel;
            else if (b.size() == 1 && is_acgt(b[0])) {
                state[p] = b[0] == seq[p] ? kRef : kAlt;
                base[p] = b[0];
            } else state[p] = kLow;
        }
    } catch (...) {
        close();
        throw;
    }
    close();
    if (lineno == 0) fail("%s: empty file", path.c_str());
    if (mismatch)
        fail("%s: refBase differs from the reference at %llu position(s), first at %s; "
             "the log was produced against another reference", path.c_str(), (unsigned long long)mismatch,
             first_mismatch.c_str());

    std::vector<uint8_t> used(L, 0);   // 已作为 indel 锚点
    auto callable_anchor = [&](uint32_t a) { return state[a] == kRef || state[a] == kAlt; };

    // 连续 D 合并为删除段
    std::vector<DelCall> dels;
    for (uint32_t p = 0; p < L;) {
        if (state[p] != kDel) { ++p; continue; }
        uint32_t s = p, e = p;
        while (e + 1 < L && state[e + 1] == kDel) ++e;
        p = e + 1;
        bool ins_conflict = false;
        uint32_t lo = s > 0 ? s - 1 : s;
        for (uint32_t q = lo; q <= e; ++q)
            if (ins.count(q)) ins_conflict = true;
        bool ok = s > 0 && callable_anchor(s - 1) && !used[s - 1] && !(e + 1 < L && !is_acgt(seq[e + 1]));
        if (ins_conflict) {
            // 同一连接上同时报告插入与删除：无法确定样本序列，锚点与删除段均作缺失
            for (uint32_t q = lo; q <= e; ++q) state[q] = kLow;
            st.conflict_bp += e - lo + 1;
            continue;
        }
        if (!ok) {
            for (uint32_t q = s; q <= e; ++q) state[q] = kLow;
            continue;
        }
        used[s - 1] = 1;
        dels.push_back({s - 1, s, e});
    }

    // 插入候选
    std::vector<InsCall> inss;
    std::vector<uint32_t> unknown;
    for (auto& [a, cand] : ins) {
        if (state[a] == kLow || state[a] == kAbsent) continue;   // 锚点本身缺失
        std::string s;
        double q = NAN;
        long cv = 0;
        bool certain = true;
        if (cand.size() == 1) {
            s = cand[0].base, q = cand[0].qual, cv = cand[0].cov;
        } else if (sp.insertion == InsertionPolicy::kConcat) {
            auto best = std::max_element(cand.begin(), cand.end(), [](const InsLine& x, const InsLine& y) { return x.qual < y.qual; });
            for (auto& c : cand) s += c.base;
            q = best->qual, cv = best->cov;
        } else if (sp.insertion == InsertionPolicy::kBest) {
            std::vector<InsLine> r = cand;
            std::stable_sort(r.begin(), r.end(), [](const InsLine& x, const InsLine& y) { return x.qual > y.qual; });
            if (r[0].qual == r[1].qual) certain = false;
            else s = r[0].base, q = r[0].qual, cv = r[0].cov;
        } else {
            certain = false;
        }
        if (certain && !(acgt_str(s) && q >= sp.min_qual && cv >= sp.min_cov)) certain = false;
        if (!certain || used[a]) {
            unknown.push_back(a);
            ++st.log_ins_uncertain;
            continue;
        }
        used[a] = 1;
        inss.push_back({a, s});
    }

    // 左移到最左等价位置：仅当经过的碱基都可靠判定为参考且未参与其它事件
    auto free_anchor = [&](uint32_t p) { return callable_anchor(p) && !used[p] && !ins.count(p); };
    for (auto& d : dels) {
        while (state[d.a] == kRef && d.a >= 1 && seq[d.a] == seq[d.e] && free_anchor(d.a - 1)) {
            state[d.e] = kRef;
            base[d.e] = seq[d.e];
            state[d.a] = kDel;
            used[d.a] = 0;
            --d.a, --d.s, --d.e;
            used[d.a] = 1;
        }
    }
    for (auto& in : inss) {
        while (state[in.a] == kRef && in.a >= 1 && seq[in.a] == in.seq.back() && free_anchor(in.a - 1)) {
            in.seq = std::string(1, seq[in.a]) + in.seq.substr(0, in.seq.size() - 1);
            used[in.a] = 0;
            --in.a;
            used[in.a] = 1;
        }
    }

    CallBuilder cb(ref, st);
    for (uint32_t p = 0; p < L; ++p) {
        switch (state[p]) {
            case kRef: cb.cover(0, p, p + 1); break;
            case kAlt:
                cb.cover(0, p, p + 1);
                if (!used[p]) cb.variant(0, p, std::string(1, seq[p]), std::string(1, base[p]));
                break;
            case kDel: cb.cover(0, p, p + 1); break;
            case kLow: cb.remove(0, p, p + 1); ++st.log_lowconf; break;
            default: break;
        }
    }
    for (auto& d : dels) {
        char ab = state[d.a] == kAlt ? base[d.a] : seq[d.a];
        cb.variant(0, d.a, seq.substr(d.a, d.e - d.a + 1), std::string(1, ab));
    }
    for (auto& in : inss) {
        char ab = state[in.a] == kAlt ? base[in.a] : seq[in.a];
        cb.variant(0, in.a, std::string(1, seq[in.a]), std::string(1, ab) + in.seq);
    }
    for (uint32_t a : unknown) cb.junction_unknown(0, a);
    cb.finish(sc, st.log_sites == 0 ? "no sites in log" : "no callable sites (all positions low-confidence or masked)");
}

}  // namespace f2v
