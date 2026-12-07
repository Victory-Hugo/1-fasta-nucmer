#include "io/gvcf.hpp"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <unordered_map>

#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "genotype/call_builder.hpp"
#include "utils/common.hpp"

namespace f2v {

namespace {

constexpr int kSepLine = 2;   // hts_getline 按行读取（与 kseq KS_SEP_LINE 相同）

bool all_acgt(const char* s, size_t n) {
    for (size_t i = 0; i < n; ++i)
        if (!is_acgt(s[i])) return false;
    return n > 0;
}

// 制表符分隔的字段视图（不复制）
struct Field {
    const char* p = nullptr;
    size_t n = 0;
    std::string str() const { return std::string(p, n); }
    bool eq(const char* s) const { return n == strlen(s) && memcmp(p, s, n) == 0; }
};

size_t split_view(const char* s, size_t n, char sep, Field* out, size_t maxf) {
    size_t k = 0;
    const char* b = s;
    const char* e = s + n;
    while (k + 1 < maxf) {
        const char* q = static_cast<const char*>(memchr(b, sep, size_t(e - b)));
        if (!q) break;
        out[k++] = {b, size_t(q - b)};
        b = q + 1;
    }
    out[k++] = {b, size_t(e - b)};
    return k;
}

long to_long(const Field& f, long dflt) {
    if (f.n == 0 || (f.n == 1 && f.p[0] == '.')) return dflt;
    char buf[32];
    size_t n = std::min(f.n, sizeof buf - 1);
    memcpy(buf, f.p, n);
    buf[n] = 0;
    char* end = nullptr;
    long v = strtol(buf, &end, 10);
    return end == buf ? dflt : v;
}

}  // namespace

std::string gvcf_sample_name(const std::string& path) {
    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp) return "";
    kstring_t ks = {0, 0, nullptr};
    std::string name;
    while (hts_getline(fp, kSepLine, &ks) >= 0) {
        if (ks.l == 0 || ks.s[0] != '#') break;
        if (strncmp(ks.s, "#CHROM", 6) == 0) {
            Field f[11];
            size_t n = split_view(ks.s, ks.l, '\t', f, 11);
            if (n >= 10) name = f[9].str();
            break;
        }
    }
    free(ks.s);
    hts_close(fp);
    return name;
}

void gvcf_to_calls(const Reference& ref, const std::string& path, const GvcfParams& gp, SampleCalls& sc) {
    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp) fail("cannot open gVCF: %s", path.c_str());
    const size_t nc = ref.contigs.size();
    CallBuilder cb(ref, sc.stats);
    std::vector<uint32_t> cover_end(nc, 0);   // 已被前面记录覆盖的位置上界（处理删除跨越后续记录）
    SampleStats& st = sc.stats;
    std::unordered_map<std::string, int> rid_of;   // gVCF 染色体名 → 参考 contig（兼容 chr 前缀与 MT/chrM）
    auto resolve = [&](const std::string& c) {
        auto it = rid_of.find(c);
        if (it != rid_of.end()) return it->second;
        int rid = -1;
        std::vector<std::string> alias = {c};
        if (starts_with(c, "chr")) alias.push_back(c.substr(3));
        else alias.push_back("chr" + c);
        if (c == "MT" || c == "chrMT") alias.push_back("chrM"), alias.push_back("M");
        if (c == "chrM" || c == "M") alias.push_back("MT");
        for (auto& a : alias) {
            auto r = ref.by_name.find(a);
            if (r != ref.by_name.end()) { rid = r->second; break; }
        }
        rid_of[c] = rid;
        return rid;
    };

    kstring_t ks = {0, 0, nullptr};
    bool header_seen = false;
    int last_rid = -1;
    uint32_t last_pos = 0;
    std::vector<int> gt_idx;
    std::string chrom;
    Field f[11], fk[64], fv[64], alts[64], sub[64];
    while (true) {
        int r = hts_getline(fp, kSepLine, &ks);
        if (r < -1) fail("read error in %s", path.c_str());
        if (r < 0) break;
        if (ks.l == 0) continue;
        if (ks.s[0] == '#') {
            if (strncmp(ks.s, "#CHROM", 6) == 0) header_seen = true;
            continue;
        }
        if (!header_seen) fail("%s: data line before #CHROM header (not a VCF?)", path.c_str());
        size_t nf = split_view(ks.s, ks.l, '\t', f, 11);
        if (nf < 10) fail("%s: line with %zu columns (expected ≥ 10 with one sample)", path.c_str(), nf);
        ++st.gvcf_records;
        chrom.assign(f[0].p, f[0].n);
        int rid = resolve(chrom);
        if (rid < 0) { ++st.gvcf_other_contig; continue; }   // 参考中不存在的染色体
        long pos1 = to_long(f[1], -1);
        if (pos1 < 1) fail("%s: invalid POS in line: %.60s", path.c_str(), ks.s);
        uint32_t pos = uint32_t(pos1 - 1);
        if (rid == last_rid && pos < last_pos) fail("%s: records not sorted at %s:%ld", path.c_str(), chrom.c_str(), pos1);
        last_rid = rid, last_pos = pos;
        const uint32_t L = uint32_t(ref.contigs[rid].seq.size());
        if (pos >= L) fail("%s: %s:%ld beyond reference length %u", path.c_str(), chrom.c_str(), pos1, L);
        uint32_t& covered_to = cover_end[rid];

        // FORMAT / 样本列
        size_t nk = split_view(f[8].p, f[8].n, ':', fk, 64);
        size_t nv = split_view(f[9].p, f[9].n, ':', fv, 64);
        auto fmt = [&](const char* key) -> Field {
            for (size_t i = 0; i < nk && i < nv; ++i)
                if (fk[i].eq(key)) return fv[i];
            return Field{};
        };
        Field gt = fmt("GT");
        gt_idx.clear();
        bool gt_missing = gt.n == 0;
        {
            const char* p = gt.p;
            const char* e = gt.p + gt.n;
            while (p < e) {
                if (*p == '.') { gt_missing = true; ++p; }
                else if (*p >= '0' && *p <= '9') {
                    int v = 0;
                    while (p < e && *p >= '0' && *p <= '9') v = v * 10 + (*p++ - '0');
                    gt_idx.push_back(v);
                } else ++p;
            }
        }
        size_t na = split_view(f[4].p, f[4].n, ',', alts, 64);
        bool refblock = true;
        for (size_t i = 0; i < na; ++i)
            if (!(alts[i].eq("<NON_REF>") || alts[i].eq("<*>") || alts[i].eq("."))) refblock = false;

        if (refblock) {
            // 参考块 [pos, END]
            uint32_t end = pos + 1;
            {
                size_t ni = split_view(f[7].p, f[7].n, ';', sub, 64);
                for (size_t i = 0; i < ni; ++i)
                    if (sub[i].n > 4 && memcmp(sub[i].p, "END=", 4) == 0) {
                        long e1 = to_long(Field{sub[i].p + 4, sub[i].n - 4}, pos1);
                        end = uint32_t(std::max<long>(e1, pos1));
                    }
            }
            end = std::min(end, L);
            Field mdp = fmt("MIN_DP");
            long dp = mdp.n ? to_long(mdp, 0) : to_long(fmt("DP"), 0);
            long gq = to_long(fmt("GQ"), 1L << 30);
            bool ref_called = !gt_missing && !gt_idx.empty() &&
                              std::all_of(gt_idx.begin(), gt_idx.end(), [](int x) { return x == 0; });
            uint32_t s = std::max(pos, covered_to);
            if (ref_called && dp >= gp.min_dp && gq >= gp.min_gq) cb.cover(rid, s, end);
            covered_to = std::max(covered_to, end);
            continue;
        }

        // 变异记录
        ++st.gvcf_variants;
        const Field& R = f[3];
        uint32_t end = std::min<uint32_t>(pos + uint32_t(R.n), L);
        int k = 0;
        bool multi = false;
        for (int x : gt_idx)
            if (x != 0) {
                if (k && x != k) multi = true;
                k = x;
            }
        const bool gt_ref = !gt_missing && !gt_idx.empty() && k == 0;
        std::string alt;
        if (k > 0 && size_t(k) <= na) alt.assign(alts[k - 1].p, alts[k - 1].n);

        // 与前面记录（通常是上游删除）重叠：'*' 与参考型记录与之相容，其余为冲突
        if (pos < covered_to) {
            if (!(gt_ref || alt == "*")) {
                cb.remove(rid, pos, end);
                st.conflict_bp += end - pos;
            }
            covered_to = std::max(covered_to, end);
            continue;
        }

        bool ok = !gt_missing && !gt_idx.empty() && !multi;
        if (ok && !gt_ref) ok = size_t(k) <= na && !alt.empty() && alt[0] != '<' && alt != "*";
        if (ok && !(f[6].eq(".") || f[6].eq("PASS"))) ok = false;
        if (ok && !all_acgt(R.p, R.n)) ok = false;
        long dp = to_long(fmt("DP"), -1);
        if (ok && gt_ref && dp >= 0 && dp < gp.min_dp) ok = false;
        if (ok && !gt_ref) {
            if (!all_acgt(alt.data(), alt.size())) ok = false;
            if (dp >= 0 && dp < gp.min_variant_dp) ok = false;
            Field ad = fmt("AD");
            if (ok && ad.n && !(ad.n == 1 && ad.p[0] == '.')) {
                size_t nad = split_view(ad.p, ad.n, ',', sub, 64);
                long ref_ad = nad > 0 ? to_long(sub[0], 0) : 0;
                long alt_ad = size_t(k) < nad ? to_long(sub[k], 0) : 0;
                if (alt_ad <= 0 || double(ref_ad) / double(alt_ad) > gp.max_ref_alt_ratio) ok = false;
            }
        }
        if (ok && to_long(fmt("GQ"), 1L << 30) < gp.min_gq) ok = false;
        if (!ok) {
            cb.remove(rid, pos, end);
            ++st.gvcf_filtered;
        } else {
            cb.cover(rid, pos, end);
            if (!gt_ref) cb.variant(rid, pos, R.str(), alt);
        }
        covered_to = std::max(covered_to, end);
    }
    free(ks.s);
    hts_close(fp);

    cb.finish(sc, st.gvcf_records == 0 ? "no records"
                                        : "no callable sites (no contig matches the reference, or no coverage)");
}

}  // namespace f2v
