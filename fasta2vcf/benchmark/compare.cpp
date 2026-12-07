// 两个 VCF/BCF 的逐位点、逐样本碱基级一致性比较（用于新旧流程对照）。
//
//   f2v_compare --a new.vcf.gz --b old.vcf.gz [--report out.tsv] [--diff diff.tsv]
//               [--ref ref.fa --b-absent-ref 1]   B 中未出现的位点按参考碱基计（稀疏编码的旧版输出）
//
// 每个 (位点, 样本) 归结为一个碱基级状态：
//   '.' 缺失；'-' 碱基被删除（'*' 或旧版删除锚定后的内部位点）；否则为样本在该位点的碱基。
// 旧版二倍体 GT（0/0、1/1、./.）按第一个等位基因解释；同一 POS 多条记录时，非缺失优先。
// 位点上的插入/删除事件另行比较（锚定位点的等位基因长度不同于 REF）。
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "htslib/vcf.h"
#include "io/fasta.hpp"

namespace {

struct Calls {
    std::vector<std::string> samples;
    // contig -> 每个位点每个样本一个字节（碱基 / '.' / '-'），以及 indel 事件
    std::map<std::string, std::vector<char>> base;
    std::map<std::string, std::unordered_map<uint64_t, std::string>> indel;   // key = pos*ns+s
    std::map<std::string, uint64_t> len;
};

bool load(const std::string& path, Calls& c, const std::map<std::string, uint64_t>* known_len) {
    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp) return false;
    bcf_hdr_t* h = bcf_hdr_read(fp);
    int ns = bcf_hdr_nsamples(h);
    for (int i = 0; i < ns; ++i) c.samples.push_back(h->samples[i]);
    for (int i = 0; i < h->n[BCF_DT_CTG]; ++i) {
        // 旧版输出的 contig 头部可能缺少 length，此时沿用另一文件的长度
        std::string k = h->id[BCF_DT_CTG][i].key;
        uint64_t l = h->id[BCF_DT_CTG][i].val->info[0];
        if (l == 0 && known_len && known_len->count(k)) l = known_len->at(k);
        c.len[k] = l;
    }
    bcf1_t* r = bcf_init();
    int32_t* gt = nullptr;
    int ngt = 0;
    while (bcf_read(fp, h, r) == 0) {
        bcf_unpack(r, BCF_UN_ALL);
        std::string ctg = bcf_hdr_id2name(h, r->rid);
        auto& v = c.base[ctg];
        if (v.empty()) v.assign(size_t(c.len[ctg]) * ns, '?');
        if (uint64_t(r->pos) >= c.len[ctg]) continue;
        int n = bcf_get_genotypes(h, r, &gt, &ngt);
        int ploidy = n / ns;
        std::string ref = r->d.allele[0];
        for (int s = 0; s < ns; ++s) {
            int32_t g = gt[s * ploidy];
            char& cell = v[size_t(r->pos) * ns + s];
            if (bcf_gt_is_missing(g)) {
                if (cell == '?') cell = '.';
                continue;
            }
            std::string a = r->d.allele[bcf_gt_allele(g)];
            if (a == "N") {          // 旧版缺失编码
                if (cell == '?') cell = '.';
                continue;
            }
            if (a == "*") { cell = '-'; continue; }
            if (cell == '?' || cell == '.' || a != ref) cell = a[0];
            if (a.size() != ref.size() || (a.size() > 1 && a != ref)) {
                // 去除公共后缀得到最简 indel 表示
                std::string x = ref, y = a;
                while (x.size() > 1 && y.size() > 1 && x.back() == y.back()) x.pop_back(), y.pop_back();
                if (x.size() != y.size()) {
                    c.indel[ctg][uint64_t(r->pos) * ns + s] = x + ">" + y;
                    for (size_t k = 1; k < x.size() && y.size() == 1 && uint64_t(r->pos) + k < c.len[ctg]; ++k) {
                        char& d = v[size_t(r->pos + k) * ns + s];
                        d = '-';
                    }
                }
            }
        }
    }
    free(gt);
    bcf_destroy(r);
    bcf_hdr_destroy(h);
    hts_close(fp);
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    std::map<std::string, std::string> a;
    for (int i = 1; i + 1 < argc; i += 2) a[std::string(argv[i]).substr(2)] = argv[i + 1];
    Calls A, B;
    if (!load(a["a"], A, nullptr) || !load(a["b"], B, &A.len)) { fprintf(stderr, "cannot read inputs\n"); return 1; }
    std::vector<int> bi(A.samples.size(), -1);
    for (size_t i = 0; i < A.samples.size(); ++i)
        for (size_t j = 0; j < B.samples.size(); ++j)
            if (A.samples[i] == B.samples[j]) bi[i] = int(j);
    uint64_t both = 0, agree = 0, disagree = 0, a_only = 0, b_only = 0, neither = 0, a_absent = 0, b_absent = 0;
    uint64_t ind_both = 0, ind_a_only = 0, ind_b_only = 0;
    std::ofstream diff, bonly;
    if (a.count("diff")) diff.open(a["diff"]);
    if (a.count("b-only-runs")) bonly.open(a["b-only-runs"]);   // 仅 B 判定的连续区段：contig start end sample
    std::vector<int64_t> run_start(A.samples.size(), -1);
    const size_t na = A.samples.size(), nb = B.samples.size();
    std::map<std::string, std::string> refseq;
    const bool b_absent_ref = a.count("b-absent-ref") && a["b-absent-ref"] == "1";
    if (b_absent_ref) {
        if (!a.count("ref")) { fprintf(stderr, "--b-absent-ref needs --ref\n"); return 1; }
        for (auto& r : f2v::read_fasta(a["ref"], false)) refseq[r.name] = r.seq;
    }
    for (auto& [ctg, va] : A.base) {
        auto itb = B.base.find(ctg);
        size_t L = A.len[ctg];
        for (size_t p = 0; p < L; ++p)
            for (size_t s = 0; s < na; ++s) {
                if (bi[s] < 0) continue;
                char x = va[p * na + s];
                char y = itb == B.base.end() ? '?' : itb->second[p * nb + bi[s]];
                if (y == '?' && b_absent_ref) {
                    char rb = refseq.count(ctg) && p < refseq[ctg].size() ? refseq[ctg][p] : 'N';
                    y = (rb == 'A' || rb == 'C' || rb == 'G' || rb == 'T') ? rb : '.';
                }
                if (x == '?') ++a_absent, x = '.';
                if (y == '?') ++b_absent, y = '.';
                bool cx = x != '.', cy = y != '.';
                if (cx && cy) {
                    ++both;
                    if (x == y) ++agree;
                    else {
                        ++disagree;
                        if (diff.is_open() && disagree <= 100000)
                            diff << ctg << '\t' << p + 1 << '\t' << A.samples[s] << '\t' << x << '\t' << y << '\n';
                    }
                } else if (cx) ++a_only;
                else if (cy) ++b_only;
                else ++neither;
                if (bonly.is_open()) {
                    bool bo = !cx && cy;
                    if (bo && run_start[s] < 0) run_start[s] = int64_t(p);
                    if ((!bo || p + 1 == L) && run_start[s] >= 0) {
                        bonly << ctg << '\t' << run_start[s] + 1 << '\t' << (bo ? p + 1 : p) << '\t' << A.samples[s] << '\n';
                        run_start[s] = -1;
                    }
                }
            }
    }
    // indel 事件（最简表示）交集
    for (auto& [ctg, ma] : A.indel) {
        auto& mb = B.indel[ctg];
        for (auto& kv : ma) {
            uint64_t pos = kv.first / na;
            size_t s = kv.first % na;
            if (bi[s] < 0) continue;
            auto it = mb.find(pos * nb + bi[s]);
            if (it != mb.end() && it->second == kv.second) ++ind_both;
            else ++ind_a_only;
        }
        for (auto& kv : mb) {
            uint64_t pos = kv.first / nb;
            size_t sb = kv.first % nb;
            int sa = -1;
            for (size_t i = 0; i < na; ++i) if (bi[i] == int(sb)) sa = int(i);
            if (sa < 0) continue;
            auto it = ma.find(pos * na + sa);
            if (it == ma.end() || it->second != kv.second) ++ind_b_only;
        }
    }
    char buf[4096];
    snprintf(buf, sizeof buf,
             "cells_both_called\t%llu\nconcordant\t%llu\ndiscordant\t%llu\nconcordance\t%.6f\ncalled_only_in_a\t%llu\n"
             "called_only_in_b\t%llu\nmissing_in_both\t%llu\nindel_events_shared\t%llu\nindel_events_only_a\t%llu\n"
             "indel_events_only_b\t%llu\nsites_absent_a\t%llu\nsites_absent_b\t%llu\n",
             (unsigned long long)both, (unsigned long long)agree, (unsigned long long)disagree,
             both ? double(agree) / double(both) : 1.0, (unsigned long long)a_only, (unsigned long long)b_only,
             (unsigned long long)neither, (unsigned long long)ind_both, (unsigned long long)ind_a_only,
             (unsigned long long)ind_b_only, (unsigned long long)a_absent, (unsigned long long)b_absent);
    fputs(buf, stdout);
    if (a.count("report")) std::ofstream(a["report"]) << buf;
    return 0;
}
