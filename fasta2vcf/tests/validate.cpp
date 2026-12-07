// 输出验证器：VCF/BCF 规范检查 + 与模拟真实记录逐位点比较 + 序列重建。
//
//   f2v_validate --vcf out.vcf.gz --ref ref.fa [--mode all-sites|snp-all-sites|variants-only]
//                [--list samples.list] [--truth truth.tsv] [--strict 1] [--max-false-missing N]
//                [--recon 1] [--report summary.tsv]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "htslib/hts.h"
#include "htslib/synced_bcf_reader.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"
#include "io/fasta.hpp"
#include "utils/common.hpp"

using namespace f2v;

namespace {

struct TruthContig {
    std::unordered_map<uint32_t, char> sub;
    std::set<uint32_t> del;
    std::unordered_map<uint32_t, std::string> ins;
    std::vector<std::pair<uint32_t, uint32_t>> miss, soft;
};
struct TruthSample {
    std::vector<TruthContig> c;
};

bool in_ivs(const std::vector<std::pair<uint32_t, uint32_t>>& v, uint32_t p) {
    for (auto& x : v)
        if (p >= x.first && p < x.second) return true;
    return false;
}

struct Counters {
    uint64_t spec_errors = 0;
    uint64_t records = 0, cells = 0;
    uint64_t correct = 0, wrong = 0, false_ref = 0, false_missing = 0, soft_missing = 0, called_in_missing = 0,
             ok_missing = 0;
    uint64_t snp_truth = 0, snp_tp = 0, snp_fp = 0, indel_truth = 0, indel_tp = 0, indel_fp = 0;
    uint64_t coord_err = 0, ref_sites = 0, ref_retained = 0;
    uint64_t recon_checked = 0, recon_ok = 0, equivalent = 0;
};

#define SPEC(...)                                         \
    do {                                                  \
        if (++C.spec_errors <= 20) {                      \
            fprintf(stderr, "[spec] " __VA_ARGS__);       \
            fputc('\n', stderr);                          \
        }                                                 \
    } while (0)

}  // namespace

int main(int argc, char** argv) {
    std::map<std::string, std::string> a;
    for (int i = 1; i + 1 < argc; i += 2) a[std::string(argv[i]).substr(2)] = argv[i + 1];
    if (!a.count("vcf") || !a.count("ref")) {
        fprintf(stderr, "usage: f2v_validate --vcf F --ref F [--mode M] [--list F] [--truth F] [--strict 1]\n");
        return 1;
    }
    std::string mode = a.count("mode") ? a["mode"] : "all-sites";
    bool strict = a.count("strict") && a["strict"] == "1";
    long max_fm = a.count("max-false-missing") ? std::stol(a["max-false-missing"]) : -1;
    Counters C;
    Reference ref = load_reference(a["ref"], false, {});

    htsFile* fp = hts_open(a["vcf"].c_str(), "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", a["vcf"].c_str()); return 1; }
    bcf_hdr_t* hdr = bcf_hdr_read(fp);
    if (!hdr) { fprintf(stderr, "cannot read header\n"); return 1; }
    int ns = bcf_hdr_nsamples(hdr);
    std::vector<std::string> names;
    for (int i = 0; i < ns; ++i) names.push_back(hdr->samples[i]);

    std::vector<SampleInput> list;
    if (a.count("list")) {
        list = read_sample_list(a["list"], f2v::InputKind::kFasta);
        if (int(list.size()) != ns) SPEC("sample count %d != list %zu", ns, list.size());
        for (size_t i = 0; i < list.size() && int(i) < ns; ++i)
            if (list[i].name != names[i]) SPEC("sample %zu name %s != %s", i, names[i].c_str(), list[i].name.c_str());
    }

    // 真实记录
    std::vector<TruthSample> truth;
    std::vector<int> truth_of(ns, -1);
    if (a.count("truth")) {
        std::unordered_map<std::string, int> idx;
        std::ifstream in(a["truth"]);
        std::string line;
        while (std::getline(in, line)) {
            auto f = split(line, '\t');
            if (f.size() < 5) continue;
            if (!idx.count(f[0])) {
                idx[f[0]] = int(truth.size());
                truth.push_back(TruthSample());
                truth.back().c.resize(ref.contigs.size());
            }
            TruthContig& t = truth[idx[f[0]]].c[ref.by_name.at(f[1])];
            uint32_t p = uint32_t(std::stoul(f[3]));
            char k = f[2][0];
            if (k == 'S') t.sub[p] = f[4][0];
            else if (k == 'D') t.del.insert(p);
            else if (k == 'I') t.ins[p] = f[4];
            else if (k == 'M') t.miss.push_back({p, uint32_t(std::stoul(f[4]))});
            else if (k == 'X') t.soft.push_back({p, uint32_t(std::stoul(f[4]))});
        }
        for (int i = 0; i < ns; ++i)
            if (idx.count(names[i])) truth_of[i] = idx[names[i]];
            else {
                // 样本完全一致的参考样本：真实记录为空
                truth_of[i] = int(truth.size());
                truth.push_back(TruthSample());
                truth.back().c.resize(ref.contigs.size());
            }
    }

    // 重建：每个样本每个 contig 的拼接序列与缺失标志
    bool recon = a.count("recon") && a["recon"] == "1";
    std::vector<std::vector<std::string>> rseq(ns, std::vector<std::string>(ref.contigs.size()));
    std::vector<std::vector<char>> rmiss(ns, std::vector<char>(ref.contigs.size(), 0));

    bcf1_t* rec = bcf_init();
    int32_t* gt = nullptr;
    int ngt_arr = 0;
    int32_t* iv = nullptr;
    int niv = 0;
    float* fv = nullptr;
    int nfv = 0;
    int prev_rid = -1;
    int64_t prev_pos = -1;
    std::vector<uint64_t> covered(ref.contigs.size(), 0);
    // 每个样本连续 '*' 计数，用于从 allele 中剥离参考填充
    struct Pend { std::string allele; std::string refs; int64_t pos; };
    std::vector<Pend> last(ns);
    std::vector<int> star_run(ns, 0);
    std::vector<uint64_t> wrong_of(ns, 0), fref_of(ns, 0);
    bool equiv = a.count("equiv") && a["equiv"] == "1";

    auto flush_recon = [&](int s, int rid) {
        // 将上一条记录的样本等位基因剥离填充后计入重建序列
        Pend& p = last[s];
        if (p.pos < 0) { star_run[s] = 0; return; }   // contig 起始处的 '*'（跨环状原点的删除）不属于任何前置记录
        if (p.allele.empty()) {
            // 参考非 ACGT 位点必然缺失：重建为 N（与输入的非 ACGT 碱基对应）
            if (p.refs.size() == 1 && !is_acgt(p.refs[0])) rseq[s][rid] += 'N';
            else rmiss[s][rid] = 1;
        }
        else if (p.allele != "*") {
            size_t k = 1 + size_t(star_run[s]);
            size_t R = p.refs.size();
            if (R >= k && p.allele.size() >= R - k) rseq[s][rid] += p.allele.substr(0, p.allele.size() - (R - k));
            else rmiss[s][rid] = 1;
        }
        p.pos = -1;
        star_run[s] = 0;
    };
    for (auto& l : last) l.pos = -1;

    while (bcf_read(fp, hdr, rec) == 0) {
        ++C.records;
        bcf_unpack(rec, BCF_UN_ALL);
        int rid = rec->rid;
        const char* cname = bcf_hdr_id2name(hdr, rid);
        auto it = ref.by_name.find(cname);
        if (it == ref.by_name.end()) { SPEC("unknown contig %s", cname); continue; }
        int ci = it->second;
        const std::string& R = ref.contigs[ci].seq;
        int64_t pos = rec->pos;
        if (rid != prev_rid) {
            if (recon && prev_rid >= 0)
                for (int s = 0; s < ns; ++s) flush_recon(s, ref.by_name.at(bcf_hdr_id2name(hdr, prev_rid)));
            if (prev_rid >= 0 && ci < ref.by_name.at(bcf_hdr_id2name(hdr, prev_rid))) SPEC("contigs out of order");
            prev_pos = -1;
        }
        if (pos <= prev_pos) SPEC("%s:%lld not strictly increasing (duplicate or unsorted)", cname, (long long)pos + 1);
        prev_rid = rid, prev_pos = pos;
        if (pos < 0 || pos >= int64_t(R.size())) { SPEC("%s:%lld out of range", cname, (long long)pos + 1); continue; }
        ++covered[ci];
        std::string refs = rec->d.allele[0];
        if (R.compare(size_t(pos), refs.size(), refs) != 0) SPEC("%s:%lld REF %s mismatches FASTA", cname, (long long)pos + 1, refs.c_str());
        int nal = rec->n_allele;
        std::vector<std::string> al(nal);
        std::set<std::string> uniq;
        for (int i = 0; i < nal; ++i) {
            al[i] = rec->d.allele[i];
            if (i && !uniq.insert(al[i]).second) SPEC("%s:%lld duplicate ALT", cname, (long long)pos + 1);
            if (i) {
                if (al[i] == "*") continue;
                for (char c : al[i])
                    if (!is_acgt(c)) SPEC("%s:%lld ALT %s contains non-ACGT (e.g. N)", cname, (long long)pos + 1, al[i].c_str());
                if (al[i] == refs) SPEC("ALT equals REF");
            }
        }
        if (mode == "snp-all-sites")
            for (int i = 0; i < nal; ++i)
                if (al[i].size() != 1) SPEC("%s:%lld non-SNP allele in snp-all-sites", cname, (long long)pos + 1);
        int ngt = bcf_get_genotypes(hdr, rec, &gt, &ngt_arr);
        if (ngt != ns) { SPEC("%s:%lld GT not haploid (n=%d, samples=%d)", cname, (long long)pos + 1, ngt, ns); continue; }
        std::vector<int> ac(nal, 0);
        int an = 0;
        for (int s = 0; s < ns; ++s) {
            if (bcf_gt_is_missing(gt[s])) continue;
            int k = bcf_gt_allele(gt[s]);
            if (k < 0 || k >= nal) { SPEC("%s:%lld GT index %d out of range", cname, (long long)pos + 1, k); continue; }
            ++an, ++ac[k];
        }
        if (bcf_get_info_int32(hdr, rec, "AN", &iv, &niv) != 1 || iv[0] != an) SPEC("%s:%lld AN mismatch", cname, (long long)pos + 1);
        if (nal > 1) {
            int n = bcf_get_info_int32(hdr, rec, "AC", &iv, &niv);
            if (n != nal - 1) SPEC("%s:%lld AC missing", cname, (long long)pos + 1);
            else
                for (int i = 1; i < nal; ++i)
                    if (iv[i - 1] != ac[i]) SPEC("%s:%lld AC mismatch", cname, (long long)pos + 1);
            if (an > 0) {
                n = bcf_get_info_float(hdr, rec, "AF", &fv, &nfv);
                for (int i = 1; i < nal && n == nal - 1; ++i)
                    if (std::fabs(fv[i - 1] - float(ac[i]) / an) > 1e-4) SPEC("%s:%lld AF mismatch", cname, (long long)pos + 1);
            }
            bool real = false;
            for (int i = 1; i < nal; ++i)
                if (ac[i] > 0) real = true;
            if (!real) SPEC("%s:%lld ALT with zero count", cname, (long long)pos + 1);
        }
        if (mode == "variants-only") {
            bool var = false;
            for (int i = 1; i < nal; ++i) if (al[i] != "*" && ac[i]) var = true;
            if (!var) SPEC("%s:%lld non-variant record in variants-only", cname, (long long)pos + 1);
        }
        bool complex = refs.size() > 1;
        for (int i = 1; i < nal; ++i) if (al[i] != "*" && al[i].size() != 1) complex = true;

        for (int s = 0; s < ns; ++s) {
            ++C.cells;
            std::string obs = bcf_gt_is_missing(gt[s]) ? "" : al[bcf_gt_allele(gt[s])];
            if (recon) {
                if (obs == "*") ++star_run[s];
                else { flush_recon(s, ci); last[s] = {obs, refs, pos}; }
            }
            if (truth_of[s] < 0) continue;
            const TruthContig& t = truth[truth_of[s]].c[ci];
            uint32_t p = uint32_t(pos);
            bool soft = in_ivs(t.soft, p);
            // 期望等位基因
            std::string exp;
            bool exp_missing = in_ivs(t.miss, p) || !is_acgt(R[p]);
            bool truth_event = false;
            char tkind = 0;
            if (!exp_missing) {
                if (t.del.count(p)) {
                    if (mode == "snp-all-sites") exp_missing = true;
                    else exp = "*";
                } else {
                    char base = t.sub.count(p) ? t.sub.at(p) : R[p];
                    std::string own(1, base);
                    if (t.ins.count(p)) own += t.ins.at(p);
                    uint32_t k = 1;
                    bool run_missing = false;
                    while (p + k < R.size() && t.del.count(p + k)) {
                        if (in_ivs(t.miss, p + k)) run_missing = true;
                        if (t.ins.count(p + k)) own += t.ins.at(p + k);
                        ++k;
                    }
                    bool indel = own.size() != 1 || k != 1;
                    // p 之后（或删除段之后）为样本 N：连接由比对观测，可判定也可缺失
                    if (complex && p + k < R.size() && in_ivs(t.miss, p + k)) soft = true;
                    if (mode == "snp-all-sites") exp.assign(1, base);
                    else if (!complex) exp.assign(1, base);   // 单碱基记录只描述该位点碱基
                    else if (run_missing) exp_missing = true;
                    else if (refs.size() >= k) exp = own + R.substr(p + k, refs.size() - k);
                    else exp = "#SPAN#";
                    if (base != R[p] && !indel) truth_event = true, tkind = 'S';
                    if (indel && mode != "snp-all-sites") truth_event = true, tkind = 'I';
                    if (mode == "snp-all-sites" && base != R[p]) truth_event = true, tkind = 'S';
                }
            }
            // 期望为参考
            bool exp_ref = !exp_missing && (exp == refs || (exp.size() == 1 && exp[0] == R[p] && !complex));
            if (exp_ref) ++C.ref_sites;
            if (truth_event && tkind == 'S') ++C.snp_truth;
            if (truth_event && tkind == 'I') ++C.indel_truth;
            if (exp_missing) {
                if (obs.empty()) ++C.ok_missing;
                else {
                    ++C.called_in_missing;
                    if (C.called_in_missing <= 10)
                        fprintf(stderr, "[truth] %s %s:%u called '%s' where truth is missing\n", names[s].c_str(), cname, p + 1, obs.c_str());
                }
                continue;
            }
            if (obs.empty()) {
                if (soft) ++C.soft_missing;
                else {
                    ++C.false_missing;
                    if (C.false_missing <= 10 && (strict || max_fm >= 0))
                        fprintf(stderr, "[truth] %s %s:%u missing, expected '%s'\n", names[s].c_str(), cname, p + 1, exp.c_str());
                }
                continue;
            }
            if (obs == exp || (exp_ref && obs == refs)) {
                ++C.correct;
                if (exp_ref) ++C.ref_retained;
                if (truth_event && tkind == 'S') ++C.snp_tp;
                if (truth_event && tkind == 'I' && complex) ++C.indel_tp;
            } else {
                ++C.wrong;
                ++wrong_of[s];
                if (obs == refs) ++C.false_ref, ++fref_of[s];
                if (C.wrong <= 10)
                    fprintf(stderr, "[truth] %s %s:%u observed '%s' expected '%s' (REF %s)%s\n", names[s].c_str(), cname,
                            p + 1, obs.c_str(), exp.c_str(), refs.c_str(), soft ? " [soft]" : "");
                if (obs != refs && obs != "*") {
                    bool snp_like = obs.size() == refs.size();
                    if (snp_like) ++C.snp_fp; else ++C.indel_fp;
                    // 坐标偏移：附近存在同类真实事件
                    for (int d = -10; d <= 10; ++d) {
                        int64_t q = int64_t(p) + d;
                        if (d == 0 || q < 0) continue;
                        if ((snp_like && t.sub.count(uint32_t(q))) || (!snp_like && (t.ins.count(uint32_t(q)) || t.del.count(uint32_t(q))))) {
                            ++C.coord_err;
                            break;
                        }
                    }
                }
            }
        }
    }
    if (recon && prev_rid >= 0)
        for (int s = 0; s < ns; ++s) flush_recon(s, ref.by_name.at(bcf_hdr_id2name(hdr, prev_rid)));

    if (mode != "variants-only")
        for (size_t c = 0; c < ref.contigs.size(); ++c)
            if (covered[c] != ref.contigs[c].seq.size())
                SPEC("contig %s: %llu records for %zu positions (all-sites coverage incomplete)", ref.contigs[c].name.c_str(),
                     (unsigned long long)covered[c], ref.contigs[c].seq.size());

    // 序列重建：无缺失的单 contig 样本应与输入序列（任一链、任一旋转）完全一致
    if (recon && !list.empty()) {
        for (int s = 0; s < ns; ++s) {
            if (ref.contigs.size() != 1 || rmiss[s][0]) continue;
            auto recs = read_fasta(list[s].path, true);
            if (recs.size() != 1) continue;
            ++C.recon_checked;
            const std::string& in = recs[0].seq;
            std::string rc(in.rbegin(), in.rend());
            for (auto& c : rc) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
            const std::string& r = rseq[s][0];
            bool ok = r == in || r == rc || (r.size() == in.size() && ((in + in).find(r) != std::string::npos || (rc + rc).find(r) != std::string::npos));
            if (ok) {
                ++C.recon_ok;
                // 等价表示：逐记录不同但重建的完整序列与输入一致
                if (equiv && wrong_of[s]) {
                    C.equivalent += wrong_of[s];
                    C.wrong -= wrong_of[s];
                    C.false_ref -= fref_of[s];
                }
            }
            else fprintf(stderr, "[recon] %s reconstructed sequence differs from input (len %zu vs %zu)\n", names[s].c_str(), r.size(), in.size());
        }
    }

    // 索引有效性
    std::string vcf = a["vcf"];
    int idx_ok = -1;
    if (file_exists(vcf + ".tbi") || file_exists(vcf + ".csi")) {
        hts_idx_t* idx = nullptr;
        tbx_t* tbx = nullptr;
        if (fp->format.format == bcf) idx = bcf_index_load(vcf.c_str());
        else tbx = tbx_index_load(vcf.c_str());
        idx_ok = (idx || tbx) ? 1 : 0;
        if (!idx_ok) SPEC("index cannot be loaded");
        else {
            // 查询第一个 contig 的一个区间，记录数须与顺序扫描一致
            std::string region = ref.contigs[0].name + ":1-100";
            bcf_srs_t* sr = bcf_sr_init();
            bcf_sr_set_opt(sr, BCF_SR_REQUIRE_IDX);
            bcf_sr_set_regions(sr, region.c_str(), 0);
            if (!bcf_sr_add_reader(sr, vcf.c_str())) { SPEC("index-based reader failed"); idx_ok = 0; }
            else {
                int n = 0;
                while (bcf_sr_next_line(sr)) ++n;
                if (mode != "variants-only" && n != int(std::min<size_t>(100, ref.contigs[0].seq.size()))) {
                    SPEC("indexed query returned %d records, expected %zu", n, std::min<size_t>(100, ref.contigs[0].seq.size()));
                    idx_ok = 0;
                }
            }
            bcf_sr_destroy(sr);
        }
        if (idx) hts_idx_destroy(idx);
        if (tbx) tbx_destroy(tbx);
    }

    auto ratio = [](uint64_t x, uint64_t y) { return y ? double(x) / double(y) : 1.0; };
    double snp_p = ratio(C.snp_tp, C.snp_tp + C.snp_fp), snp_r = ratio(C.snp_tp, C.snp_truth);
    double ind_p = ratio(C.indel_tp, C.indel_tp + C.indel_fp), ind_r = ratio(C.indel_tp, C.indel_truth);
    std::ostringstream o;
    o << "records\t" << C.records << "\nsamples\t" << ns << "\nspec_errors\t" << C.spec_errors << "\nindex_ok\t" << idx_ok
      << "\n";
    if (!truth.empty()) {
        o << "genotype_cells\t" << C.cells << "\ncorrect\t" << C.correct << "\nwrong\t" << C.wrong << "\nfalse_ref\t"
          << C.false_ref << "\ncalled_in_truth_missing\t" << C.called_in_missing << "\nfalse_missing\t" << C.false_missing
          << "\nsoft_missing\t" << C.soft_missing << "\ncorrect_missing\t" << C.ok_missing << "\nsnp_truth\t"
          << C.snp_truth << "\nsnp_tp\t" << C.snp_tp << "\nsnp_fp\t" << C.snp_fp << "\nsnp_precision\t" << snp_p
          << "\nsnp_recall\t" << snp_r << "\nindel_truth\t" << C.indel_truth << "\nindel_tp\t" << C.indel_tp
          << "\nindel_fp\t" << C.indel_fp << "\nindel_precision\t" << ind_p << "\nindel_recall\t" << ind_r
          << "\ncoordinate_errors\t" << C.coord_err << "\ngenotype_concordance\t" << ratio(C.correct, C.correct + C.wrong)
          << "\ninvariant_retention\t" << ratio(C.ref_retained, C.ref_sites) << "\ncallable_fraction\t"
          << ratio(C.correct + C.wrong, C.correct + C.wrong + C.false_missing + C.soft_missing) << "\n";
    }
    if (recon) o << "recon_checked\t" << C.recon_checked << "\nrecon_ok\t" << C.recon_ok << "\nequivalent_representation\t" << C.equivalent << "\n";
    fputs(o.str().c_str(), stdout);
    if (a.count("report")) std::ofstream(a["report"]) << o.str();

    free(gt); free(iv); free(fv);
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    hts_close(fp);
    bool bad = C.spec_errors > 0 || idx_ok == 0;
    if (strict) bad = bad || C.wrong > 0 || C.called_in_missing > 0 || C.false_ref > 0;
    if (max_fm >= 0 && long(C.false_missing) > max_fm) bad = true;
    if (recon && C.recon_checked != C.recon_ok) bad = true;
    return bad ? 2 : 0;
}
