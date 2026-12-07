// 合成数据生成器：随机参考序列，以及带已知真实基因型的单倍体样本序列。
//
//   f2v_simulate ref    --len L[,L2..] --seed S [--repeat LEN:COPIES] [--prefix ctg] --out ref.fa
//   f2v_simulate sample --ref ref.fa --spec spec.txt --name NAME --out sample.fa --truth truth.tsv
//   f2v_simulate random --ref ref.fa --n N --seed S --outdir DIR [rates...]
//
// 规格文件（坐标 1-based，contig 为参考名）：
//   SNP ctg pos ALT | INS ctg pos SEQ（插入在 pos 之后）| DEL ctg pos LEN | NRUN ctg pos LEN
//   IUPAC ctg pos CODE | CUT ctg start end（样本缺失该区段）| SPLIT ctg pos（在 pos 之后断开）
//   ISOLATE ctg start end（区段单独成 contig）| DUPCONFLICT ctg start end SNPPOS ALT（额外 contig
//   复制区段并在 SNPPOS 处不同）| RC ctg | ROTATE ctg N | DROP ctg | EXTRA len（无关随机 contig）
//
// 真实记录 truth.tsv（0-based）：sample contig kind pos value
//   S 替换碱基；D 被删除位点；I 位点之后的插入序列；M [pos,value) 应为缺失；X [pos,value) 宽松区
//   （允许缺失，但若判定则必须正确）。indel 已按与比对引擎相同的规则左对齐。
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "io/fasta.hpp"
#include "utils/common.hpp"

using namespace f2v;

namespace {

std::map<std::string, std::string> parse_args(int argc, char** argv, int from) {
    std::map<std::string, std::string> a;
    for (int i = from; i < argc; ++i) {
        std::string k = argv[i];
        if (k.rfind("--", 0) != 0) fail("bad argument %s", k.c_str());
        a[k.substr(2)] = i + 1 < argc ? argv[++i] : "";
    }
    return a;
}

const char kB[4] = {'A', 'C', 'G', 'T'};

std::string rand_seq(std::mt19937_64& rng, size_t n) {
    std::string s(n, 'A');
    for (auto& c : s) c = kB[rng() & 3];
    return s;
}

char comp(char c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
        case 'R': return 'Y'; case 'Y': return 'R'; case 'K': return 'M'; case 'M': return 'K';
        default: return c;
    }
}
std::string revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (auto& c : r) c = comp(c);
    return r;
}

void write_fasta(std::ostream& o, const std::string& name, const std::string& s) {
    o << '>' << name << '\n';
    for (size_t i = 0; i < s.size(); i += 70) o << s.substr(i, 70) << '\n';
}

// 一个参考 contig 上的编辑
struct Edit {
    char kind;          // S D I N U（IUPAC）
    uint32_t pos;       // 0-based
    std::string val;    // S/U: 碱基；I: 插入序列；D/N: 长度
};

struct ContigPlan {
    std::vector<Edit> edits;
    std::vector<std::pair<uint32_t, uint32_t>> cuts;      // 缺失区段 [s,e)
    std::vector<uint32_t> splits;                         // 在 pos 之后断开
    std::vector<std::pair<uint32_t, uint32_t>> isolates;
    struct Dup { uint32_t s, e, snp; char alt; };
    std::vector<Dup> dups;
    bool rc = false, drop = false;
    uint32_t rotate = 0;
};

struct Truth {
    std::vector<std::string> lines;
};

// 应用编辑生成样本序列及真实记录
void build_sample(const Reference& ref, std::map<int, ContigPlan>& plans, int n_extra, std::mt19937_64& rng,
                  const std::string& name, std::vector<std::pair<std::string, std::string>>& out_contigs,
                  std::vector<std::string>& truth) {
    for (size_t ci = 0; ci < ref.contigs.size(); ++ci) {
        const RefContig& rc = ref.contigs[ci];
        const std::string& R = rc.seq;
        const uint32_t L = uint32_t(R.size());
        ContigPlan& pl = plans[int(ci)];
        auto T = [&](char k, uint32_t p, const std::string& v) {
            truth.push_back(name + "\t" + rc.name + "\t" + k + "\t" + std::to_string(p) + "\t" + v);
        };
        if (pl.drop) {
            T('M', 0, std::to_string(L));
            continue;
        }
        std::sort(pl.edits.begin(), pl.edits.end(), [](const Edit& a, const Edit& b) { return a.pos < b.pos; });
        // 构建编辑后序列与参考位点 → 样本序列下标的映射
        std::vector<char> sub(L, 0);
        std::vector<bool> del(L, false), nmask(L, false);
        std::vector<std::string> ins(L);
        for (auto& e : pl.edits) {
            if (e.kind == 'S' || e.kind == 'U') sub[e.pos] = e.val[0];
            else if (e.kind == 'I') ins[e.pos] += e.val;
            else if (e.kind == 'D') for (uint32_t k = 0; k < uint32_t(std::stoul(e.val)); ++k) del[e.pos + k] = true;
            else if (e.kind == 'N') for (uint32_t k = 0; k < uint32_t(std::stoul(e.val)); ++k) nmask[e.pos + k] = true;
        }
        std::string S;
        std::vector<size_t> at(L + 1);
        for (uint32_t p = 0; p < L; ++p) {
            at[p] = S.size();
            if (!del[p]) S.push_back(nmask[p] ? 'N' : sub[p] ? sub[p] : R[p]);
            S += ins[p];
        }
        at[L] = S.size();
        // 真实记录（左对齐）
        for (auto& e : pl.edits) {
            if (e.kind == 'S') T('S', e.pos, e.val);
            else if (e.kind == 'U') T('M', e.pos, std::to_string(e.pos + 1));
            else if (e.kind == 'N') T('M', e.pos, std::to_string(e.pos + std::stoul(e.val)));
            else if (e.kind == 'D') {
                uint32_t s = e.pos, l = uint32_t(std::stoul(e.val));
                while (s >= 2 && R[s - 1] == R[s + l - 1]) --s;
                for (uint32_t k = 0; k < l; ++k) T('D', s + k, ".");
            } else if (e.kind == 'I') {
                uint32_t p = e.pos;
                std::string I = e.val;
                while (p >= 1 && R[p] == I.back()) {
                    I = std::string(1, R[p]) + I.substr(0, I.size() - 1);
                    --p;
                }
                T('I', p, I);
            }
        }
        // 片段划分：cut 与 isolate 移出主序列，split 断开
        std::vector<std::pair<uint32_t, uint32_t>> removed = pl.cuts;
        for (auto& x : pl.isolates) removed.push_back(x);
        std::sort(removed.begin(), removed.end());
        std::vector<uint32_t> bounds;
        for (auto& c : pl.cuts) T('M', c.first, std::to_string(c.second));
        std::vector<std::pair<uint32_t, uint32_t>> pieces;
        uint32_t cur = 0;
        for (auto& r : removed) {
            if (r.first > cur) pieces.push_back({cur, r.first});
            cur = std::max(cur, r.second);
        }
        if (cur < L) pieces.push_back({cur, L});
        std::vector<std::pair<uint32_t, uint32_t>> fin;
        std::vector<uint32_t> sp = pl.splits;
        std::sort(sp.begin(), sp.end());
        for (auto& pc : pieces) {
            uint32_t s = pc.first;
            for (uint32_t x : sp)
                if (x + 1 > s && x + 1 < pc.second) fin.push_back({s, x + 1}), s = x + 1;
            fin.push_back({s, pc.second});
        }
        for (auto& x : pl.isolates) fin.push_back(x);
        // 片段接缝处插入/删除不可观测，标为宽松区
        for (auto& pc : fin) {
            if (pc.first > 0) T('X', pc.first > 30 ? pc.first - 30 : 0, std::to_string(std::min(L, pc.first + 30)));
            if (pc.second < L) T('X', pc.second > 30 ? pc.second - 30 : 0, std::to_string(std::min(L, pc.second + 30)));
        }
        int k = 0;
        for (auto& pc : fin) {
            std::string seq = S.substr(at[pc.first], at[pc.second] - at[pc.first]);
            // 片段末端位点之后的插入属于片段内
            if (pl.rotate && fin.size() == 1) {
                uint32_t r = pl.rotate % uint32_t(seq.size());
                seq = seq.substr(r) + seq.substr(0, r);
            }
            if (pl.rc) seq = revcomp(seq);
            out_contigs.push_back({name + "_" + rc.name + "_" + std::to_string(k++), seq});
        }
        for (auto& d : pl.dups) {
            std::string seq = S.substr(at[d.s], at[d.e] - at[d.s]);
            size_t off = at[d.snp] - at[d.s];
            seq[off] = d.alt;
            T('M', d.snp, std::to_string(d.snp + 1));
            T('X', d.s > 30 ? d.s - 30 : 0, std::to_string(std::min(L, d.s + 30)));
            T('X', d.e > 30 ? d.e - 30 : 0, std::to_string(std::min(L, d.e + 30)));
            out_contigs.push_back({name + "_" + rc.name + "_dup" + std::to_string(k++), seq});
        }
    }
    for (int i = 0; i < n_extra; ++i) out_contigs.push_back({name + "_extra" + std::to_string(i), rand_seq(rng, 5000)});
}

int cmd_ref(std::map<std::string, std::string>& a) {
    std::mt19937_64 rng(std::stoull(a.count("seed") ? a["seed"] : "1"));
    std::string prefix = a.count("prefix") ? a["prefix"] : "ctg";
    auto lens = split(a["len"], ',');
    std::ofstream o(a["out"]);
    int i = 0;
    for (auto& ls : lens) {
        size_t L = std::stoull(ls);
        std::string s = rand_seq(rng, L);
        if (a.count("repeat") && i == 0) {   // 在第一个 contig 中放置相同的重复片段
            auto rp = split(a["repeat"], ':');
            size_t rl = std::stoull(rp[0]), copies = std::stoull(rp[1]);
            std::string unit = rand_seq(rng, rl);
            for (size_t c = 0; c < copies; ++c) {
                size_t pos = (c + 1) * L / (copies + 1) - rl / 2;
                s.replace(pos, rl, unit);
                fprintf(stderr, "repeat copy %zu at %zu-%zu (1-based)\n", c + 1, pos + 1, pos + rl);
            }
        }
        write_fasta(o, prefix + std::to_string(++i), s);
    }
    return 0;
}

int cmd_sample(std::map<std::string, std::string>& a) {
    Reference ref = load_reference(a["ref"], false, {});
    std::mt19937_64 rng(std::stoull(a.count("seed") ? a["seed"] : "7"));
    std::ifstream in(a["spec"]);
    if (!in) fail("cannot open spec %s", a["spec"].c_str());
    std::map<int, ContigPlan> plans;
    int n_extra = 0;
    std::string line;
    auto cid = [&](const std::string& n) {
        auto it = ref.by_name.find(n);
        if (it == ref.by_name.end()) fail("spec: unknown contig %s", n.c_str());
        return it->second;
    };
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string op, ctg;
        if (!(ss >> op) || op[0] == '#') continue;
        if (op == "EXTRA") { ++n_extra; continue; }
        ss >> ctg;
        ContigPlan& pl = plans[cid(ctg)];
        uint32_t p = 0, q = 0;
        std::string v;
        if (op == "SNP") { ss >> p >> v; pl.edits.push_back({'S', p - 1, v}); }
        else if (op == "INS") { ss >> p >> v; pl.edits.push_back({'I', p - 1, v}); }
        else if (op == "DEL") { ss >> p >> v; pl.edits.push_back({'D', p - 1, v}); }
        else if (op == "NRUN") { ss >> p >> v; pl.edits.push_back({'N', p - 1, v}); }
        else if (op == "IUPAC") { ss >> p >> v; pl.edits.push_back({'U', p - 1, v}); }
        else if (op == "CUT") { ss >> p >> q; pl.cuts.push_back({p - 1, q}); }
        else if (op == "SPLIT") { ss >> p; pl.splits.push_back(p); }
        else if (op == "ISOLATE") { ss >> p >> q; pl.isolates.push_back({p - 1, q}); }
        else if (op == "DUPCONFLICT") { uint32_t snp; ss >> p >> q >> snp >> v; pl.dups.push_back({p - 1, q, snp - 1, v[0]}); }
        else if (op == "RC") pl.rc = true;
        else if (op == "ROTATE") ss >> pl.rotate;
        else if (op == "DROP") pl.drop = true;
        else fail("spec: unknown op %s", op.c_str());
    }
    std::vector<std::pair<std::string, std::string>> contigs;
    std::vector<std::string> truth;
    build_sample(ref, plans, n_extra, rng, a["name"], contigs, truth);
    std::ofstream o(a["out"]);
    for (auto& c : contigs) write_fasta(o, c.first, c.second);
    std::ofstream t(a["truth"], std::ios::app);
    for (auto& l : truth) t << l << '\n';
    return 0;
}

int cmd_random(std::map<std::string, std::string>& a) {
    Reference ref = load_reference(a["ref"], false, {});
    std::mt19937_64 rng(std::stoull(a.count("seed") ? a["seed"] : "1"));
    int n = std::stoi(a["n"]);
    double snp = a.count("snp-rate") ? std::stod(a["snp-rate"]) : 0.002;
    double indel = a.count("indel-rate") ? std::stod(a["indel-rate"]) : 0.0003;
    double nrun = a.count("nrun-rate") ? std::stod(a["nrun-rate"]) : 0.00005;
    double iupac = a.count("iupac-rate") ? std::stod(a["iupac-rate"]) : 0.00005;
    double cutp = a.count("cut-prob") ? std::stod(a["cut-prob"]) : 0.3;
    double rcp = a.count("rc-prob") ? std::stod(a["rc-prob"]) : 0.5;
    double splitp = a.count("split-prob") ? std::stod(a["split-prob"]) : 0.3;
    bool rotate = a.count("rotate") && a["rotate"] == "1";
    int shared = a.count("shared-sites") ? std::stoi(a["shared-sites"]) : 20;
    std::string dir = a["outdir"];
    make_dirs(dir + "/samples");
    std::ofstream list(dir + "/samples.list"), truth(dir + "/truth.tsv");
    // 群体共享位点：同一位置上的不同等位基因（多等位基因 SNP、同位点 SNP 与 indel）
    std::vector<std::pair<int, uint32_t>> shared_pos;
    for (int i = 0; i < shared; ++i) {
        int c = int(rng() % ref.contigs.size());
        uint32_t L = uint32_t(ref.contigs[c].seq.size());
        shared_pos.push_back({c, uint32_t(200 + rng() % (L - 400))});
    }
    std::uniform_real_distribution<double> U(0, 1);
    for (int si = 0; si < n; ++si) {
        std::string name = "sim" + std::to_string(si);
        std::map<int, ContigPlan> plans;
        for (size_t c = 0; c < ref.contigs.size(); ++c) {
            const std::string& R = ref.contigs[c].seq;
            uint32_t L = uint32_t(R.size());
            ContigPlan& pl = plans[int(c)];
            std::set<uint32_t> used;   // 事件间隔 ≥ 25 bp，且远离 contig 两端
            auto free_at = [&](uint32_t p, uint32_t len) {
                if (p < 100 || p + len + 100 > L) return false;
                auto it = used.lower_bound(p > 25 ? p - 25 : 0);
                return it == used.end() || *it > p + len + 25;
            };
            auto mark = [&](uint32_t p, uint32_t len) { for (uint32_t k = 0; k <= len; ++k) used.insert(p + k); };
            for (auto& sp : shared_pos) {
                if (sp.first != int(c) || U(rng) < 0.4) continue;
                uint32_t p = sp.second;
                if (!free_at(p, 5)) continue;
                double r = U(rng);
                if (r < 0.6) {
                    char alt;
                    do alt = kB[rng() & 3]; while (alt == R[p]);
                    pl.edits.push_back({'S', p, std::string(1, alt)});
                } else if (r < 0.8) {
                    pl.edits.push_back({'D', p + 1, std::to_string(1 + rng() % 4)});
                } else {
                    pl.edits.push_back({'I', p, rand_seq(rng, 1 + rng() % 4)});
                }
                mark(p, 6);
            }
            uint64_t nsnp = uint64_t(L * snp), nind = uint64_t(L * indel), nn = uint64_t(L * nrun), nu = uint64_t(L * iupac);
            for (uint64_t i = 0; i < nsnp; ++i) {
                uint32_t p = uint32_t(rng() % L);
                if (!free_at(p, 1)) continue;
                char alt;
                do alt = kB[rng() & 3]; while (alt == R[p]);
                pl.edits.push_back({'S', p, std::string(1, alt)});
                mark(p, 1);
            }
            for (uint64_t i = 0; i < nind; ++i) {
                uint32_t p = uint32_t(rng() % L), len = 1 + uint32_t(rng() % 10);
                if (!free_at(p, len)) continue;
                if (rng() & 1) pl.edits.push_back({'D', p, std::to_string(len)});
                else pl.edits.push_back({'I', p, rand_seq(rng, len)});
                mark(p, len);
            }
            for (uint64_t i = 0; i < nn; ++i) {
                uint32_t p = uint32_t(rng() % L), len = 1 + uint32_t(rng() % 50);
                if (!free_at(p, len)) continue;
                pl.edits.push_back({'N', p, std::to_string(len)});
                mark(p, len);
            }
            static const char iu[] = "RYKMSW";
            for (uint64_t i = 0; i < nu; ++i) {
                uint32_t p = uint32_t(rng() % L);
                if (!free_at(p, 1)) continue;
                pl.edits.push_back({'U', p, std::string(1, iu[rng() % 6])});
                mark(p, 1);
            }
            if (U(rng) < cutp && L > 20000) {
                uint32_t len = 2000 + uint32_t(rng() % 3000), p = 1000 + uint32_t(rng() % (L - len - 2000));
                bool clash = false;
                for (auto& e : pl.edits) if (e.pos + 60 > p && e.pos < p + len + 60) clash = true;
                if (!clash) pl.cuts.push_back({p, p + len});
            }
            if (U(rng) < splitp && L > 20000) {
                uint32_t p = 1000 + uint32_t(rng() % (L - 2000));
                pl.splits.push_back(p);
            }
            pl.rc = U(rng) < rcp;
            if (rotate) pl.rotate = uint32_t(rng() % L);
        }
        std::vector<std::pair<std::string, std::string>> contigs;
        std::vector<std::string> tr;
        build_sample(ref, plans, 0, rng, name, contigs, tr);
        std::string path = dir + "/samples/" + name + ".fa";
        std::ofstream o(path);
        for (auto& c : contigs) write_fasta(o, c.first, c.second);
        list << path << '\n';
        for (auto& l : tr) truth << l << '\n';
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            fprintf(stderr, "usage: f2v_simulate ref|sample|random [--options]\n");
            return 1;
        }
        std::string cmd = argv[1];
        auto a = parse_args(argc, argv, 2);
        if (cmd == "ref") return cmd_ref(a);
        if (cmd == "sample") return cmd_sample(a);
        if (cmd == "random") return cmd_random(a);
        fail("unknown command %s", cmd.c_str());
    } catch (const std::exception& e) {
        fprintf(stderr, "f2v_simulate: %s\n", e.what());
        return 1;
    }
}
