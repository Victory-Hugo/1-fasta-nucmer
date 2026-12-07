// 基因型解析引擎单元测试：用手工构造的短序列比对直接检验边界情况。
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "genotype/calls.hpp"
#include "genotype/haplotype.hpp"
#include "io/fasta.hpp"
#include "utils/common.hpp"
#include "utils/config.hpp"

using namespace f2v;

static int g_fail = 0, g_pass = 0;
#define CHECK(cond)                                                              \
    do {                                                                         \
        if (cond) ++g_pass;                                                      \
        else { ++g_fail; fprintf(stderr, "  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); } \
    } while (0)

static Reference make_ref(const std::vector<std::string>& seqs, bool circular = false) {
    Reference r;
    for (size_t i = 0; i < seqs.size(); ++i) {
        RefContig c;
        c.name = "c" + std::to_string(i);
        c.seq = seqs[i];
        c.circular = circular;
        r.by_name[c.name] = int(i);
        r.contigs.push_back(c);
        r.total_len += c.seq.size();
    }
    return r;
}

static uint32_t C(uint32_t len, char op) {
    const char* ops = "MIDNSHP=X";
    uint32_t k = 0;
    while (ops[k] != op) ++k;
    return len << 4 | k;
}

static RawAlignment aln(int rid, uint32_t rs, uint32_t re, const std::string& q, std::vector<uint32_t> cig, int mapq = 60) {
    RawAlignment a;
    a.rid = rid, a.rs = rs, a.re = re, a.qseq = q, a.cigar = std::move(cig), a.mapq = mapq;
    return a;
}

static GenotypeParams gp0() {
    GenotypeParams g;
    g.min_identity = 0.5;
    g.end_rescue = 0;
    return g;
}

static SampleCalls run(const Reference& ref, const std::vector<RawAlignment>& a, GenotypeParams g = gp0()) {
    SampleCalls sc;
    build_sample_calls(ref, a, g, sc);
    return sc;
}

static const Event* ev_at(const ContigCalls& cc, uint32_t p) {
    for (auto& e : cc.events)
        if (e.pos == p) return &e;
    return nullptr;
}
static bool called(const ContigCalls& cc, uint32_t p) {
    for (auto& iv : cc.called)
        if (p >= iv.s && p < iv.e) return true;
    return false;
}
static bool jb(const ContigCalls& cc, uint32_t p) {
    for (auto x : cc.jbreak)
        if (x == p) return true;
    return false;
}

int main() {
    //                      0123456789012345678901234567890
    const std::string R0 = "ACGTACGGTCAGTTTTTGCATGCCAGTCGAT";
    const uint32_t L = uint32_t(R0.size());
    Reference ref = make_ref({R0});

    fprintf(stderr, "identical full-length alignment\n");
    {
        auto sc = run(ref, {aln(0, 0, L, R0, {C(L, 'M')})});
        CHECK(sc.contigs[0].called.size() == 1 && sc.contigs[0].called[0].s == 0 && sc.contigs[0].called[0].e == L);
        CHECK(sc.contigs[0].events.empty());
        CHECK(jb(sc.contigs[0], L - 1));   // 线性末端
        CHECK(sc.status == SampleStatus::kOk);
    }
    fprintf(stderr, "SNP and query N\n");
    {
        std::string q = R0;
        q[5] = 'T';
        q[9] = 'N';
        auto sc = run(ref, {aln(0, 0, L, q, {C(L, 'M')})});
        const Event* e = ev_at(sc.contigs[0], 5);
        CHECK(e && e->kind == kEvSnp && e->base == 'T');
        CHECK(!called(sc.contigs[0], 9));
        CHECK(called(sc.contigs[0], 8) && called(sc.contigs[0], 10));
    }
    fprintf(stderr, "deletion inside homopolymer is left-aligned; deleted bases are not reference\n");
    {
        // 删除 TTTTT 中的一个 T：比对给出最右位置，应左移到 T 串起点
        std::string q = R0.substr(0, 16) + R0.substr(17);
        auto sc = run(ref, {aln(0, 0, L, q, {C(16, 'M'), C(1, 'D'), C(L - 17, 'M')})});
        const Event* a = ev_at(sc.contigs[0], 11);   // 锚定碱基 G(11)，删除位点 12
        CHECK(a && a->kind == kEvAnchor && a->span == 2 && a->allele == "G");
        const Event* d = ev_at(sc.contigs[0], 12);
        CHECK(d && d->kind == kEvDeleted);
        CHECK(!ev_at(sc.contigs[0], 16));
        CHECK(called(sc.contigs[0], 12));
    }
    fprintf(stderr, "insertion left-aligned and anchored\n");
    {
        // 在 TTTTT 之后插入 T：应左移到 G(11) 之后
        std::string q = R0.substr(0, 17) + "T" + R0.substr(17);
        auto sc = run(ref, {aln(0, 0, L, q, {C(17, 'M'), C(1, 'I'), C(L - 17, 'M')})});
        const Event* a = ev_at(sc.contigs[0], 11);
        CHECK(a && a->kind == kEvAnchor && a->allele == "GT" && a->span == 1);
    }
    fprintf(stderr, "insertion containing N makes the anchor missing\n");
    {
        std::string q = R0.substr(0, 6) + "ANA" + R0.substr(6);
        auto sc = run(ref, {aln(0, 0, L, q, {C(6, 'M'), C(3, 'I'), C(L - 6, 'M')})});
        CHECK(!called(sc.contigs[0], 5));
    }
    fprintf(stderr, "SNP adjacent to a deletion: complex allele\n");
    {
        // 位点 5 C->G，删除 6-7
        std::string q = R0.substr(0, 5) + "G" + R0.substr(8);
        auto sc = run(ref, {aln(0, 0, L, q, {C(6, 'M'), C(2, 'D'), C(L - 8, 'M')})});
        const Event* a = ev_at(sc.contigs[0], 5);
        CHECK(a && a->kind == kEvAnchor && a->allele == "G" && a->span == 3 && a->base == 'G');
    }
    fprintf(stderr, "partial coverage: uncovered is missing, interval ends break junctions\n");
    {
        auto sc = run(ref, {aln(0, 5, 20, R0.substr(5, 15), {C(15, 'M')})});
        CHECK(!called(sc.contigs[0], 4) && called(sc.contigs[0], 5) && called(sc.contigs[0], 19) && !called(sc.contigs[0], 20));
        CHECK(jb(sc.contigs[0], 19));
    }
    fprintf(stderr, "two adjacent alignments: junction unobserved\n");
    {
        auto sc = run(ref, {aln(0, 0, 12, R0.substr(0, 12), {C(12, 'M')}), aln(0, 12, L, R0.substr(12), {C(L - 12, 'M')})});
        CHECK(called(sc.contigs[0], 11) && called(sc.contigs[0], 12));
        CHECK(jb(sc.contigs[0], 11));
        CHECK(!jb(sc.contigs[0], 10));
    }
    fprintf(stderr, "overlapping consistent alignments are merged; conflicting base is missing\n");
    {
        std::string q2 = R0;
        q2[14] = 'A';
        auto sc = run(ref, {aln(0, 0, 20, R0.substr(0, 20), {C(20, 'M')}), aln(0, 10, L, q2.substr(10), {C(L - 10, 'M')})});
        CHECK(!called(sc.contigs[0], 14));
        CHECK(called(sc.contigs[0], 13) && called(sc.contigs[0], 15));
        CHECK(!jb(sc.contigs[0], 19));   // 由第二条比对连续观测
        CHECK(sc.stats.conflict_bp == 1);
    }
    fprintf(stderr, "low MAPQ, secondary and low identity alignments are not used\n");
    {
        RawAlignment s = aln(0, 0, L, R0, {C(L, 'M')});
        s.primary = false;
        auto sc = run(ref, {aln(0, 0, L, R0, {C(L, 'M')}, 3), s});
        CHECK(sc.contigs[0].called.empty());
        CHECK(sc.status == SampleStatus::kNoAlignment);
        std::string q = R0;
        for (int i = 0; i < 12; ++i) q[i * 2] = q[i * 2] == 'A' ? 'C' : 'A';
        GenotypeParams g = gp0();
        g.min_identity = 0.9;
        auto sc2 = run(ref, {aln(0, 0, L, q, {C(L, 'M')})}, g);
        CHECK(sc2.contigs[0].called.empty() && sc2.stats.aln_low_identity == 1);
    }
    fprintf(stderr, "reference ambiguous base is never called\n");
    {
        std::string r = R0;
        r[7] = 'N';
        Reference rn = make_ref({r});
        auto sc = run(rn, {aln(0, 0, L, R0, {C(L, 'M')})});
        CHECK(!called(sc.contigs[0], 7));
    }
    fprintf(stderr, "end rescue at linear reference ends\n");
    {
        std::string q = R0;
        q[0] = 'T';
        q[L - 1] = 'C';
        RawAlignment a = aln(0, 2, L - 2, q.substr(2, L - 4), {C(L - 4, 'M')});
        a.qpre_len = 2, a.qpre_tail = q.substr(0, 2), a.qsuf_len = 2, a.qsuf_head = q.substr(L - 2);
        GenotypeParams g = gp0();
        g.end_rescue = 5;
        auto sc = run(ref, {a}, g);
        CHECK(called(sc.contigs[0], 0) && called(sc.contigs[0], L - 1));
        const Event* e0 = ev_at(sc.contigs[0], 0);
        const Event* e1 = ev_at(sc.contigs[0], L - 1);
        CHECK(e0 && e0->kind == kEvSnp && e0->base == 'T');
        CHECK(e1 && e1->kind == kEvSnp && e1->base == 'C');
        // 未比对的查询长度与参考末端不等长：不补救
        a.qpre_len = 3;
        auto sc2 = run(ref, {a}, g);
        CHECK(!called(sc2.contigs[0], 0));
    }
    fprintf(stderr, "circular: rotated-index alignment maps back across the origin\n");
    {
        Reference rc = make_ref({R0}, true);
        uint32_t sh = rot_shift(L);
        std::string B = R0.substr(sh) + R0.substr(0, sh);
        std::string q = B;
        q[L - sh + 1] = 'G';   // 原坐标 1：C -> G
        RawAlignment a = aln(0, 0, L, q, {C(L, 'M')});
        a.rotated = true;
        auto sc = run(rc, {a});
        const Event* e = ev_at(sc.contigs[0], 1);
        CHECK(e && e->kind == kEvSnp && e->base == 'G');
        CHECK(sc.contigs[0].called.size() == 1 && sc.contigs[0].called[0].e == L);
        CHECK(!jb(sc.contigs[0], L - 1));  // 跨原点连接被观测
        CHECK(jb(sc.contigs[0], sh - 1));  // 旋转副本的两端在原坐标 sh-1|sh 处断开
    }
    fprintf(stderr, "multi-contig reference keeps coordinates separate\n");
    {
        Reference r2 = make_ref({R0, "TTGACCATGGCAATGCCGTA"});
        std::string q = "TTGACCATGCCAATGCCGTA";
        auto sc = run(r2, {aln(1, 0, 20, q, {C(20, 'M')})});
        CHECK(sc.contigs[0].called.empty());
        const Event* e = ev_at(sc.contigs[1], 9);
        CHECK(e && e->base == 'C');
    }
    fprintf(stderr, "encode/decode round trip across blocks\n");
    {
        SampleCalls sc;
        sc.contigs.resize(2);
        uint32_t L0 = kBlockSize * 2 + 100, L1 = 50;
        sc.contigs[0].called = {{0, 10}, {kBlockSize - 5, kBlockSize + 5}, {kBlockSize * 2, L0}};
        sc.contigs[0].jbreak = {9, kBlockSize + 4};
        Event e;
        e.pos = kBlockSize - 1, e.kind = kEvAnchor, e.base = 'A', e.span = 4, e.allele = "AGG";
        sc.contigs[0].events.push_back(e);
        Event d;
        d.pos = kBlockSize, d.kind = kEvDeleted;
        sc.contigs[0].events.push_back(d);
        sc.contigs[1].called = {{0, L1}};
        std::vector<uint8_t> body;
        encode_calls(sc, {L0, L1}, body);
        SampleCalls back = decode_calls(body.data(), body.size(), {L0, L1});
        CHECK(back.contigs[0].called.size() == 3 && back.contigs[0].called[1].s == kBlockSize - 5 && back.contigs[0].called[1].e == kBlockSize + 5);
        CHECK(back.contigs[0].jbreak == sc.contigs[0].jbreak);
        CHECK(back.contigs[0].events.size() == 2 && back.contigs[0].events[0].allele == "AGG" && back.contigs[0].events[0].span == 4);
        CHECK(back.contigs[1].called.size() == 1 && back.contigs[1].called[0].e == L1);
    }
    fprintf(stderr, "YAML subset parser\n");
    {
        std::string p = "/tmp/f2v_unit_" + std::to_string(getpid()) + ".yaml";
        std::ofstream(p) << "# c\nreference:\n  fasta: \"a b.fa\"   # x\n  circular:\n    - chrM\n    - p1\noutput:\n  mode: all-sites\n  list: [a, 'b']\n";
        auto kv = parse_yaml_file(p);
        CHECK(kv["reference.fasta"] == "a b.fa");
        CHECK(kv["reference.circular"] == "chrM\np1");
        CHECK(kv["output.mode"] == "all-sites");
        CHECK(kv["output.list"] == "a\nb");
        unlink(p.c_str());
    }
    fprintf(stderr, "%d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
