#include "genotype/calls.hpp"

#include <algorithm>

#include "utils/common.hpp"

namespace f2v {

const char* status_name(SampleStatus s) {
    switch (s) {
        case SampleStatus::kOk: return "ok";
        case SampleStatus::kNoAlignment: return "no_alignment";
        case SampleStatus::kFailed: return "failed";
    }
    return "?";
}

static void put_u32(std::vector<uint8_t>& out, size_t at, uint32_t v) {
    out[at] = uint8_t(v);
    out[at + 1] = uint8_t(v >> 8);
    out[at + 2] = uint8_t(v >> 16);
    out[at + 3] = uint8_t(v >> 24);
}
static uint32_t get_u32(const uint8_t* p) {
    return uint32_t(p[0]) | uint32_t(p[1]) << 8 | uint32_t(p[2]) << 16 | uint32_t(p[3]) << 24;
}

// 布局：u32 n_contig；每个 contig 一个 u32 n_block；随后是全部分块的 u32 起始偏移
// （外加一个结尾偏移），最后是各分块段。
void encode_calls(const SampleCalls& sc, const std::vector<uint32_t>& contig_len, std::vector<uint8_t>& out) {
    out.clear();
    const size_t nc = contig_len.size();
    if (sc.contigs.size() != nc) throw Error("encode_calls: contig count mismatch");
    std::vector<uint32_t> nblk(nc);
    size_t total_blk = 0;
    for (size_t c = 0; c < nc; ++c) {
        nblk[c] = (contig_len[c] + kBlockSize - 1) / kBlockSize;
        total_blk += nblk[c];
    }
    size_t table = 4 + 4 * nc;
    out.resize(table + 4 * (total_blk + 1));
    put_u32(out, 0, uint32_t(nc));
    for (size_t c = 0; c < nc; ++c) put_u32(out, 4 + 4 * c, nblk[c]);
    size_t bi = 0;
    for (size_t c = 0; c < nc; ++c) {
        const ContigCalls& cc = sc.contigs[c];
        size_t iv = 0, jb = 0, ev = 0;
        for (uint32_t b = 0; b < nblk[c]; ++b, ++bi) {
            uint32_t b0 = b * kBlockSize, b1 = std::min<uint64_t>(uint64_t(b0) + kBlockSize, contig_len[c]);
            put_u32(out, table + 4 * bi, uint32_t(out.size()));
            // 区间按分块裁剪
            while (iv < cc.called.size() && cc.called[iv].e <= b0) ++iv;
            std::vector<Interval> loc;
            for (size_t k = iv; k < cc.called.size() && cc.called[k].s < b1; ++k)
                loc.push_back({std::max(cc.called[k].s, b0), std::min(cc.called[k].e, b1)});
            put_varint(out, loc.size());
            uint32_t prev = b0;
            for (auto& x : loc) {
                put_varint(out, x.s - prev);
                put_varint(out, x.e - x.s);
                prev = x.e;
            }
            size_t j0 = jb;
            while (jb < cc.jbreak.size() && cc.jbreak[jb] < b1) ++jb;
            put_varint(out, jb - j0);
            prev = b0;
            for (size_t k = j0; k < jb; ++k) {
                put_varint(out, cc.jbreak[k] - prev);
                prev = cc.jbreak[k];
            }
            size_t e0 = ev;
            while (ev < cc.events.size() && cc.events[ev].pos < b1) ++ev;
            put_varint(out, ev - e0);
            prev = b0;
            for (size_t k = e0; k < ev; ++k) {
                const Event& e = cc.events[k];
                put_varint(out, e.pos - prev);
                prev = e.pos;
                out.push_back(e.kind);
                out.push_back(uint8_t(e.base));
                out.push_back(e.flags);
                if (e.kind == kEvAnchor) {
                    put_varint(out, e.span);
                    put_varint(out, e.allele.size());
                    out.insert(out.end(), e.allele.begin(), e.allele.end());
                }
            }
        }
    }
    put_u32(out, table + 4 * bi, uint32_t(out.size()));
    if (out.size() >= (1ULL << 32)) throw Error("per-sample call data exceeds 4 GiB");
}

BlockSpan block_span(const uint8_t* body, size_t len, int contig, uint32_t block) {
    if (len < 4) throw Error("corrupt call data");
    uint32_t nc = get_u32(body);
    if (uint32_t(contig) >= nc) throw Error("contig index out of range in call data");
    size_t table = 4 + 4 * size_t(nc);
    size_t bi = 0;
    for (int c = 0; c < contig; ++c) bi += get_u32(body + 4 + 4 * c);
    uint32_t nb = get_u32(body + 4 + 4 * contig);
    if (block >= nb) throw Error("block index out of range in call data");
    bi += block;
    BlockSpan s;
    s.begin = get_u32(body + table + 4 * bi);
    s.end = get_u32(body + table + 4 * (bi + 1));
    if (s.end < s.begin || s.end > len) throw Error("corrupt call data offsets");
    return s;
}

void decode_block(const uint8_t* p, const uint8_t* end, uint32_t b0, BlockDecoded& out) {
    ByteReader r{p, end};
    uint64_t n = r.varint();
    uint32_t prev = b0;
    for (uint64_t i = 0; i < n; ++i) {
        uint32_t s = prev + uint32_t(r.varint());
        uint32_t e = s + uint32_t(r.varint());
        out.called.push_back({s, e});
        prev = e;
    }
    n = r.varint();
    prev = b0;
    for (uint64_t i = 0; i < n; ++i) {
        prev += uint32_t(r.varint());
        out.jbreak.push_back(prev);
    }
    n = r.varint();
    prev = b0;
    for (uint64_t i = 0; i < n; ++i) {
        EventView v;
        prev += uint32_t(r.varint());
        v.pos = prev;
        v.kind = r.byte();
        v.base = char(r.byte());
        v.flags = r.byte();
        v.span = 1;
        v.allele = nullptr;
        v.allele_len = 0;
        if (v.kind == kEvAnchor) {
            v.span = uint32_t(r.varint());
            v.allele_len = uint32_t(r.varint());
            v.allele = reinterpret_cast<const char*>(r.take(v.allele_len));
        }
        out.events.push_back(v);
    }
}

SampleCalls decode_calls(const uint8_t* body, size_t len, const std::vector<uint32_t>& contig_len) {
    SampleCalls sc;
    sc.contigs.resize(contig_len.size());
    for (size_t c = 0; c < contig_len.size(); ++c) {
        uint32_t nb = (contig_len[c] + kBlockSize - 1) / kBlockSize;
        ContigCalls& cc = sc.contigs[c];
        for (uint32_t b = 0; b < nb; ++b) {
            BlockSpan s = block_span(body, len, int(c), b);
            BlockDecoded d;
            decode_block(body + s.begin, body + s.end, b * kBlockSize, d);
            for (auto& x : d.called) {
                if (!cc.called.empty() && cc.called.back().e == x.s) cc.called.back().e = x.e;
                else cc.called.push_back(x);
            }
            cc.jbreak.insert(cc.jbreak.end(), d.jbreak.begin(), d.jbreak.end());
            for (auto& v : d.events) {
                Event e;
                e.pos = v.pos, e.kind = v.kind, e.base = v.base, e.flags = v.flags, e.span = v.span;
                if (v.allele) e.allele.assign(v.allele, v.allele_len);
                cc.events.push_back(std::move(e));
            }
        }
    }
    return sc;
}

}  // namespace f2v
