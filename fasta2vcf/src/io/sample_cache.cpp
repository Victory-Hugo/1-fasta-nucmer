#include "io/sample_cache.hpp"

#include <fcntl.h>
#include <unistd.h>

#include <cstdio>

#include "utils/common.hpp"

namespace f2v {

namespace {
const char kMagic[8] = {'F', '2', 'V', 'C', 'A', 'C', 'H', 'E'};

void put_u64(std::vector<uint8_t>& o, uint64_t v) {
    for (int i = 0; i < 8; ++i) o.push_back(uint8_t(v >> (8 * i)));
}
void put_str(std::vector<uint8_t>& o, const std::string& s) {
    put_u64(o, s.size());
    o.insert(o.end(), s.begin(), s.end());
}
uint64_t get_u64(const uint8_t*& p, const uint8_t* end) {
    if (end - p < 8) throw Error("truncated cache header");
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i) v |= uint64_t(p[i]) << (8 * i);
    p += 8;
    return v;
}
std::string get_str(const uint8_t*& p, const uint8_t* end) {
    uint64_t n = get_u64(p, end);
    if (uint64_t(end - p) < n) throw Error("truncated cache header");
    std::string s(reinterpret_cast<const char*>(p), n);
    p += n;
    return s;
}

// 统计字段按固定顺序序列化
template <class F>
void each_stat(SampleStats& s, F f) {
    f(s.query_contigs); f(s.query_bp); f(s.query_n_bp); f(s.aln_total); f(s.aln_used); f(s.aln_low_mapq);
    f(s.aln_low_identity); f(s.aln_short); f(s.called_bp); f(s.missing_bp); f(s.conflict_bp); f(s.ambiguous_bp);
    f(s.n_snp); f(s.n_indel); f(s.n_deleted_bp);
    f(s.gvcf_records); f(s.gvcf_variants); f(s.gvcf_filtered); f(s.gvcf_other_contig);
    f(s.log_sites); f(s.log_insertion_lines); f(s.log_lowconf); f(s.log_masked); f(s.log_ins_uncertain);
}

std::vector<uint8_t> make_header(const CacheKey& key, const CacheMeta& meta, uint64_t body_len, uint64_t body_hash) {
    std::vector<uint8_t> h(kMagic, kMagic + 8);
    put_u64(h, kCacheFormatVersion);
    put_str(h, F2V_VERSION);
    put_u64(h, key.ref_fp);
    put_u64(h, key.params_fp);
    put_u64(h, key.input_fp);
    put_str(h, meta.sample);
    put_u64(h, uint64_t(meta.status));
    put_str(h, meta.message);
    SampleStats st = meta.stats;
    each_stat(st, [&](uint64_t& v) { put_u64(h, v); });
    put_u64(h, body_len);
    put_u64(h, body_hash);
    return h;
}
}  // namespace

uint64_t input_fingerprint(const std::string& path) {
    FileStamp fs = file_stamp(path);
    Hasher h;
    h.add(path).add_u64(fs.ok).add_u64(fs.size).add_u64(uint64_t(fs.mtime_ns));
    return h.value();
}

void write_cache(const std::string& path, const CacheKey& key, const CacheMeta& meta, const std::vector<uint8_t>& body) {
    Hasher bh;
    bh.add(body.data(), body.size());
    std::vector<uint8_t> hdr = make_header(key, meta, body.size(), bh.value());
    std::string tmp = path + ".tmp." + std::to_string(getpid());
    FILE* fp = fopen(tmp.c_str(), "wb");
    if (!fp) fail("cannot write cache file %s", tmp.c_str());
    bool ok = fwrite(hdr.data(), 1, hdr.size(), fp) == hdr.size() &&
              (body.empty() || fwrite(body.data(), 1, body.size(), fp) == body.size());
    ok = (fflush(fp) == 0) && ok;
    ok = (fclose(fp) == 0) && ok;
    if (!ok || rename(tmp.c_str(), path.c_str()) != 0) {
        unlink(tmp.c_str());
        fail("cannot write cache file %s", path.c_str());
    }
}

bool read_cache(const std::string& path, const CacheKey& key, CacheMeta& meta, std::vector<uint8_t>* body) {
    FILE* fp = fopen(path.c_str(), "rb");
    if (!fp) return false;
    std::vector<uint8_t> buf(1 << 16);
    size_t n = fread(buf.data(), 1, buf.size(), fp);
    try {
        const uint8_t* p = buf.data();
        const uint8_t* end = p + n;
        if (n < 8 || memcmp(p, kMagic, 8) != 0) throw Error("bad magic");
        p += 8;
        if (get_u64(p, end) != kCacheFormatVersion) throw Error("format");
        if (get_str(p, end) != F2V_VERSION) throw Error("version");
        if (get_u64(p, end) != key.ref_fp) throw Error("ref");
        if (get_u64(p, end) != key.params_fp) throw Error("params");
        if (get_u64(p, end) != key.input_fp) throw Error("input");
        meta.sample = get_str(p, end);
        meta.status = SampleStatus(get_u64(p, end));
        meta.message = get_str(p, end);
        each_stat(meta.stats, [&](uint64_t& v) { v = get_u64(p, end); });
        meta.body_len = get_u64(p, end);
        uint64_t body_hash = get_u64(p, end);
        meta.body_offset = uint64_t(p - buf.data());
        if (fseeko(fp, 0, SEEK_END) != 0 || uint64_t(ftello(fp)) != meta.body_offset + meta.body_len)
            throw Error("size");
        if (body) {
            body->resize(meta.body_len);
            if (fseeko(fp, off_t(meta.body_offset), SEEK_SET) != 0 ||
                (meta.body_len && fread(body->data(), 1, meta.body_len, fp) != meta.body_len))
                throw Error("read");
            Hasher bh;
            bh.add(body->data(), body->size());
            if (bh.value() != body_hash) throw Error("checksum");
        }
    } catch (const Error&) {
        fclose(fp);
        return false;
    }
    fclose(fp);
    return true;
}

void read_cache_range(const std::string& path, uint64_t offset, uint32_t len, std::vector<uint8_t>& buf) {
    buf.resize(len);
    if (len == 0) return;
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) fail("cannot open cache %s", path.c_str());
    size_t got = 0;
    while (got < len) {
        ssize_t r = pread(fd, buf.data() + got, len - got, off_t(offset + got));
        if (r <= 0) { close(fd); fail("cannot read cache %s", path.c_str()); }
        got += size_t(r);
    }
    close(fd);
}

}  // namespace f2v
