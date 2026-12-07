#include "io/fasta.hpp"

#include <zlib.h>

#include <fstream>

#include <dirent.h>
#include <sys/stat.h>

#include <algorithm>
#include <cstring>
#include <unordered_set>

#include "htslib/kseq.h"
#include "utils/common.hpp"

KSEQ_INIT(gzFile, gzread)

namespace f2v {

std::vector<SeqRecord> read_fasta(const std::string& path, bool mask_ambiguous) {
    gzFile fp = gzopen(path.c_str(), "r");
    if (!fp) fail("cannot open FASTA: %s", path.c_str());
    gzbuffer(fp, 1 << 18);
    kseq_t* ks = kseq_init(fp);
    std::vector<SeqRecord> out;
    int ret;
    while ((ret = kseq_read(ks)) >= 0) {
        SeqRecord r;
        r.name.assign(ks->name.s, ks->name.l);
        r.seq.resize(ks->seq.l);
        for (size_t i = 0; i < ks->seq.l; ++i) {
            char c = char(toupper((unsigned char)ks->seq.s[i]));
            if (mask_ambiguous && !is_acgt(c)) c = 'N';
            r.seq[i] = c;
        }
        out.push_back(std::move(r));
    }
    kseq_destroy(ks);
    gzclose(fp);
    if (ret < -1) fail("malformed FASTA (truncated or quality mismatch): %s", path.c_str());
    return out;
}

Reference load_reference(const std::string& path, bool circular_all,
                         const std::vector<std::string>& circular_contigs) {
    Reference ref;
    ref.path = path;
    auto recs = read_fasta(path, false);
    if (recs.empty()) fail("reference FASTA has no sequences: %s", path.c_str());
    std::unordered_set<std::string> circ(circular_contigs.begin(), circular_contigs.end());
    Hasher h;
    for (auto& r : recs) {
        if (r.seq.empty()) fail("reference contig '%s' is empty", r.name.c_str());
        if (r.seq.size() >= (1ULL << 31)) fail("reference contig '%s' is too long", r.name.c_str());
        if (ref.by_name.count(r.name)) fail("duplicate reference contig name '%s'", r.name.c_str());
        for (char c : r.seq)
            if (!isalpha((unsigned char)c) && c != '*' && c != '-')
                fail("reference contig '%s' contains invalid character '%c'", r.name.c_str(), c);
        RefContig c;
        c.name = r.name;
        c.seq = std::move(r.seq);
        c.circular = circular_all || circ.count(c.name);
        circ.erase(c.name);
        ref.by_name[c.name] = int(ref.contigs.size());
        ref.total_len += c.seq.size();
        h.add(c.name).add(c.seq).add_u64(c.circular);
        ref.contigs.push_back(std::move(c));
    }
    if (!circ.empty()) fail("--circular names a contig absent from the reference: %s", circ.begin()->c_str());
    ref.fingerprint = h.value();
    return ref;
}

std::string sample_name_from_path(const std::string& path) {
    std::string b = path_basename(path);
    for (const char* ext : {".gz", ".bgz"})
        if (ends_with(b, ext)) b.resize(b.size() - strlen(ext));
    for (const char* ext : {".endo.log", ".log", ".g.vcf", ".gvcf", ".vcf", ".fasta", ".fa", ".fna", ".fas", ".fsa", ".seq"})
        if (ends_with(b, ext)) { b.resize(b.size() - strlen(ext)); break; }
    return b;
}

static bool has_input_ext(const std::string& f, InputKind kind) {
    std::string b = f;
    for (const char* ext : {".gz", ".bgz"})
        if (ends_with(b, ext)) b.resize(b.size() - strlen(ext));
    if (kind == InputKind::kGvcf) return ends_with(b, ".vcf") || ends_with(b, ".gvcf");
    if (kind == InputKind::kSchmutzi) return ends_with(b, ".log");
    for (const char* ext : {".fasta", ".fa", ".fna", ".fas", ".fsa"})
        if (ends_with(b, ext)) return true;
    return false;
}

// 目录输入：扫描其中的输入文件（不递归），按文件名排序
static std::vector<SampleInput> scan_dir(const std::string& dir, InputKind kind) {
    std::vector<std::string> files;
    if (DIR* d = opendir(dir.c_str())) {
        while (dirent* e = readdir(d)) {
            std::string f = e->d_name;
            if (f[0] == '.' || !has_input_ext(f, kind)) continue;
            std::string p = path_join(dir, f);
            struct stat sb;
            if (stat(p.c_str(), &sb) == 0 && S_ISREG(sb.st_mode)) files.push_back(p);
        }
        closedir(d);
    } else {
        fail("cannot open input directory: %s", dir.c_str());
    }
    std::sort(files.begin(), files.end());
    std::vector<SampleInput> out;
    for (auto& p : files) out.push_back({sample_name_from_path(p), p, false});
    if (out.empty())
        fail(kind == InputKind::kGvcf       ? "no gVCF files (.g.vcf/.gvcf/.vcf[.gz]) in directory: %s"
             : kind == InputKind::kSchmutzi ? "no schmutzi logs (.endo.log/.log[.gz]) in directory: %s"
                                            : "no FASTA files (.fa/.fasta/.fna/.fas/.fsa[.gz]) in directory: %s",
             dir.c_str());
    return out;
}

std::vector<SampleInput> read_sample_list(const std::string& path, InputKind kind) {
    struct stat ds;
    if (stat(path.c_str(), &ds) == 0 && S_ISDIR(ds.st_mode)) return scan_dir(path, kind);
    std::ifstream in(path);
    if (!in) fail("cannot open input list: %s", path.c_str());
    std::vector<SampleInput> out;
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        std::string t = trim(line);
        if (t.empty() || t[0] == '#') continue;
        SampleInput s;
        size_t tab = t.find('\t');
        if (tab != std::string::npos) {
            s.name = trim(t.substr(0, tab));
            s.path = trim(t.substr(tab + 1));
            s.explicit_name = true;
            struct stat a, b;
            if (stat(s.name.c_str(), &a) == 0 && S_ISREG(a.st_mode) && stat(s.path.c_str(), &b) != 0)
                std::swap(s.name, s.path);   // "路径<TAB>样本名"
        } else {
            s.path = t;
            s.name = sample_name_from_path(t);
        }
        if (s.name.empty() || s.path.empty()) fail("%s:%d: malformed line", path.c_str(), lineno);
        struct stat sb;
        if (stat(s.path.c_str(), &sb) == 0 && S_ISDIR(sb.st_mode)) {   // 目录不是样本（如 find 输出的首行）
            F2V_WARN("%s:%d: skipped directory entry %s", path.c_str(), lineno, s.path.c_str());
            continue;
        }
        out.push_back(std::move(s));
    }
    if (out.empty()) fail("input list has no samples: %s", path.c_str());
    return out;
}

void check_sample_names(const std::vector<SampleInput>& in) {
    std::unordered_set<std::string> names;
    for (auto& s : in) {
        if (s.name.empty()) fail("empty sample name for %s", s.path.c_str());
        for (char c : s.name)
            if (isspace((unsigned char)c)) fail("sample name contains whitespace: '%s' (%s)", s.name.c_str(), s.path.c_str());
        if (!names.insert(s.name).second) fail("duplicate sample name '%s' (%s)", s.name.c_str(), s.path.c_str());
    }
}

}  // namespace f2v
