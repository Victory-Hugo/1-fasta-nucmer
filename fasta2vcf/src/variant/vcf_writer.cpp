#include "variant/vcf_writer.hpp"

#include <unistd.h>

#include <cstdio>

#include "utils/common.hpp"

namespace f2v {

VcfWriter::VcfWriter(const Options& opt, const Reference& ref, const std::vector<std::string>& samples, int hts_threads) {
    final_path_ = opt.output;
    const char* mode = opt.out_format == "bcf" ? "wb" : opt.out_format == "vcf.gz" ? "wz" : "w";
    bool to_stdout = final_path_ == "-";
    tmp_path_ = to_stdout ? "-" : final_path_ + ".tmp." + std::to_string(getpid());
    index_ = opt.write_index && !to_stdout;

    hdr_ = bcf_hdr_init("w");
    if (!hdr_) fail("bcf_hdr_init failed");
    auto add = [&](const std::string& line) {
        if (bcf_hdr_append(hdr_, line.c_str()) != 0) fail("bad VCF header line: %s", line.c_str());
    };
    add(std::string("##source=") + version_string());
    add("##fasta2vcfCommand=" + opt.command_line);
    add("##reference=file://" + ref.path);
    add(std::string("##fasta2vcfMode=") + mode_name(opt.mode));
    if (opt.input_kind == InputKind::kSchmutzi) {
        add("##fasta2vcfInput=schmutzi");
        add("##fasta2vcfLogFilters=\"min_qual=" + std::to_string(opt.log_min_qual) + ";min_cov=" +
            std::to_string(opt.log_min_cov) + ";mask=" + (opt.log_mask.empty() ? "none" : opt.log_mask) +
            ";insertion_policy=" + opt.log_insertion + "\"");
        add("##fasta2vcfGenotypes=\"Haploid call. 0=reference base called by schmutzi endoCaller passing qual/cov; "
            ".=no reliable call (no coverage, low qual or cov, ambiguous base, masked, unanchored or conflicting "
            "indel, undecided insertion at this junction, reference not ACGT). '*' allele=base removed by an "
            "upstream deletion in this sample.\"");
    } else if (opt.input_kind == InputKind::kGvcf) {
        add("##fasta2vcfInput=gVCF");
        char buf[256];
        snprintf(buf, sizeof buf, "##fasta2vcfGvcfFilters=\"min_dp=%d;min_variant_dp=%d;max_ref_alt_ratio=%g;min_gq=%d\"",
                 opt.gvcf_min_dp, opt.gvcf_min_variant_dp, opt.gvcf_max_ref_alt_ratio, opt.gvcf_min_gq);
        add(buf);
        add("##fasta2vcfGenotypes=\"Haploid GT. 0=reference with gVCF coverage evidence (reference block or "
            "reference-genotype record passing depth/GQ thresholds); .=no reliable evidence (no record, low depth, "
            "failed filter, heterozygous or ambiguous call, conflicting records, reference not ACGT). "
            "'*' allele=base removed by an upstream deletion in this sample.\"");
    } else {
        add("##fasta2vcfInput=FASTA");
        add("##fasta2vcfGenotypes=\"Haploid GT. 0=reference allele with base-level alignment evidence; "
            ".=not reliably genotyped (unaligned, ambiguous base, conflicting or low-confidence alignment, "
            "unobserved indel junction). '*' allele=base removed by an upstream deletion in this sample.\"");
    }
    if (opt.mode == OutputMode::kInformativeSites)
        add("##absentSites=<Model=hom_ref,Description=\"informative-sites output: a reference position absent from "
            "this file was genotyped as reference (0) in every sample, or has a non-ACGT reference base (missing in "
            "every sample). Every missing or non-reference genotype is written explicitly.\">");
    std::string circ;
    for (auto& c : ref.contigs) {
        add("##contig=<ID=" + c.name + ",length=" + std::to_string(c.seq.size()) + ">");
        if (c.circular) circ += (circ.empty() ? "" : ",") + c.name;
    }
    if (!circ.empty()) add("##fasta2vcfCircularContigs=" + circ);
    add("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count for each ALT allele among called samples\">");
    add("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">");
    add("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency for each ALT allele (AC/AN)\">");
    add("##INFO=<ID=F_MISSING,Number=1,Type=Float,Description=\"Fraction of samples with missing genotype\">");
    add(opt.ploidy == 2 ? "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid call written as a homozygous diploid genotype (0/0, 1/1, ./.)\">"
                        : "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Haploid genotype\">");
    for (auto& s : samples)
        if (bcf_hdr_add_sample(hdr_, s.c_str()) != 0) fail("cannot add sample %s", s.c_str());
    if (bcf_hdr_sync(hdr_) != 0) fail("bcf_hdr_sync failed");
    id_pass = bcf_hdr_id2int(hdr_, BCF_DT_ID, "PASS");

    fp_ = hts_open(tmp_path_.c_str(), mode);
    if (!fp_) fail("cannot open output %s", tmp_path_.c_str());
    if (hts_threads > 0 && opt.out_format != "vcf") hts_set_threads(fp_, hts_threads);
    if (bcf_hdr_write(fp_, hdr_) != 0) { abort_files(); fail("cannot write VCF header"); }
    if (index_) {
        // VCF.gz 优先 TBI；参考 contig 超过 TBI 上限（2^29）或输出 BCF 时使用 CSI
        uint64_t maxlen = 0;
        for (auto& c : ref.contigs) maxlen = std::max<uint64_t>(maxlen, c.seq.size());
        bool csi = opt.out_format == "bcf" || maxlen >= (1ULL << 29);
        int min_shift = csi ? 14 : 0;
        final_idx_ = final_path_ + (csi ? ".csi" : ".tbi");
        tmp_idx_ = tmp_path_ + (csi ? ".csi" : ".tbi");
        if (bcf_idx_init(fp_, hdr_, min_shift, tmp_idx_.c_str()) != 0) { abort_files(); fail("cannot initialise index"); }
    }
}

void VcfWriter::write(bcf1_t* rec) {
    if (bcf_write(fp_, hdr_, rec) != 0) fail("error writing record to %s", tmp_path_.c_str());
    ++n_rec_;
}

void VcfWriter::commit() {
    if (index_ && bcf_idx_save(fp_) != 0) { abort_files(); fail("cannot write index"); }
    int rc = hts_close(fp_);
    fp_ = nullptr;
    if (rc != 0) { abort_files(); fail("error closing %s", tmp_path_.c_str()); }
    if (final_path_ != "-") {
        if (rename(tmp_path_.c_str(), final_path_.c_str()) != 0) { abort_files(); fail("cannot rename output"); }
        if (index_ && rename(tmp_idx_.c_str(), final_idx_.c_str()) != 0) fail("cannot rename index");
    }
    committed_ = true;
}

void VcfWriter::abort_files() {
    if (fp_) { hts_close(fp_); fp_ = nullptr; }
    if (tmp_path_ != "-") {
        unlink(tmp_path_.c_str());
        if (!tmp_idx_.empty()) unlink(tmp_idx_.c_str());
    }
}

VcfWriter::~VcfWriter() {
    if (!committed_) abort_files();   // 异常退出时不留下不完整的结果文件
    if (hdr_) bcf_hdr_destroy(hdr_);
}

}  // namespace f2v
