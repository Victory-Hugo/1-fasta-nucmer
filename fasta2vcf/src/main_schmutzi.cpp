// schmutzi2vcf：schmutzi endoCaller 日志 → 单倍体群体 VCF/BCF（与 fasta2vcf 共用群体构建与输出核心）。
#include <cstdio>
#include <exception>

#include "pipeline.hpp"
#include "utils/common.hpp"
#include "utils/config.hpp"

int main(int argc, char** argv) {
    f2v::Options opt;
    opt.input_kind = f2v::InputKind::kSchmutzi;
    opt.tool = "schmutzi2vcf";
    try {
        if (argc == 1) {
            f2v::print_usage(stdout, opt);
            return 1;
        }
        if (f2v::parse_options(argc, argv, opt)) return 0;
        return f2v::run_pipeline(opt);
    } catch (const std::exception& ex) {
        F2V_ERROR("%s", ex.what());
        return 1;
    }
}
