// 由逐位点证据构建单样本稀疏判定结果（gVCF、schmutzi 日志等表格式输入共用）。
//
// 用法：对每个 contig 声明有证据的区间（cover）、不可判定的区间（remove）、变异（variant）
// 与连接不确定的位点（junction_unknown），最后 finish 生成 SampleCalls：
//   called = cover − remove − 参考非 ACGT；锚定 indel 覆盖的区间不完整可判定时整体作缺失；
//   每个 called 区间末端及 junction_unknown 位点记为 jbreak（不能断言其后没有插入或删除）。
#pragma once

#include <string>
#include <vector>

#include "genotype/calls.hpp"
#include "io/fasta.hpp"

namespace f2v {

class CallBuilder {
public:
    CallBuilder(const Reference& ref, SampleStats& st);
    void cover(int rid, uint32_t s, uint32_t e);    // [s, e) 有可靠证据
    void remove(int rid, uint32_t s, uint32_t e);   // [s, e) 不可判定（优先于 cover）
    // 样本在参考 pos 起的序列 r 处为 a：去公共后缀/前缀后，等长为 SNP，不等长为锚定 indel
    void variant(int rid, uint32_t pos, std::string r, std::string a);
    void junction_unknown(int rid, uint32_t p);     // p 与 p+1 之间是否有插入或删除未知
    // 生成结果并填写 called_bp / missing_bp；无任何可判定位点时状态为 kNoAlignment（message 为 empty_msg）
    void finish(SampleCalls& sc, const char* empty_msg);

private:
    struct Contig {
        std::vector<Interval> cov, rm;
        std::vector<Event> ev;
        std::vector<uint32_t> jb;
    };
    const Reference& ref_;
    SampleStats& st_;
    std::vector<Contig> c_;
};

}  // namespace f2v
