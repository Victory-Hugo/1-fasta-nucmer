// FASTA → Minimap2 API → 单倍体基因型重建 → 群体基因型构建 → VCF/BCF 的完整流程。
#pragma once

#include "utils/config.hpp"

namespace f2v {

// 返回进程退出码：0 成功；2 存在失败样本且未允许跳过；其他错误以异常抛出。
int run_pipeline(Options& opt);

}  // namespace f2v
