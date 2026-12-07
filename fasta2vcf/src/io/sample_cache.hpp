// 每样本紧凑二进制缓存：用于断点续跑与内存不足时的溢写。
// 头部记录格式版本、软件版本、参考指纹、参数指纹与输入文件指纹，任一不符即视为过期。
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "genotype/calls.hpp"

namespace f2v {

constexpr uint32_t kCacheFormatVersion = 3;

struct CacheKey {
    uint64_t ref_fp = 0;
    uint64_t params_fp = 0;
    uint64_t input_fp = 0;
};

struct CacheMeta {
    std::string sample;
    SampleStatus status = SampleStatus::kOk;
    std::string message;
    SampleStats stats;
    uint64_t body_offset = 0;   // body 在文件中的起始偏移
    uint64_t body_len = 0;
};

// 原子写入（先写临时文件再 rename）。
void write_cache(const std::string& path, const CacheKey& key, const CacheMeta& meta, const std::vector<uint8_t>& body);
// 读取并校验头部；load_body=false 时只取元数据与 body 位置。键不匹配或文件损坏返回 false。
bool read_cache(const std::string& path, const CacheKey& key, CacheMeta& meta, std::vector<uint8_t>* body);
// 从缓存文件读取 body 的一段。
void read_cache_range(const std::string& path, uint64_t offset, uint32_t len, std::vector<uint8_t>& buf);

uint64_t input_fingerprint(const std::string& path);   // 路径 + 大小 + 修改时间（纳秒）

}  // namespace f2v
