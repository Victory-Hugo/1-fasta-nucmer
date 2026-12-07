// 通用工具：日志、计时、哈希、变长整数编码、字符串与文件辅助函数。
#pragma once

#include <chrono>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace f2v {

// ------------------------------------------------------------------ 日志
// 日志与进度一律写标准错误，标准输出保留给 VCF/BCF 数据流。
enum class LogLevel { kError = 0, kWarn = 1, kInfo = 2, kDebug = 3 };
void set_log_level(LogLevel lv);
LogLevel log_level();
void log_msg(LogLevel lv, const char* fmt, ...) __attribute__((format(printf, 2, 3)));
#define F2V_INFO(...) ::f2v::log_msg(::f2v::LogLevel::kInfo, __VA_ARGS__)
#define F2V_WARN(...) ::f2v::log_msg(::f2v::LogLevel::kWarn, __VA_ARGS__)
#define F2V_ERROR(...) ::f2v::log_msg(::f2v::LogLevel::kError, __VA_ARGS__)
#define F2V_DEBUG(...) ::f2v::log_msg(::f2v::LogLevel::kDebug, __VA_ARGS__)

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};
[[noreturn]] void fail(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

// ------------------------------------------------------------------ 计时
class Timer {
public:
    Timer() : t0_(std::chrono::steady_clock::now()) {}
    double seconds() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
    }
    void reset() { t0_ = std::chrono::steady_clock::now(); }
private:
    std::chrono::steady_clock::time_point t0_;
};
double cpu_seconds();         // 进程累计 CPU 时间（用户 + 系统）
long peak_rss_kb();           // 进程峰值常驻内存

// ------------------------------------------------------------------ 哈希
// 64 位 FNV-1a 的分块版本：用于参考、参数与输入指纹（非密码学用途）。
class Hasher {
public:
    Hasher& add(const void* data, size_t n);
    Hasher& add(const std::string& s) { add_u64(s.size()); return add(s.data(), s.size()); }
    Hasher& add_u64(uint64_t v) { return add(&v, sizeof v); }
    Hasher& add_f64(double v) { return add(&v, sizeof v); }
    uint64_t value() const { return h_; }
private:
    uint64_t h_ = 1469598103934665603ULL;
};
std::string hex64(uint64_t v);

// ------------------------------------------------------------------ 变长整数
inline void put_varint(std::vector<uint8_t>& out, uint64_t v) {
    while (v >= 0x80) { out.push_back(uint8_t(v) | 0x80); v >>= 7; }
    out.push_back(uint8_t(v));
}
struct ByteReader {
    const uint8_t* p;
    const uint8_t* end;
    uint64_t varint() {
        uint64_t v = 0;
        int shift = 0;
        while (true) {
            if (p >= end) throw Error("truncated varint in cache data");
            uint8_t b = *p++;
            v |= uint64_t(b & 0x7f) << shift;
            if (!(b & 0x80)) break;
            shift += 7;
            if (shift > 63) throw Error("corrupt varint in cache data");
        }
        return v;
    }
    uint8_t byte() {
        if (p >= end) throw Error("truncated cache data");
        return *p++;
    }
    const uint8_t* take(size_t n) {
        if (size_t(end - p) < n) throw Error("truncated cache data");
        const uint8_t* r = p;
        p += n;
        return r;
    }
};

// ------------------------------------------------------------------ 字符串 / 文件
std::string trim(const std::string& s);
std::vector<std::string> split(const std::string& s, char d);
bool ends_with(const std::string& s, const std::string& suf);
bool starts_with(const std::string& s, const std::string& pre);
std::string to_lower(std::string s);
uint64_t parse_mem_size(const std::string& s);   // "8G" / "512M" / "1000000"
std::string human_bytes(uint64_t b);
std::string path_basename(const std::string& p);
std::string path_dirname(const std::string& p);
std::string path_join(const std::string& a, const std::string& b);
bool file_exists(const std::string& p);
bool make_dirs(const std::string& p);
struct FileStamp {
    bool ok = false;
    uint64_t size = 0;
    int64_t mtime_ns = 0;
};
FileStamp file_stamp(const std::string& p);
std::string now_iso();

// 碱基编码：A=0 C=1 G=2 T=3，其余（N 与 IUPAC 模糊碱基）=4
extern const uint8_t kNt4[256];
inline bool is_acgt(char c) { return kNt4[uint8_t(c)] < 4; }

}  // namespace f2v
