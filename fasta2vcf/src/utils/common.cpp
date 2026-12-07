#include "utils/common.hpp"

#include "utils/ui.hpp"

#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/types.h>

#include <cerrno>
#include <cstdarg>
#include <cstdio>
#include <ctime>
#include <mutex>

namespace f2v {

namespace {
LogLevel g_level = LogLevel::kInfo;
std::mutex g_log_mu;
}  // namespace

void set_log_level(LogLevel lv) { g_level = lv; }
LogLevel log_level() { return g_level; }

void log_msg(LogLevel lv, const char* fmt, ...) {
    if (int(lv) > int(g_level)) return;
    static const char* tag[] = {"ERROR", "WARN ", "INFO ", "DEBUG"};
    static const ui::Color col[] = {ui::Color::kRed, ui::Color::kYellow, ui::Color::kGreen, ui::Color::kCyan};
    char msg[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    std::lock_guard<std::mutex> lk(g_log_mu);
    ui::before_log();
    if (ui::color_enabled(stderr)) {
        // 终端：时间淡显，级别着色；WARN/ERROR 的正文同色以便醒目
        const char* c = ui::code(stderr, col[int(lv)]);
        const char* r = ui::code(stderr, ui::Color::kReset);
        bool hot = lv == LogLevel::kError || lv == LogLevel::kWarn;
        fprintf(stderr, "%s%s%s %s%s%s %s%s%s\n", ui::code(stderr, ui::Color::kDim), now_iso().c_str() + 11, r, c, tag[int(lv)], r,
                hot ? c : "", msg, hot ? r : "");
    } else {
        fprintf(stderr, "[%s] [%s] %s\n", now_iso().c_str(), tag[int(lv)], msg);
    }
    fflush(stderr);
    ui::after_log();
}

void fail(const char* fmt, ...) {
    char msg[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    throw Error(msg);
}

double cpu_seconds() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6 + ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6;
}

long peak_rss_kb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss;
}

Hasher& Hasher::add(const void* data, size_t n) {
    const uint8_t* p = static_cast<const uint8_t*>(data);
    uint64_t h = h_;
    for (size_t i = 0; i < n; ++i) {
        h ^= p[i];
        h *= 1099511628211ULL;
    }
    h_ = h;
    return *this;
}

std::string hex64(uint64_t v) {
    char b[17];
    snprintf(b, sizeof b, "%016llx", (unsigned long long)v);
    return b;
}

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && isspace((unsigned char)s[a])) ++a;
    while (b > a && isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}

std::vector<std::string> split(const std::string& s, char d) {
    std::vector<std::string> out;
    size_t st = 0;
    while (true) {
        size_t p = s.find(d, st);
        if (p == std::string::npos) { out.push_back(s.substr(st)); break; }
        out.push_back(s.substr(st, p - st));
        st = p + 1;
    }
    return out;
}

bool ends_with(const std::string& s, const std::string& suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}
bool starts_with(const std::string& s, const std::string& pre) {
    return s.compare(0, pre.size(), pre) == 0;
}
std::string to_lower(std::string s) {
    for (auto& c : s) c = char(tolower((unsigned char)c));
    return s;
}

uint64_t parse_mem_size(const std::string& s0) {
    std::string s = trim(s0);
    if (s.empty()) fail("empty memory size");
    char* end = nullptr;
    double v = strtod(s.c_str(), &end);
    std::string suf = to_lower(trim(end));
    if (!suf.empty() && suf.back() == 'b') suf.pop_back();
    if (!suf.empty() && suf.back() == 'i') suf.pop_back();
    double m = 1;
    if (suf.empty()) m = 1;
    else if (suf == "k") m = 1024.0;
    else if (suf == "m") m = 1024.0 * 1024;
    else if (suf == "g") m = 1024.0 * 1024 * 1024;
    else if (suf == "t") m = 1024.0 * 1024 * 1024 * 1024;
    else fail("invalid memory size: %s", s0.c_str());
    if (v <= 0) fail("invalid memory size: %s", s0.c_str());
    return uint64_t(v * m);
}

std::string human_bytes(uint64_t b) {
    const char* u[] = {"B", "KiB", "MiB", "GiB", "TiB"};
    double v = double(b);
    int i = 0;
    while (v >= 1024 && i < 4) { v /= 1024; ++i; }
    char buf[32];
    snprintf(buf, sizeof buf, "%.1f %s", v, u[i]);
    return buf;
}

std::string path_basename(const std::string& p) {
    size_t k = p.find_last_of('/');
    return k == std::string::npos ? p : p.substr(k + 1);
}
std::string path_dirname(const std::string& p) {
    size_t k = p.find_last_of('/');
    if (k == std::string::npos) return ".";
    if (k == 0) return "/";
    return p.substr(0, k);
}
std::string path_join(const std::string& a, const std::string& b) {
    if (b.empty()) return a;
    if (b[0] == '/' || a.empty()) return b;
    return a.back() == '/' ? a + b : a + "/" + b;
}
bool file_exists(const std::string& p) {
    struct stat st;
    return stat(p.c_str(), &st) == 0;
}
bool make_dirs(const std::string& p) {
    if (p.empty()) return true;
    std::string cur;
    for (const auto& part : split(p, '/')) {
        if (cur.empty() && p[0] == '/') cur = "/";
        cur = cur.empty() ? part : (cur == "/" ? "/" + part : cur + "/" + part);
        if (part.empty() || part == ".") continue;
        if (mkdir(cur.c_str(), 0775) != 0 && errno != EEXIST) return false;
    }
    return true;
}
FileStamp file_stamp(const std::string& p) {
    FileStamp fs;
    struct stat st;
    if (stat(p.c_str(), &st) != 0) return fs;
    fs.ok = true;
    fs.size = uint64_t(st.st_size);
    fs.mtime_ns = int64_t(st.st_mtim.tv_sec) * 1000000000LL + st.st_mtim.tv_nsec;
    return fs;
}
std::string now_iso() {
    time_t t = time(nullptr);
    struct tm tmv;
    localtime_r(&t, &tmv);
    char b[32];
    strftime(b, sizeof b, "%Y-%m-%d %H:%M:%S", &tmv);
    return b;
}

const uint8_t kNt4[256] = {
#define R4 4, 4, 4, 4
#define R16 R4, R4, R4, R4
    R16, R16, R16, R16,
    // 64..79: '@' 'A' 'B' 'C' 'D' 'E' 'F' 'G' 'H' 'I' 'J' 'K' 'L' 'M' 'N' 'O'
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4,
    // 80..95: 'P' 'Q' 'R' 'S' 'T' ...
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    R16, R16, R16, R16, R16, R16, R16, R16,
#undef R16
#undef R4
};
}  // namespace f2v
