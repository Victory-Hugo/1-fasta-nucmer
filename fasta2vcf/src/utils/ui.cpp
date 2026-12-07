#include "utils/ui.hpp"

#include <sys/ioctl.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <mutex>

namespace f2v {
namespace ui {

namespace {

std::mutex g_mu;
Progress* g_active = nullptr;   // 当前在终端上绘制的进度条

double now_s() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// UTF-8 字符串的显示宽度：CJK 等宽字符计 2 列
size_t display_width(const std::string& s) {
    size_t w = 0;
    for (size_t i = 0; i < s.size();) {
        unsigned char c = (unsigned char)s[i];
        if (c == 0x1b) {   // 跳过 ANSI 转义序列
            while (i < s.size() && s[i] != 'm') ++i;
            ++i;
            continue;
        }
        if (c < 0x80) w += 1, i += 1;
        else if ((c >> 5) == 6) w += 1, i += 2;
        else if ((c >> 4) == 14) w += 2, i += 3;
        else w += 2, i += 4;
    }
    return w;
}

// 按显示宽度折行（在空格处断开；CJK 字符之间也可断开）
std::vector<std::string> wrap(const std::string& text, size_t width) {
    std::vector<std::string> lines;
    std::string cur;
    size_t cw = 0;
    size_t i = 0;
    while (i < text.size()) {
        // 取下一个“词”：连续的非空格 ASCII，或单个多字节字符
        size_t j = i;
        unsigned char c = (unsigned char)text[i];
        if (c == ' ') {
            ++i;
            if (!cur.empty() && cw < width) cur += ' ', ++cw;
            continue;
        }
        if (c < 0x80) {
            while (j < text.size() && (unsigned char)text[j] < 0x80 && text[j] != ' ') ++j;
        } else {
            j = i + ((c >> 5) == 6 ? 2 : (c >> 4) == 14 ? 3 : 4);
        }
        std::string word = text.substr(i, j - i);
        size_t ww = display_width(word);
        // 中文标点不放在行首
        static const char* no_lead[] = {"，", "。", "；", "：", "、", "）", "！", "？", ",", ".", ";", ":", ")"};
        bool punct = false;
        for (const char* q : no_lead)
            if (word == q) punct = true;
        if (cw + ww > width && !cur.empty() && !punct) {
            while (!cur.empty() && cur.back() == ' ') cur.pop_back();
            lines.push_back(cur);
            cur.clear();
            cw = 0;
        }
        cur += word;
        cw += ww;
        i = j;
    }
    while (!cur.empty() && cur.back() == ' ') cur.pop_back();
    if (!cur.empty()) lines.push_back(cur);
    if (lines.empty()) lines.push_back("");
    return lines;
}

}  // namespace

bool color_enabled(FILE* fp) {
    static int out = -1, err = -1;
    int& v = fp == stdout ? out : err;
    if (v < 0) {
        const char* nc = getenv("NO_COLOR");
        const char* term = getenv("TERM");
        v = isatty(fileno(fp)) && !(nc && *nc) && !(term && std::string(term) == "dumb");
    }
    return v == 1;
}

const char* code(FILE* fp, Color c) {
    if (!color_enabled(fp)) return "";
    switch (c) {
        case Color::kReset: return "\033[0m";
        case Color::kBold: return "\033[1m";
        case Color::kDim: return "\033[2m";
        case Color::kRed: return "\033[31m";
        case Color::kGreen: return "\033[32m";
        case Color::kYellow: return "\033[33m";
        case Color::kBlue: return "\033[34m";
        case Color::kMagenta: return "\033[35m";
        case Color::kCyan: return "\033[36m";
        case Color::kWhite: return "\033[37m";
    }
    return "";
}

std::string paint(FILE* fp, Color c, const std::string& s) {
    if (!color_enabled(fp) || s.empty()) return s;
    return std::string(code(fp, c)) + s + code(fp, Color::kReset);
}

int term_width(FILE* fp) {
    struct winsize ws;
    if (isatty(fileno(fp)) && ioctl(fileno(fp), TIOCGWINSZ, &ws) == 0 && ws.ws_col > 20) return ws.ws_col;
    if (const char* c = getenv("COLUMNS")) {
        int v = atoi(c);
        if (v > 20) return v;
    }
    return 100;
}

void print_help(FILE* fp, const HelpPage& page) {
    const size_t W = size_t(std::min(term_width(fp), 120));
    for (size_t i = 0; i < page.usage.size(); ++i)
        fprintf(fp, "%s%s\n", i == 0 ? paint(fp, Color::kYellow, "usage:").c_str() : "      ",
                (" " + page.usage[i]).c_str());
    fprintf(fp, "\n");
    for (auto& l : wrap(page.description, W)) fprintf(fp, "%s\n", paint(fp, Color::kWhite, l).c_str());
    // 选项列宽：取最长选项（上限 30），超出则说明另起一行
    size_t col = 0;
    for (auto& s : page.sections)
        for (auto& o : s.options) col = std::max(col, display_width(o.flags));
    col = std::min<size_t>(col, 28) + 4;
    for (auto& s : page.sections) {
        fprintf(fp, "\n%s:\n", paint(fp, Color::kCyan, s.title).c_str());
        for (auto& o : s.options) {
            size_t fw = display_width(o.flags);
            bool positional = !o.flags.empty() && o.flags[0] != '-';
            std::string flags = paint(fp, positional ? Color::kMagenta : Color::kGreen, o.flags);
            auto lines = wrap(o.desc, W > col + 20 ? W - col : 40);
            if (fw + 2 + 2 > col) {
                fprintf(fp, "  %s\n", flags.c_str());
                for (auto& l : lines) fprintf(fp, "%*s%s\n", int(col), "", l.c_str());
            } else {
                fprintf(fp, "  %s%*s%s\n", flags.c_str(), int(col - 2 - fw), "", lines[0].c_str());
                for (size_t i = 1; i < lines.size(); ++i) fprintf(fp, "%*s%s\n", int(col), "", lines[i].c_str());
            }
        }
    }
    if (!page.examples.empty()) {
        fprintf(fp, "\n%s%s\n", code(fp, Color::kWhite), "Most common examples / 常用示例:");
        for (auto& e : page.examples)
            fprintf(fp, "  %s%s%s\n", e.command.c_str(), e.comment.empty() ? "" : "   # ", e.comment.c_str());
        fprintf(fp, "%s", code(fp, Color::kReset));
    }
    if (!page.footer.empty()) {
        fprintf(fp, "\n");
        for (auto& l : wrap(page.footer, W)) fprintf(fp, "%s\n", paint(fp, Color::kDim, l).c_str());
    }
}

// ------------------------------------------------------------------ 进度

Progress::Progress(std::string label, uint64_t total, const char* unit, bool enabled)
    : label_(std::move(label)), unit_(unit), total_(total), enabled_(enabled && total > 0),
      tty_(color_enabled(stderr)), t0_(now_s()) {
    if (enabled_ && tty_) {
        std::lock_guard<std::mutex> lk(g_mu);
        g_active = this;
    }
}

Progress::~Progress() {
    std::lock_guard<std::mutex> lk(g_mu);
    if (g_active == this) g_active = nullptr;
}

void Progress::draw(uint64_t done, bool final_line) {
    double el = now_s() - t0_;
    double rate = el > 0 ? double(done) / el : 0;
    double frac = total_ ? double(done) / double(total_) : 1;
    double eta = rate > 0 ? double(total_ - done) / rate : 0;
    char tail[160];
    if (final_line)
        snprintf(tail, sizeof tail, "%llu/%llu %s  %.1f %s/s  %s", (unsigned long long)done,
                 (unsigned long long)total_, unit_, rate, unit_, human_seconds(el).c_str());
    else
        snprintf(tail, sizeof tail, "%llu/%llu %s  %.1f %s/s  ETA %s", (unsigned long long)done,
                 (unsigned long long)total_, unit_, rate, unit_, human_seconds(eta).c_str());
    if (!tty_) {
        fprintf(stderr, "[progress] %s %5.1f%%  %s\n", label_.c_str(), 100 * frac, tail);
        fflush(stderr);
        return;
    }
    int W = term_width(stderr);
    int barw = std::max(10, std::min(40, W - int(label_.size()) - int(strlen(tail)) - 16));
    int fill = int(frac * barw + 0.5);
    std::string bar;
    for (int i = 0; i < barw; ++i) bar += i < fill ? "█" : "░";
    fprintf(stderr, "\r\033[K  %s%-8s%s %s%s%s%s %s%5.1f%%%s  %s%s%s", code(stderr, Color::kCyan), label_.c_str(),
            code(stderr, Color::kReset), code(stderr, final_line ? Color::kGreen : Color::kBlue), bar.c_str(),
            code(stderr, Color::kReset), "", code(stderr, Color::kBold), 100 * frac, code(stderr, Color::kReset),
            code(stderr, Color::kDim), tail, code(stderr, Color::kReset));
    if (final_line) fprintf(stderr, "\n");
    fflush(stderr);
}

void Progress::update(uint64_t done) {
    if (!enabled_ || finished_) return;
    std::lock_guard<std::mutex> lk(g_mu);
    done_ = done;
    double t = now_s();
    double gap = tty_ ? 0.1 : 5.0;
    if (done >= total_) return;
    if (last_ >= 0 && t - last_ < gap) return;
    last_ = t;
    draw(done, false);
}

void Progress::finish() {
    if (!enabled_ || finished_) return;
    std::lock_guard<std::mutex> lk(g_mu);
    finished_ = true;
    draw(total_, true);
    if (g_active == this) g_active = nullptr;
}

void before_log() {
    g_mu.lock();
    if (g_active && color_enabled(stderr)) fprintf(stderr, "\r\033[K");
}

void after_log() {
    if (g_active && color_enabled(stderr)) {
        Progress* p = g_active;
        g_active = nullptr;   // draw() 不重入锁
        p->draw(p->done_, false);
        g_active = p;
    }
    g_mu.unlock();
}

// ------------------------------------------------------------------ 摘要

void print_summary(const std::string& title, const std::vector<SummaryRow>& rows, bool ok) {
    FILE* fp = stderr;
    size_t kw = 0;
    for (auto& r : rows) kw = std::max(kw, display_width(r.key));
    fprintf(fp, "\n  %s %s\n", paint(fp, ok ? Color::kGreen : Color::kRed, ok ? "✔" : "✘").c_str(),
            paint(fp, Color::kBold, title).c_str());
    for (auto& r : rows) {
        size_t w = display_width(r.key);
        fprintf(fp, "    %s%*s  %s\n", paint(fp, Color::kCyan, r.key).c_str(), int(kw - w), "", r.value.c_str());
    }
    fprintf(fp, "\n");
    fflush(fp);
}

std::string human_bytes(uint64_t b) {
    const char* u[] = {"B", "KB", "MB", "GB", "TB"};
    double v = double(b);
    int i = 0;
    while (v >= 1024 && i < 4) v /= 1024, ++i;
    char buf[32];
    snprintf(buf, sizeof buf, i ? "%.1f %s" : "%.0f %s", v, u[i]);
    return buf;
}

std::string human_seconds(double s) {
    char buf[32];
    if (s < 60) snprintf(buf, sizeof buf, "%.1f s", s);
    else if (s < 3600) snprintf(buf, sizeof buf, "%dm%02ds", int(s) / 60, int(s) % 60);
    else snprintf(buf, sizeof buf, "%dh%02dm", int(s) / 3600, int(s) % 3600 / 60);
    return buf;
}

}  // namespace ui
}  // namespace f2v
