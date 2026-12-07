// 终端界面：配色（仅在终端且未设置 NO_COLOR 时启用）、彩色帮助、进度条与运行摘要。
// 配色约定：用法黄色、段落标题青色、选项绿色、位置参数品红、说明文字白色；
// 日志级别 DEBUG 青、INFO 绿、WARN 黄、ERROR 红。
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace f2v {
namespace ui {

enum class Color { kReset, kBold, kDim, kRed, kGreen, kYellow, kBlue, kMagenta, kCyan, kWhite };

bool color_enabled(FILE* fp);                      // fp 为终端且未设置 NO_COLOR
const char* code(FILE* fp, Color c);               // 不启用配色时返回空串
std::string paint(FILE* fp, Color c, const std::string& s);
int term_width(FILE* fp);                          // 终端列数（非终端时为 100）

// ------------------------------------------------------------------ 帮助
struct HelpOption {
    std::string flags;   // 例如 "-r, --reference FILE"
    std::string desc;    // 英文 / 中文说明（可含默认值）
};
struct HelpSection {
    std::string title;
    std::vector<HelpOption> options;
};
struct HelpExample {
    std::string command;
    std::string comment;
};
struct HelpPage {
    std::vector<std::string> usage;   // 每行一种调用方式（不含 "usage:" 前缀）
    std::string description;
    std::vector<HelpSection> sections;
    std::vector<HelpExample> examples;
    std::string footer;
};
void print_help(FILE* fp, const HelpPage& page);

// ------------------------------------------------------------------ 进度
// 终端上为单行刷新的进度条；非终端（日志重定向）时每隔一段时间输出一行进度日志。
class Progress {
public:
    Progress(std::string label, uint64_t total, const char* unit, bool enabled);
    ~Progress();
    void update(uint64_t done);
    void finish();
private:
    friend void after_log();
    void draw(uint64_t done, bool final_line);
    std::string label_;
    const char* unit_;
    uint64_t total_;
    bool enabled_, tty_, finished_ = false;
    double t0_, last_ = -1;
    uint64_t done_ = 0;
};

// 日志与进度条协调：输出日志前清除进度行，输出后重绘。
void before_log();
void after_log();

// ------------------------------------------------------------------ 运行摘要
struct SummaryRow {
    std::string key, value;
};
void print_summary(const std::string& title, const std::vector<SummaryRow>& rows, bool ok);

std::string human_bytes(uint64_t b);
std::string human_seconds(double s);

}  // namespace ui
}  // namespace f2v
