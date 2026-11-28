# README

# 一、schmutzi endocaller 转 VCF 流程

把 schmutzi `endocaller` 产出的 `<sample>.endo.log` 批量转换为单样本 VCF，
再合并为一个多样本 VCF，并输出质控统计。

## 二、目录结构

```text
4-schmutzi-log2vcf/
├── conf/                          # 每个步骤一个 YAML
│   ├── 1-log2vcf.yaml
│   ├── 2-merge_vcf.yaml
│   └── 3-postprocess.yaml
├── pipe/                          # 每个步骤一个总控脚本
│   ├── 1-log2vcf.sh
│   ├── 2-merge_vcf.sh
│   ├── 3-postprocess.sh
│   └── run_all.sh                 # 串联三步
├── python/                        # 业务模块，均为双模式（可 import 亦可 CLI）
│   ├── 1-1-log2vcf.py
│   ├── 2-1-merge_vcf.py
│   └── 3-1-postprocess_vcf.py
├── script/                        # shell 辅助工具
│   ├── load_config.sh
│   ├── check_env.sh
│   └── run_one_log2vcf.sh         # 步骤 1 的单样本 worker
├── src/
│   ├── 3-1-filter_n_alts.cpp      # N 等位基因过滤器（默认不启用，不删除位点）
│   └── build.sh
├── data/example_logs/             # 自带示例数据，可直接跑通
├── input/path.txt                 # 输入清单
├── output/result/                 # 结果表与最终 VCF
├── temp/                          # 中间文件（单样本 VCF 在 temp/1-log2vcf/vcf/）
├── log/                           # 断点续跑状态目录
└── N值处理/                       # 旧版脚本，保留备查，流程不再调用
```

---

## 三、使用方法

### 输入

`input/path.txt`，两列、无表头、制表符分隔：

```text
/绝对路径/SAMPLE1.endo.log	SAMPLE1
/绝对路径/SAMPLE2.endo.log	SAMPLE2
```

第二列的样本名会成为 VCF 中的样本名，流程会检查其唯一性。

### 运行

```bash
bash pipe/run_all.sh        # 完整跑三步
bash pipe/run_all.sh 2      # 从步骤 2 开始（步骤 1 已完成时）
```

也可以单步运行：

```bash
bash pipe/1-log2vcf.sh
bash pipe/2-merge_vcf.sh
bash pipe/3-postprocess.sh
```


### 产物

| 路径 | 内容 |
| --- | --- |
| `temp/1-log2vcf/vcf/<sample>.vcf.gz` | 单样本 VCF |
| `output/1-log2vcf/1-1-log2vcf_stats.tsv` | 每样本转换统计（tidy long） |
| `output/2-merge_vcf/merged.vcf.gz` | 合并后的多样本 VCF |
| `output/3-postprocess/merged_clean.vcf.gz` | 后处理后的最终 VCF |
| `output/3-postprocess/3-1-sample_missing_stats.tsv` | 每样本缺失率（tidy long） |

### 断点续跑

步骤 1 的完成状态**只**由 `log/success.log` 第一列决定，不扫描任何输出目录。

- `log/success.log`：`样本名<TAB>时间戳`，只有这里出现的样本会被跳过
- `log/fail.log`：失败样本名，仅作历史记录，下次运行会自动重试
- `log/sample_errors.log`：失败原因明细，供人工排查
- `log/.resume.lock`：并行写日志的互斥锁

单个样本失败不会中断整批处理。若要强制全部重跑，把
`conf/1-log2vcf.yaml` 的 `runtime.overwrite` 设为 `true`。

---


### 关于 all-sites 输出

本流程默认输出 **all-sites VCF**：`site_mode: "all"` 配合 `missing_to_ref: false`。
每个样本都写出全部位点，`0/0` 与 `./.` 都是实体行，所以样本间位点集合完全一致，
合并后参考型与缺失永远可以区分，也不依赖「未写出的位点算什么」这类隐式约定。

`site_mode: "variant"` 只写变异与低置信位点，靠 `missing_to_ref: true` 在合并时补
`0/0`。这套稀疏编码本身不丢信息，但两个配置项**必须成对设置**，错配会把真实缺失
静默改写成参考型。mtDNA 只有 16569 个位点，all-sites 代价可忽略，故默认选它。

两个位点集合上的细节：

- rCRS 3107 参考碱基不是 ACGT，无法写出合法 REF，所有样本一致跳过，因此每样本
  位点数是 16568；
- deletion 段内位点由左锚定的 indel 记录表达，段内仍占位输出 `./.`，以免位点集合缺行。

### 关于 N 等位基因过滤器

`src/3-1-filter_n_alts.cpp` 只在 `lowconf_repr: "N"` 时才需要启用（`drop_n_alleles: true`）。

它**不删除位点行**：ALT 全为 N 时降级为 `ALT=.` 的单态行，指向 N 的基因型改写为 `./.`，
其他样本的 `0/0` 原样保留。只有 `drop_all_missing: true` 才会丢弃全样本均缺失的位点。
`absent_sites` 可在头部写入 `##absentSites=<...>` 声明未出现位点的含义，all-sites 下
保持 `none` 即可。

### 关于线粒体高变区

`mask_region` 默认只屏蔽 rCRS 的人为占位位点 `3106-3107`。若下游做系统发育或
单倍群分析，通常还会屏蔽 poly-C 高变区，可改为：

```yaml
  mask_region: "3106-3107,303-315,16180-16195"
```

## 四、环境

需要 `python3`（≥3.8）、`bcftools`、`bgzip`、`tabix`；
仅在启用 `drop_n_alleles` 时才需要 `g++`。工具路径全部写在各步骤的 conf 里，
代码中没有硬编码路径。
