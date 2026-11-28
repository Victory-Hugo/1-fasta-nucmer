# 1-fasta-nucmer

一个基于 `nucmer` 的细菌/小基因组分析流程集合，用于：
- 将组装 FASTA 与参考基因组做全基因组比对
- 从比对结果提取 SNP / InDel
- 转换并合并为 VCF
- 对合并 VCF 做后处理过滤
- 对输入 FASTA 的 contig 进行标准化重命名

这套目录目前包含两个已经整理好的子流程：
- `2-nucmer运行/1-1-Contig-rename`：批量重命名 FASTA contig
- `2-nucmer运行/4-MTB`：结核分枝杆菌全流程（FASTA -> nucmer -> TSV -> VCF -> merge -> N-filter）

## 输入要求

通用要求：
- 输入必须是组装后的标准 FASTA
- 参考基因组必须是单独的 FASTA 文件
- 不建议对非全基因组组装或明显污染的数据直接运行

`1-1-Contig-rename` 的输入：
- 一个 TSV 文件
- 第 1 列：输入 FASTA 绝对路径
- 第 2 列：输出 FASTA 绝对路径

`4-MTB` 的输入：
- 一个 FASTA 目录
- 一个参考基因组 FASTA
- 对应配置文件中的工具路径和输出目录

## 目录说明

- [1-1-Contig-rename](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-1-Contig-rename>)
  批量把 FASTA 的 contig 重命名为 `文件名-1`、`文件名-2`、……

- [4-MTB](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB>)
  结核分枝杆菌分析流程，当前主脚本是：
  [pipeline.sh](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB/pipe/pipeline.sh>)

## 1-1-Contig-rename

配置文件：
[Config.yaml](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-1-Contig-rename/conf/Config.yaml>)

默认行为：
- 优先使用 `GNU parallel`
- 若系统没有 `parallel`，自动退回 `xargs -P`
- 并行度由 `runtime.jobs` 控制
- 输出路径完全以 TSV 第 2 列为准

运行方式：

```bash
cd '/mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-1-Contig-rename'
bash pipe/run_rename_fasta.sh
```

或者显式指定 TSV：

```bash
bash pipe/run_rename_fasta.sh conf/list.tsv
```

输出规则：
- 输入 `/path/to/ERR2229514.fa`
- contig 会被改成 `ERR2229514-1`、`ERR2229514-2`、……
- 原 header 中第一个字段之外的描述信息保持不变
- 序列内容保持不变

## 4-MTB

主流程：
[pipeline.sh](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB/pipe/pipeline.sh>)

当前流程步骤：
1. Step 0：参考 FASTA 转参考 CSV
2. Step 1：`nucmer` 比对并生成 delta / coords / snps
3. Step 2：TSV 转每样本 VCF
4. Step 3：批量合并 VCF
5. Step 4：如提供列表，则做列表合并
6. Step 5：对合并 VCF 做 N 值过滤

### 配置文件

正式配置：
[Config.yaml](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB/conf/Config.yaml>)

本地测试配置：
[Config.test.yaml](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB/conf/Config.test.yaml>)

说明：
- `Config.yaml` 当前指向 `/data_raid/...` 输出目录，适合正式运行
- `Config.test.yaml` 输出到项目内 `output/`，适合本机测试

### 运行方式

默认使用正式配置：

```bash
cd '/mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB'
bash pipe/pipeline.sh
```

使用测试配置：

```bash
bash pipe/pipeline.sh conf/Config.test.yaml
```

### 控制台 UI

`4-MTB` 已添加个性化控制台 UI，脚本位于：
[console_ui.sh](</mnt/f/onedrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/4-MTB/pipe/script/console_ui.sh>)

当前 UI 行为：
- 启动时显示 MTB 风格 logo
- 显示项目根目录、参考、输入、输出和并行参数
- 每个步骤开始和结束时显示 stage 区块
- 目录准备失败会在 `Setup` 阶段明确报错

说明：
- 如果 `parallel --bar` 在中文路径下出现乱码，这是终端进度条显示问题，不影响结果

## 依赖

常用依赖包括：
- `python3`
- `nucmer`
- `delta-filter`
- `show-coords`
- `show-snps`
- `bgzip`
- `tabix`
- `bcftools`
- `parallel`

所有工具路径建议统一写在各自流程的 `conf/Config*.yaml` 中，不要在脚本里硬编码。

## 注意事项

- 运行前先检查配置文件中的输入、输出和工具路径
- 正式配置若指向外部存储目录，必须确认当前用户有写权限
- `4-MTB` 使用断点日志进行续跑，旧的 `success.log` 会导致步骤自动跳过
- 若希望强制重跑，需要清理对应日志和历史输出

