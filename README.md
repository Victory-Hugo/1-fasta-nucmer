# 🧬 README

一个强大且高效的基因组变异转换软件：

1. 🧬 将组装的 `FASTA` 序列与参考基因组比对并生成 `VCF` 文件；不丢失任何变异信息，同时保留不变异位点。
2. 🔄 将 `GVCF` 文件转换为 `VCF` 文件。
3. 🦴 将 schmutzi `endoCaller` 日志（`*.endo.log`，古 DNA mtDNA）转换为 `VCF` 文件。

## 🛠️ 编译

```bash
bash fasta2vcf/build.sh            # 检查 cmake / C++17 编译器 / zlib，离线编译，安装到各配置文件 project.bin 指定的路径
bash fasta2vcf/build.sh --test     # 同时运行单元测试与集成测试
```

📦 依赖源码包在 `fasta2vcf/third_party/`，静态链接 minimap2、htslib、zlib、libstdc++；仅动态依赖 glibc。

## 🚀 运行

```bash
# 配置文件方式
bash pipe/1-pipeline-fasta2vcf.sh conf/1-pipeline-fasta2vcf.yaml

# 命令行方式
./bin/fasta2vcf -r data/1-mtDNA/chrM.fasta -l conf/1-list.path.txt -o out.vcf.gz -t 16 --circular
./bin/fasta2vcf -r data/4-MTB/NC_000962.3.fna -l mtb.list -o mtb.bcf -t 16
./bin/fasta2vcf -r data/2-HP/NC_000915.fasta -l hp.list -o hp.vcf.gz -t 16 --preset asm20
./bin/fasta2vcf -r ref.fa -l list -o - -m variants-only | bcftools view ...   # VCF 输出到 stdout
```

```bash
# gVCF → 群体 VCF
bash pipe/2-pipeline-gvcf2vcf.sh conf/2-pipeline-gvcf2vcf.yaml
./bin/gvcf2vcf -r data/5-chrY-GRCH37/GRCh37_chrY.fna -l input/chrY -o chrY.vcf.gz -m informative-sites -t 16
```

```bash
# schmutzi 日志 → 群体 VCF
bash pipe/3-pipeline-schmutzi2vcf.sh conf/3-pipeline-schmutzi2vcf.yaml
./bin/schmutzi2vcf -r data/1-mtDNA/chrM.fasta -l input/schmutzi -o mt.vcf.gz -t 16
```

🏷️ 三个程序的文件名（即 `top` / `ps` 中显示的进程名）由各配置文件的 `project.bin` 决定，`build.sh` 按该名称安装。

🎨 `-h` 显示彩色中英双语帮助；终端中显示进度条与运行摘要，重定向到文件时自动改为纯文本日志（`NO_COLOR=1` 关闭配色）。

### ⚙️ 参数配置

| 参数 | 默认 | 说明 |
|---|---|---|
| `-m/--mode` | all-sites | `all-sites`（全部位点）、`snp-all-sites`（仅单碱基等位基因的全部位点）、`variants-only`、`informative-sites`（只写至少一个样本非参考或缺失的位点，省略的位点 = 全部样本为参考，头部 `##absentSites` 声明） |
| `--ploidy` | 1 | GT 写法：`1` → `0`、`1`、`.`；`2` → `0/0`、`1/1`、`./.`（同一单倍体判定，兼容二倍体写法的旧 VCF） |
| `-x/--preset` | asm5 | mtDNA 和 MTB 用 asm5；高多样性物种（H. pylori）用 asm10 或 asm20 |
| `-q/--min-mapq` | 20 | 低于此值的比对不使用 |
| `--min-identity` | 0.90 | 比对一致性（匹配列除以比对列） |
| `-c/--circular` | 关 | 环状参考：全部 contig，或逗号列表 |
| `-t/--threads` | 1 | 总线程预算（比对、判定、输出压缩共享） |
| `-M/--max-memory` | 4G | 超出后逐样本结果溢写磁盘 |
| `--resume` / `--force` | | 断点续跑或全部重算 |
| `--allow-failed` | | 失败样本记入 fail.log，其余样本照常输出；否则返回码 2 且不写 VCF |

### 🧪 gVCF 参数（gvcf2vcf）

| 参数 | 默认 | 说明 |
|---|---|---|
| `--min-dp` | 1 | 参考块 `MIN_DP`（无则 `DP`）下限 |
| `--min-variant-dp` | 2 | 变异记录 `DP` 下限 |
| `--max-ref-alt-ratio` | 0.15 | `AD` 中 ref/alt 上限，超出视为不可靠 |
| `--min-gq` | 0 | `GQ` 下限 |

输入为目录（自动读取 `.g.vcf` / `.gvcf` / `.vcf`，可带 `.gz`）或列表文件（每行一个路径，或 `样本名<TAB>路径`）；样本名默认取 gVCF 头部。gVCF 染色体名带不带 `chr` 前缀均可。

### 🦴 schmutzi 参数（schmutzi2vcf）

| 参数 | 默认 | 说明 |
|---|---|---|
| `--min-qual` | 0 | `qual` 列下限；`nan` 总是缺失 |
| `--min-cov` | 1 | `cov` 列下限；`cov=0` 即 schmutzi fasta 中的 N |
| `--mask` | 无 | 置为缺失的区间（1-based），如 `303-315,16180-16195` |
| `--insertion-policy` | skip | 同一位点多条插入候选：`skip` 不判定、`best` 取 qual 最高且唯一者、`concat` 拼接 |

输入为目录（自动读取 `.endo.log`，可带 `.gz`，样本名为文件名去掉 `.endo.log`）或列表文件（`样本名<TAB>路径` 或旧流程的 `路径<TAB>样本名`）。参考须为 schmutzi 使用的那一条序列（如 rCRS `chrM.fasta`），日志的 `refBase` 逐位核对，不一致时该样本失败。

## 🧬 基因型

- 🎯 **单倍体编码：** 严格单倍体 GT：`0`、`1`、`2`…、`.`。只有被可靠比对在碱基层面覆盖的位点才判为参考；未覆盖、低 MAPQ、低一致性、次要比对、样本 IUPAC 或 N、参考非 ACGT 均为 `.`。
- 🧩 **变异标准化：** 每个 POS 一条记录。Indel 按 VCF 规范以前一个碱基锚定并左对齐；后续位点以 `*` 等位基因表示（与 GATK 一致）。SNP 与 Indel 同位置时合并为多等位基因记录，ALT 顺序确定（短者优先、字典序、`*` 最后），GT 索引与 ALT 对应。
- 🛡️ **冲突处理：** 多条比对重叠时逐位点比较：一致则采纳，碱基或插入冲突则该位点为缺失（计入 `conflict_bp`）。
- 🔄 **环状基因组：** 额外构建旋转 L/2 的索引，跨原点的比对映射回原坐标。
- 📊 **遗传统计：** INFO 字段包括 `AC`、`AN`、`AF`、`F_MISSING`。
- 🧪 **gVCF 输入：** 直接解析每个 gVCF 为稀疏判定结果，与 FASTA 输入共用群体构建与输出，不生成逐样本 VCF、不做 merge 与事后 N 值过滤。
  - 参考块深度、GQ 达标 → `0`；变异记录 GT 指向唯一 ALT 且通过 FILTER、DP、AD、GQ 检验 → 该 ALT；`GT=0` 的记录 → `0`。
  - 未通过检验的变异记录（整个 REF 区间）、低深度参考块、gVCF 中没有记录的位点、GT 缺失或含两个不同 ALT → `.`（不会被当作参考）。
  - 多碱基等位基因按 VCF 规则拆分为 SNP 或锚定 indel，删除覆盖的位点为 `*`。
- 🦴 **schmutzi 输入：** 直接解析日志，不生成逐样本 VCF、不做 merge 与后处理。
  - 通过 `qual` / `cov` 的位点：与参考相同 → `0`，不同 → SNP，`D` → 删除（连续 `D` 合并为一个左锚定删除，锚点 SNP 并入删除）；`Ni` 行为插入。
  - 低置信、屏蔽、日志中没有的位点 → `.`；删除段紧邻参考 N（rCRS 3107）、锚点不可靠或与插入同处一个连接 → 整段 `.`。
  - 无法判定的插入（多条候选、低质量）不当作“无插入”：其它样本在此有 indel 时该样本为 `.`。
  - Indel 左移到最左等价位置，不同样本的同一 indel 合并为同一记录。


## 🏗️ 软件架构

```
reference ─► minimap2 索引（一次） ─┐
样本 FASTA ─► 读取线程 ─► 线程池：比对(mm_map) → 过滤/左对齐/重叠解析 → 稀疏判定结果（区间+事件，varint 编码）
                                      └─► 内存或逐样本缓存文件（.f2vc，含参考/参数/输入/版本指纹）
样本 gVCF  ─► 线程池：逐行解析（参考块/变异记录过滤、拆分） ─► 稀疏判定结果（同上）
schmutzi 日志 ─► 线程池：逐位点判定（过滤、删除合并、插入、左移） ─► 稀疏判定结果（同上）
稀疏结果 ─► 按 64 kb 分块并行解码 ─► 有界并行构建记录 ─► 单写线程按序写出（htslib 多线程 BGZF）─► 索引 ─► 原子 rename
```
