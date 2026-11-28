> **已弃用，二进制已删除，请勿再使用。**
>
> 旧实现在「ALT 剔除 N 后为空」时会删除整行，把该位点上其他样本真实的 `0/0`
> 一并丢掉，导致合并时无法区分 `0/0` 与 `./.`。替代实现见 `4-schmutzi-log2vcf/src/3-1-filter_n_alts.cpp`。
>
> 本目录仅作历史留档。


# N 值处理 (C++ 多线程版本)

## 构建

```bash
cd /mnt/c/Users/Administrator/Desktop/N值处理
g++ -std=c++17 -O3 -pthread filter_n_alts.cpp -o filter_n_alts
```

## 使用

```bash
cd /mnt/c/Users/Administrator/Desktop/N值处理
bash run_filter.sh <输入.vcf[.gz]> <输出.vcf.gz> [线程数]
```

示例（与旧脚本相同路径）：

```bash
bash run_filter.sh \
  /data_raid/7_luolintao/1_Baoman/4-Sequence-flow/Archive/merge/merged.vcf.gz \
  /data_raid/7_luolintao/1_Baoman/4-Sequence-flow/Archive/merge/merged_clean_mt.vcf.gz \
  8
```

脚本会自动调用 `filter_n_alts` 进行多线程处理，并通过 `bgzip -@`/`tabix` 生成压缩文件和索引。可通过 `THREADS` 参数控制并行度（默认 `nproc`）。若需要观察中间文件，可在运行前设置 `TMPDIR_OVERRIDE=/data_raid/7_luolintao/1_Baoman/4-Sequence-flow/Archive/merge`（或任意可写目录），临时 `cleaned.vcf.gz` 将生成在该路径下。
