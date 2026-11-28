#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
4_vcf.py — 将变异 CSV 转换为 VCF（bgzip 压缩 + tabix 索引）。

作为模块使用：
    from script.vcf import run, csv_to_vcf_stream
    run(input_csv="sample.csv", output_dir="VCF_files/", ref_genome_path="conf/NC_000962.3.csv")

命令行使用：
    python 4_vcf.py sample.csv VCF_files/ conf/NC_000962.3.csv
"""

import argparse
import csv
import logging
import os
import subprocess

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# 核心转换逻辑（可 import 使用）
# ---------------------------------------------------------------------------

def csv_to_vcf_stream(input_csv: str, ref_genome_path: str, fout) -> None:
    """
    将变异 CSV 转换为 VCF，直接写入文件对象（支持管道）。

    Parameters
    ----------
    input_csv       : 3_fillN.py / 2_process.py 输出的 CSV 文件路径
    ref_genome_path : 参考基因组 CSV（pos, base 两列）
    fout            : 可写文件对象（二进制或文本）
    """
    # 读取参考基因组
    ref_genome: dict[int, str] = {}
    if os.path.isfile(ref_genome_path):
        with open(ref_genome_path, mode="r", encoding="utf-8") as ref_file:
            reader = csv.reader(ref_file)
            next(reader, None)  # 跳过表头
            for row in reader:
                if len(row) >= 2:
                    ref_genome[int(row[0])] = row[1].upper().strip()
    else:
        log.warning("参考基因组文件未找到，跳过补全参考位点: %s", ref_genome_path)

    # 读取 CSV
    data_rows: list[dict] = []
    unique_tags: set[str] = set()
    existing_positions: set[int] = set()
    with open(input_csv, mode="r", encoding="utf-8") as fin:
        for row in csv.DictReader(fin):
            data_rows.append(row)
            unique_tags.add(row["QRY_TAG"])
            existing_positions.add(int(row["P1"]))
    sorted_tags = sorted(unique_tags)

    # VCF 头部
    vcf_header = [
        "##fileformat=VCFv4.2",
        "##source=CSV_to_VCF_Script",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    ]
    if sorted_tags:
        vcf_header[-1] += "\t" + "\t".join(sorted_tags)

    # 优化点 4：参考位点 genotype_str 提前计算一次
    ref_gt_str = "\t".join("0/0" for _ in sorted_tags)

    # 优化点 2：all_vcf_lines 改用 tuple
    all_vcf_lines: list[tuple] = []

    # 变异位点
    # 优化点 3：每文件只有一个样本，genotype_str 直接用常量 "1/1"
    for row in data_rows:
        chrom    = row["REF_TAG"]
        pos      = int(row["P1"])
        ref_base = row["SUB_REF"].upper().strip()
        alt_base = row["SUB_ALT"].upper().strip()
        if alt_base == ".":
            alt_base = "N"
        all_vcf_lines.append((
            pos,
            f"{chrom}\t{pos}\t.\t{ref_base}\t{alt_base}\t.\tPASS\t.\tGT\t1/1\n",
        ))

    # 补全参考位点（未出现在 CSV 中的位置）
    if ref_genome and data_rows:
        chrom = data_rows[0]["REF_TAG"]
        for pos, base in ref_genome.items():
            if pos not in existing_positions:
                all_vcf_lines.append((
                    pos,
                    f"{chrom}\t{pos}\t.\t{base}\t.\t.\tPASS\t.\tGT\t{ref_gt_str}\n",
                ))

    all_vcf_lines.sort(key=lambda x: x[0])

    # 判断是否为二进制写入（管道给 bgzip）
    is_binary = isinstance(fout, (bytes, bytearray)) or hasattr(fout, "mode") and "b" in getattr(fout, "mode", "")
    try:
        fout.write(b"")
        is_binary = True
    except TypeError:
        is_binary = False

    def _write(s: str) -> None:
        if is_binary:
            fout.write(s.encode("utf-8"))
        else:
            fout.write(s)

    for line in vcf_header:
        _write(line + "\n")
    for _, line in all_vcf_lines:
        _write(line)


# ---------------------------------------------------------------------------
# 核心流程（含压缩 + 索引）
# ---------------------------------------------------------------------------

def run(input_csv: str, output_dir: str, ref_genome_path: str,
        bgzip_bin: str = "bgzip", tabix_bin: str = "tabix") -> int:
    """
    CSV → VCF → bgzip 压缩（通过管道，无临时文件）→ tabix 索引。

    Parameters
    ----------
    input_csv       : 输入 CSV 文件路径
    output_dir      : 输出目录（生成 *.vcf.gz 及 *.vcf.gz.tbi）
    ref_genome_path : 参考基因组 CSV（pos, base 两列）
    bgzip_bin       : bgzip 可执行文件路径
    tabix_bin       : tabix 可执行文件路径

    Returns
    -------
    int : 0 成功，非 0 失败
    """
    if not os.path.isfile(input_csv):
        log.error("输入 CSV 不存在: %s", input_csv)
        return 1

    os.makedirs(output_dir, exist_ok=True)

    file_name = os.path.basename(input_csv)
    vcf_gz    = os.path.join(output_dir, file_name.replace(".csv", ".vcf.gz"))

    # VCF 内容通过管道直接给 bgzip，跳过临时 .vcf 文件
    try:
        with open(vcf_gz, "wb") as gz_out:
            proc = subprocess.Popen(
                [bgzip_bin, "-c"],
                stdin=subprocess.PIPE,
                stdout=gz_out,
            )
            try:
                csv_to_vcf_stream(input_csv, ref_genome_path, proc.stdin)
            finally:
                proc.stdin.close()
            proc.wait()
            if proc.returncode != 0:
                raise subprocess.CalledProcessError(proc.returncode, bgzip_bin)
    except subprocess.CalledProcessError as exc:
        log.error("bgzip 压缩失败: %s", exc)
        return 1
    except Exception as exc:
        log.error("CSV → VCF 转换失败: %s", exc)
        return 1

    # tabix 索引
    try:
        subprocess.run([tabix_bin, "-p", "vcf", vcf_gz], check=True)
    except subprocess.CalledProcessError as exc:
        log.error("tabix 索引失败: %s", exc)
        return 1

    log.info("VCF 处理完成: %s", vcf_gz)
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="变异 CSV → VCF（bgzip + tabix）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("input_csv",      help="输入 CSV 文件路径")
    p.add_argument("output_dir",     help="输出目录")
    p.add_argument("ref_genome_csv", help="参考基因组 CSV（pos, base 两列）")
    p.add_argument("--bgzip", default="bgzip", help="bgzip 可执行文件路径")
    p.add_argument("--tabix", default="tabix", help="tabix 可执行文件路径")
    p.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="日志级别",
    )
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    return run(
        input_csv       = args.input_csv,
        output_dir      = args.output_dir,
        ref_genome_path = args.ref_genome_csv,
        bgzip_bin       = args.bgzip,
        tabix_bin       = args.tabix,
    )


if __name__ == "__main__":
    raise SystemExit(main())
