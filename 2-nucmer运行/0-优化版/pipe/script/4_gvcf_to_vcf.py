#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
4_gvcf_to_vcf.py — 将单个 GVCF 文件转换为精简 VCF（bgzip 压缩 + tabix 索引）。

转换规则：
  - 变异位点（GT 指向真实 ALT，非 <NON_REF>）：原样保留 REF/ALT，GT 改写为 1/1
  - 无覆盖位点（DP=0 的参考块）：按参考 FASTA 补全 REF，输出 ALT=N，GT=1/1
  - 有覆盖参考位点（DP>0 的参考块）：跳过（bcftools merge --missing-to-ref 自动补 0/0）
  - 可用 --min-pos 跳过前端全样本 REF=N 冗余区域
  - REF/ALT 只保留 A/C/G/T/N，丢弃 * 和其它符号等位基因

作为模块使用：
    from script.gvcf_to_vcf import run
    run(gvcf_path="hc.sample.gvcf.gz", output_dir="VCF_files/",
        ref_fasta="GRCh37_chrY.fna", bgzip_bin="bgzip", tabix_bin="tabix")

命令行使用：
    python 4_gvcf_to_vcf.py --gvcf hc.sample.nochr.gvcf.gz \
        --output-dir VCF_files/ --ref-fasta GRCh37_chrY.fna
"""

import argparse
import gzip
import logging
import os
import re
import subprocess

import pysam

log = logging.getLogger(__name__)
ALLELE_RE = re.compile(r"^[ACGTN]+$")


# ---------------------------------------------------------------------------
# 辅助：打开 GVCF（支持 .gz 和明文）
# ---------------------------------------------------------------------------

def _open_gvcf(gvcf_path: str):
    if gvcf_path.endswith(".gz"):
        return gzip.open(gvcf_path, "rt", encoding="utf-8")
    return open(gvcf_path, "r", encoding="utf-8")


# ---------------------------------------------------------------------------
# 辅助：从 GVCF 头部或文件名提取样本名
# ---------------------------------------------------------------------------

def _extract_sample_name(gvcf_path: str) -> str:
    """
    优先读取 GVCF #CHROM 行的第 10 列（样本列），
    若失败则从文件名推断：去掉 hc. 前缀及已知 GVCF 后缀。
    """
    try:
        with _open_gvcf(gvcf_path) as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) >= 10:
                        return cols[9].strip()
                    break
    except Exception as exc:
        log.warning("读取 GVCF 头部失败，改用文件名推断样本名：%s", exc)

    # 文件名回退
    name = os.path.basename(gvcf_path)
    for suffix in (".nochr.gvcf.gz", ".gvcf.gz", ".g.vcf.gz", ".vcf.gz", ".gvcf", ".vcf"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    if name.startswith("hc."):
        name = name[3:]
    return name


def _is_legal_sequence_allele(allele: str) -> bool:
    return bool(ALLELE_RE.fullmatch(allele.upper()))


# ---------------------------------------------------------------------------
# 核心转换：GVCF → VCF 流式写入（不积累记录，避免大内存占用）
# ---------------------------------------------------------------------------

def _write_vcf(
    gvcf_path: str,
    ref_fasta_path: str,
    sample_name: str,
    fout,
    min_pos: int = 1,
    dpr_threshold: float = 0.15,
) -> dict:
    """
    解析 GVCF，流式写入 VCF 到文件对象（支持二进制管道给 bgzip）。

    转换规则
    --------
    参考块 (ALT == <NON_REF>)：
      MIN_DP == 0 → 逐位点写入 REF=参考碱基, ALT=N, GT=1/1
      MIN_DP  > 0 → 跳过（bcftools 用 --missing-to-ref 补 0/0）
    变异位点：
      GT > 0 且 ALT 非 <NON_REF> → 保留 REF/ALT，写入 GT=1/1
      GT == 0 / GT == .           → 跳过（参考型）
      REF/ALT 含非 A/C/G/T/N      → 跳过

    Parameters
    ----------
    gvcf_path      : 输入 GVCF 路径（支持 .gz）
    ref_fasta_path : 参考 FASTA（需有 .fai 索引），用于补全无覆盖块的 REF 碱基
    sample_name    : VCF 样本列名
    fout           : 可写文件对象（文本或二进制）
    min_pos        : 只输出 POS >= min_pos 的记录
    """
    # 判断是否二进制写入（管道给 bgzip）
    is_binary = False
    try:
        fout.write(b"")
        is_binary = True
    except TypeError:
        is_binary = False

    def _write(s: str) -> None:
        fout.write(s.encode("utf-8") if is_binary else s)

    # VCF 头部
    for header_line in [
        "##fileformat=VCFv4.2",
        "##source=gvcf_to_vcf",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_name}",
    ]:
        _write(header_line + "\n")

    # 打开参考 FASTA（pysam 提供 O(1) 随机访问）
    fasta = pysam.FastaFile(ref_fasta_path)
    stats = {
        "written": 0,
        "skipped_before_min_pos": 0,
        "skipped_illegal_allele": 0,
        "skipped_gt_out_of_range": 0,
        "skipped_lowqual": 0,
        "skipped_het_filter": 0,
        "multi_alt_marked_missing": 0,
    }

    try:
        with _open_gvcf(gvcf_path) as fh:
            for raw_line in fh:
                line = raw_line.rstrip("\n")
                if line.startswith("#"):
                    continue

                fields = line.split("\t")
                if len(fields) < 10:
                    continue

                chrom     = fields[0]
                pos       = int(fields[1])
                ref       = fields[3]
                alt_field = fields[4]
                info      = fields[7]
                fmt       = fields[8]
                sample    = fields[9]

                alts = [a.strip() for a in alt_field.split(",")]

                # ── 参考块（仅含 <NON_REF>）─────────────────────────────
                if alts == ["<NON_REF>"]:
                    # 解析块末位置
                    end = pos
                    for part in info.split(";"):
                        if part.startswith("END="):
                            end = int(part[4:])
                            break

                    if end < min_pos:
                        stats["skipped_before_min_pos"] += 1
                        continue

                    # 解析 MIN_DP（优先）或 DP
                    fmt_map = dict(zip(fmt.split(":"), sample.split(":")))
                    min_dp_str = fmt_map.get("MIN_DP", fmt_map.get("DP", "0"))
                    try:
                        min_dp = int(min_dp_str)
                    except ValueError:
                        min_dp = 0

                    if min_dp > 0:
                        continue  # 有覆盖的参考块，跳过

                    # 无覆盖块：一次性取整块序列再逐位写入，避免逐碱基调 fetch
                    # 跳过 REF=N 的位置（assembly gap / 异染色质），这些区域本身
                    # 无生物学意义，且会错误触发下游 N 值过滤器。
                    fetch_start = max(pos, min_pos)
                    try:
                        block_seq = fasta.fetch(chrom, fetch_start - 1, end).upper()
                    except (ValueError, KeyError):
                        block_seq = "N" * (end - fetch_start + 1)

                    for i, base in enumerate(block_seq):
                        if base == "N":
                            continue  # assembly gap，跳过
                        p = fetch_start + i
                        _write(f"{chrom}\t{p}\t.\t{base}\tN\t.\tPASS\t.\tGT\t1/1\n")
                        stats["written"] += 1
                    continue

                # ── 变异位点（含真实 ALT 等位基因）─────────────────────
                if pos < min_pos:
                    stats["skipped_before_min_pos"] += 1
                    continue

                # LowQual 过滤
                vcf_filter = fields[6]
                if "LowQual" in vcf_filter:
                    stats["skipped_lowqual"] += 1
                    continue

                fmt_map = dict(zip(fmt.split(":"), sample.split(":")))
                gt_raw  = fmt_map.get("GT", ".")
                # 去除相位符 | → /，收集所有非零、非缺失等位基因索引。
                # 多个不同 ALT（如 1/2）表示不确定，后续写为 ALT=N。
                gt_indices = []
                for part in gt_raw.replace("|", "/").split("/"):
                    if part not in (".", "0"):
                        try:
                            gt_indices.append(int(part))
                        except ValueError:
                            pass

                if not gt_indices:
                    continue  # GT=0 或 GT=. ：参考型或无法判断，跳过
                unique_gt_indices = sorted(set(gt_indices))

                # REF=N 的变异位点处于 assembly gap，不可信，跳过
                if ref.upper() == "N":
                    continue

                # DP<2：低覆盖度，标记为缺失（ALT=N, GT=1/1）
                dp_str = fmt_map.get("DP", ".")
                try:
                    dp = int(dp_str)
                except ValueError:
                    dp = 0
                if dp < 2:
                    _write(f"{chrom}\t{pos}\t.\t{ref}\tN\t.\tPASS\t.\tGT\t1/1\n")
                    stats["written"] += 1
                    continue

                bad_gt_indices = [idx for idx in unique_gt_indices if idx < 1 or idx > len(alts)]
                if bad_gt_indices:
                    log.warning("GT 索引越界：chrom=%s pos=%d GT=%s ALTs=%s",
                                chrom, pos, gt_raw, alts)
                    stats["skipped_gt_out_of_range"] += 1
                    continue

                if len(unique_gt_indices) > 1:
                    if not _is_legal_sequence_allele(ref):
                        stats["skipped_illegal_allele"] += 1
                        continue
                    _write(f"{chrom}\t{pos}\t.\t{ref}\tN\t.\tPASS\t.\tGT\t1/1\n")
                    stats["written"] += 1
                    stats["multi_alt_marked_missing"] += 1
                    continue

                gt_idx = unique_gt_indices[0]
                alt_idx = gt_idx - 1

                called_alt = alts[alt_idx]
                if called_alt == "<NON_REF>":
                    continue  # GT 意外指向 NON_REF，跳过

                if not _is_legal_sequence_allele(ref) or not _is_legal_sequence_allele(called_alt):
                    stats["skipped_illegal_allele"] += 1
                    continue

                # het.pl 风格 AD 比值过滤：ref/alt > dpr_threshold 则跳过
                ad_str = fmt_map.get("AD", "")
                if ad_str and ad_str != ".":
                    ad_parts = ad_str.split(",")
                    try:
                        ref_dp = int(ad_parts[0])
                        alt_dp = int(ad_parts[gt_idx]) if gt_idx < len(ad_parts) else 0
                        if alt_dp == 0 or (ref_dp > 0 and ref_dp / alt_dp > dpr_threshold):
                            stats["skipped_het_filter"] += 1
                            continue
                    except (ValueError, IndexError):
                        pass

                _write(f"{chrom}\t{pos}\t.\t{ref}\t{called_alt}\t.\tPASS\t.\tGT\t1/1\n")
                stats["written"] += 1
    finally:
        fasta.close()
    return stats


# ---------------------------------------------------------------------------
# 核心流程（含压缩 + 索引）
# ---------------------------------------------------------------------------

def run(
    gvcf_path: str,
    output_dir: str,
    ref_fasta: str,
    bgzip_bin: str = "bgzip",
    tabix_bin: str = "tabix",
    min_pos: int = 1,
    dpr_threshold: float = 0.15,
) -> int:
    """
    单样本 GVCF → 精简 VCF（bgzip 压缩 + tabix 索引）。

    Parameters
    ----------
    gvcf_path  : 输入 GVCF 文件路径（支持 .gz）
    output_dir : 输出目录（生成 <sample>.vcf.gz 及 .tbi）
    ref_fasta  : 参考基因组 FASTA（需有 .fai 索引）
    bgzip_bin  : bgzip 可执行文件路径
    tabix_bin  : tabix 可执行文件路径
    min_pos    : 只输出 POS >= min_pos 的记录

    Returns
    -------
    int : 0 成功，非 0 失败
    """
    if not os.path.isfile(gvcf_path):
        log.error("GVCF 文件不存在: %s", gvcf_path)
        return 1
    if not os.path.isfile(ref_fasta):
        log.error("参考 FASTA 不存在: %s", ref_fasta)
        return 1
    fai = ref_fasta + ".fai"
    if not os.path.isfile(fai):
        log.error("参考 FASTA 索引 (.fai) 不存在: %s", fai)
        return 1

    os.makedirs(output_dir, exist_ok=True)

    sample_name = _extract_sample_name(gvcf_path)
    vcf_gz      = os.path.join(output_dir, f"{sample_name}.vcf.gz")
    log.info("样本: %s → %s", sample_name, vcf_gz)
    log.info("输出起点: POS >= %d", min_pos)

    # GVCF 解析 + 流式写入 bgzip（无落盘 .vcf 临时文件）
    stats = None
    try:
        with open(vcf_gz, "wb") as gz_out:
            proc = subprocess.Popen(
                [bgzip_bin, "-c"],
                stdin=subprocess.PIPE,
                stdout=gz_out,
            )
            try:
                stats = _write_vcf(gvcf_path, ref_fasta, sample_name, proc.stdin, min_pos, dpr_threshold)
            finally:
                proc.stdin.close()
            proc.wait()
            if proc.returncode != 0:
                raise subprocess.CalledProcessError(proc.returncode, bgzip_bin)
    except subprocess.CalledProcessError as exc:
        log.error("bgzip 压缩失败: %s", exc)
        return 1
    except Exception as exc:
        log.error("GVCF → VCF 转换失败: %s", exc, exc_info=True)
        return 1

    # tabix 索引
    try:
        subprocess.run([tabix_bin, "-p", "vcf", vcf_gz], check=True)
    except subprocess.CalledProcessError as exc:
        log.error("tabix 索引失败: %s", exc)
        return 1

    if stats is not None:
        log.info(
            "转换统计: written=%d skipped_before_min_pos=%d "
            "skipped_illegal_allele=%d skipped_gt_out_of_range=%d "
            "skipped_lowqual=%d skipped_het_filter=%d "
            "multi_alt_marked_missing=%d",
            stats["written"],
            stats["skipped_before_min_pos"],
            stats["skipped_illegal_allele"],
            stats["skipped_gt_out_of_range"],
            stats["skipped_lowqual"],
            stats["skipped_het_filter"],
            stats["multi_alt_marked_missing"],
        )
    log.info("转换完成: %s", vcf_gz)
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="GVCF → 精简 VCF（bgzip + tabix）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--gvcf",       required=True, help="输入 GVCF 文件路径（支持 .gz）")
    p.add_argument("--output-dir", required=True, help="输出目录")
    p.add_argument("--ref-fasta",  required=True, help="参考基因组 FASTA（需有 .fai 索引）")
    p.add_argument("--min-pos",    type=int, default=1, help="只输出 POS >= min-pos 的记录")
    p.add_argument("--bgzip",      default="bgzip", help="bgzip 可执行文件路径")
    p.add_argument("--tabix",      default="tabix", help="tabix 可执行文件路径")
    p.add_argument("--dpr-threshold", type=float, default=0.15, help="het.pl 风格 AD 比值阈值（ref/alt > 阈值则过滤）")
    p.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="日志级别",
    )
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args   = parser.parse_args(argv)

    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s [%(levelname)s] %(message)s",
    )

    return run(
        gvcf_path      = args.gvcf,
        output_dir     = args.output_dir,
        ref_fasta      = args.ref_fasta,
        bgzip_bin      = args.bgzip,
        tabix_bin      = args.tabix,
        min_pos        = args.min_pos,
        dpr_threshold  = args.dpr_threshold,
    )


if __name__ == "__main__":
    raise SystemExit(main())
