#!/usr/bin/env python3
"""步骤 3-1：合并结果的后处理与质控统计。
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
from pathlib import Path
from typing import Dict, Optional, Sequence

log = logging.getLogger(__name__)


class PostprocessError(RuntimeError):
    """本模块的领域异常。"""


def run_command(command: Sequence[str], stdout=None) -> None:
    """执行外部命令，失败时把 stderr 包装成领域异常抛出。"""
    log.debug("执行命令: %s", " ".join(str(item) for item in command))
    completed = subprocess.run([str(item) for item in command],
                               stdout=stdout, stderr=subprocess.PIPE)
    if completed.returncode != 0:
        raise PostprocessError(
            f"命令执行失败（退出码 {completed.returncode}）: "
            f"{' '.join(str(item) for item in command)}\n"
            f"{completed.stderr.decode(errors='replace')}")


def require_tool(tool_path: str, label: str) -> None:
    """校验外部工具可用。"""
    if shutil.which(tool_path) is None and not Path(tool_path).is_file():
        raise PostprocessError(f"{label} 不可用: {tool_path}")


def drop_n_alleles_step(input_vcf: str,
                        output_vcf: Path,
                        bcftools_bin: str,
                        bgzip_bin: str,
                        filter_n_bin: str,
                        threads: int,
                        drop_all_missing: bool = False,
                        absent_sites: str = "none") -> None:
    """调用 C++ 过滤器移除 ALT 中的 N 等位基因。

    数据流为 ``bcftools view -> filter_n_alts -> bgzip``，全程管道，不落中间明文。
    过滤器不删除位点：ALT 全为 N 时降级为 ``ALT=.`` 的单态行，其他样本的 0/0 得以保留。

    参数
    ----
    drop_all_missing:
        为真时丢弃全样本均缺失的位点；默认保留，以保证位点集合稳定。
    absent_sites:
        写入头部的 absent-sites 声明，取值 ``none``/``ref``/``unknown``。
    """
    require_tool(filter_n_bin, "N 等位基因过滤器")

    filter_command = [filter_n_bin, "--threads", str(threads),
                      "--absent-sites", absent_sites]
    if drop_all_missing:
        filter_command.append("--drop-all-missing")

    view_proc = subprocess.Popen(
        [bcftools_bin, "view", "--threads", str(threads), input_vcf],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    filter_proc = subprocess.Popen(
        filter_command,
        stdin=view_proc.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    # 让上游进程在下游退出时能收到 SIGPIPE
    if view_proc.stdout is not None:
        view_proc.stdout.close()

    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    with output_vcf.open("wb") as out_handle:
        bgzip_proc = subprocess.Popen(
            [bgzip_bin, "-@", str(threads)],
            stdin=filter_proc.stdout, stdout=out_handle, stderr=subprocess.PIPE)
        if filter_proc.stdout is not None:
            filter_proc.stdout.close()
        bgzip_stderr = bgzip_proc.communicate()[1]

    filter_stderr = filter_proc.communicate()[1]
    view_stderr = view_proc.communicate()[1]

    for name, proc, stderr_bytes in (("bcftools view", view_proc, view_stderr),
                                     ("filter_n_alts", filter_proc, filter_stderr),
                                     ("bgzip", bgzip_proc, bgzip_stderr)):
        if proc.returncode != 0:
            raise PostprocessError(
                f"{name} 失败（退出码 {proc.returncode}）: "
                f"{(stderr_bytes or b'').decode(errors='replace')}")


def fill_tags_step(input_vcf: str, output_vcf: Path,
                   bcftools_bin: str, threads: int) -> None:
    """用 ``bcftools +fill-tags`` 重算 AC/AN。"""
    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    run_command([bcftools_bin, "+fill-tags", input_vcf,
                 "--threads", str(threads), "-Oz", "-o", str(output_vcf),
                 "--", "-t", "AC,AN"])


def parse_psc_missing(bcftools_bin: str, vcf_path: str) -> Dict[str, int]:
    """从 ``bcftools stats -s -`` 的 PSC 段读取每样本缺失位点数。"""
    completed = subprocess.run([bcftools_bin, "stats", "-s", "-", vcf_path],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if completed.returncode != 0:
        raise PostprocessError(
            f"bcftools stats 失败: {completed.stderr.decode(errors='replace')}")

    missing_by_sample: Dict[str, int] = {}
    for line in completed.stdout.decode(errors="replace").splitlines():
        if not line.startswith("PSC\t"):
            continue
        fields = line.split("\t")
        # PSC 列定义：[3]sample ... [14]nMissing（1-based，对应索引 2 与 13）
        if len(fields) < 14:
            continue
        missing_by_sample[fields[2]] = int(fields[13])
    if not missing_by_sample:
        raise PostprocessError("bcftools stats 没有输出任何 PSC 行，无法统计缺失率")
    return missing_by_sample


def write_sample_stats(bcftools_bin: str, vcf_path: str, stats_tsv: str) -> int:
    """输出每样本缺失率的 tidy long 表，返回样本数。"""
    site_result = subprocess.run([bcftools_bin, "index", "-n", vcf_path],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if site_result.returncode != 0:
        raise PostprocessError(
            f"读取位点数失败: {site_result.stderr.decode(errors='replace')}")
    n_sites = int(site_result.stdout.decode().strip() or 0)
    if n_sites == 0:
        raise PostprocessError(f"VCF 中没有任何位点: {vcf_path}")

    missing_by_sample = parse_psc_missing(bcftools_bin, vcf_path)

    stats_path = Path(stats_tsv)
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    with stats_path.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tmetric\tvalue\n")
        for sample_id in sorted(missing_by_sample):
            n_missing = missing_by_sample[sample_id]
            handle.write(f"{sample_id}\tn_sites\t{n_sites}\n")
            handle.write(f"{sample_id}\tn_missing\t{n_missing}\n")
            handle.write(f"{sample_id}\tmissing_rate\t{n_missing / n_sites:.6f}\n")
    return len(missing_by_sample)


def run(input_vcf: str,
        output_vcf: str,
        stats_tsv: str,
        temp_dir: str,
        bcftools_bin: str,
        bgzip_bin: str,
        filter_n_bin: str = "",
        drop_n_alleles: bool = False,
        fill_tags: bool = True,
        threads: int = 4,
        drop_all_missing: bool = False,
        absent_sites: str = "none") -> int:
    """对合并后的 VCF 做后处理并输出质控统计。

    参数
    ----
    input_vcf:
        步骤 2 产出的合并 VCF。
    output_vcf:
        后处理输出的 ``.vcf.gz``。
    stats_tsv:
        每样本缺失率统计输出路径（tidy long）。
    drop_n_alleles:
        是否执行 N 等位基因清理；仅在步骤 1 使用 ``lowconf_repr=N`` 时需要。
    fill_tags:
        是否重算 AC/AN。
    drop_all_missing:
        清理 N 时是否丢弃全样本均缺失的位点，默认保留。
    absent_sites:
        写入头部的 absent-sites 声明；``site_mode=all`` 时保持 ``none`` 即可。

    返回
    ----
    成功返回 0。
    """
    if not Path(input_vcf).is_file():
        raise PostprocessError(f"输入 VCF 不存在: {input_vcf}")
    if threads < 1:
        raise PostprocessError(f"threads 至少为 1，收到: {threads}")
    require_tool(bcftools_bin, "bcftools")
    require_tool(bgzip_bin, "bgzip")

    temp_path = Path(temp_dir)
    temp_path.mkdir(parents=True, exist_ok=True)
    output_path = Path(output_vcf)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    current_vcf = input_vcf

    if drop_n_alleles:
        if not filter_n_bin:
            raise PostprocessError("drop_n_alleles 为真时必须提供 filter_n_bin")
        log.info("清理 ALT 中的 N 等位基因（位点不会被删除，ALT 全为 N 时降级为 ALT=.）")
        n_dropped_vcf = temp_path / "3-1-n_dropped.vcf.gz"
        drop_n_alleles_step(current_vcf, n_dropped_vcf, bcftools_bin,
                            bgzip_bin, filter_n_bin, threads,
                            drop_all_missing=drop_all_missing,
                            absent_sites=absent_sites)
        run_command([bcftools_bin, "index", "-t", "-f", str(n_dropped_vcf)])
        current_vcf = str(n_dropped_vcf)
    else:
        log.info("跳过 N 等位基因清理（上游 lowconf_repr=missing 时无需该步骤）")

    if fill_tags:
        log.info("重算 AC/AN")
        filled_vcf = temp_path / "3-1-filled.vcf.gz"
        fill_tags_step(current_vcf, filled_vcf, bcftools_bin, threads)
        current_vcf = str(filled_vcf)

    if Path(current_vcf).resolve() != output_path.resolve():
        shutil.copyfile(current_vcf, output_path)
    run_command([bcftools_bin, "index", "-t", "-f", str(output_path)])

    n_samples = write_sample_stats(bcftools_bin, str(output_path), stats_tsv)
    log.info("后处理完成：%d 个样本，输出 %s", n_samples, output_path)
    return 0


def str2bool(text: str) -> bool:
    """把配置里的 ``true``/``false`` 字符串转为布尔值。"""
    normalized = str(text).strip().lower()
    if normalized in ("true", "yes", "1", "on"):
        return True
    if normalized in ("false", "no", "0", "off"):
        return False
    raise argparse.ArgumentTypeError(f"无法解析为布尔值: {text}")


def build_parser() -> argparse.ArgumentParser:
    """定义命令行参数。"""
    parser = argparse.ArgumentParser(description="合并 VCF 的后处理与质控统计。")
    parser.add_argument("--input-vcf", required=True, help="步骤 2 的合并 VCF")
    parser.add_argument("--output-vcf", required=True, help="后处理输出 .vcf.gz")
    parser.add_argument("--stats-tsv", required=True, help="每样本缺失率 TSV")
    parser.add_argument("--temp-dir", required=True, help="中间文件目录")
    parser.add_argument("--bcftools-bin", required=True, help="bcftools 可执行文件")
    parser.add_argument("--bgzip-bin", required=True, help="bgzip 可执行文件")
    parser.add_argument("--filter-n-bin", default="", help="N 等位基因过滤器路径")
    parser.add_argument("--drop-n-alleles", type=str2bool, default=False,
                        help="是否清理 ALT 中的 N")
    parser.add_argument("--fill-tags", type=str2bool, default=True,
                        help="是否重算 AC/AN")
    parser.add_argument("--drop-all-missing", type=str2bool, default=False,
                        help="是否丢弃全部样本均缺失的零信息位点")
    parser.add_argument("--absent-sites", default="none",
                        choices=["none", "ref", "unknown"],
                        help="写入头部的 absent-sites 语义声明")
    parser.add_argument("--threads", type=int, default=4, help="线程数")
    parser.add_argument("--log-level", default="INFO", help="日志级别")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    """命令行入口。"""
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, str(args.log_level).upper(), logging.INFO),
        format="[%(asctime)s][%(levelname)s] %(message)s")
    try:
        return run(
            input_vcf=args.input_vcf,
            output_vcf=args.output_vcf,
            stats_tsv=args.stats_tsv,
            temp_dir=args.temp_dir,
            bcftools_bin=args.bcftools_bin,
            bgzip_bin=args.bgzip_bin,
            filter_n_bin=args.filter_n_bin,
            drop_n_alleles=args.drop_n_alleles,
            fill_tags=args.fill_tags,
            threads=args.threads,
            drop_all_missing=args.drop_all_missing,
            absent_sites=args.absent_sites,
        )
    except PostprocessError as exc:
        log.error("%s", exc)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
