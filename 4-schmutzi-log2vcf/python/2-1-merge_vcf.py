#!/usr/bin/env python3
"""步骤 2-1：把大量单样本 VCF 分层合并为一个多样本 VCF。
"""

from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
from pathlib import Path
from typing import List, Optional, Sequence

log = logging.getLogger(__name__)


class MergeVcfError(RuntimeError):
    """本模块的领域异常。"""


def read_vcf_list(list_path: str) -> List[str]:
    """读取每行一个 VCF 路径的清单文件，并校验文件存在。"""
    path = Path(list_path)
    if not path.is_file():
        raise MergeVcfError(f"VCF 清单文件不存在: {list_path}")

    vcf_paths: List[str] = []
    missing: List[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        entry = line.strip()
        if not entry or entry.startswith("#"):
            continue
        if not Path(entry).is_file():
            missing.append(entry)
        vcf_paths.append(entry)

    if missing:
        preview = "\n  ".join(missing[:10])
        raise MergeVcfError(
            f"清单中有 {len(missing)} 个 VCF 不存在，前若干个：\n  {preview}")
    if not vcf_paths:
        raise MergeVcfError(f"VCF 清单为空: {list_path}")
    return vcf_paths


def run_command(command: Sequence[str]) -> None:
    """执行外部命令，失败时把 stderr 包装成领域异常抛出。"""
    log.debug("执行命令: %s", " ".join(command))
    completed = subprocess.run(list(command), stderr=subprocess.PIPE)
    if completed.returncode != 0:
        raise MergeVcfError(
            f"命令执行失败（退出码 {completed.returncode}）: {' '.join(command)}\n"
            f"{completed.stderr.decode(errors='replace')}")


def merge_one_batch(bcftools_bin: str,
                    batch_paths: Sequence[str],
                    output_path: Path,
                    threads: int,
                    missing_to_ref: bool,
                    temp_dir: Path) -> None:
    """合并一批 VCF；只有一个输入时直接复制，避免无谓的 merge 开销。"""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if len(batch_paths) == 1:
        shutil.copyfile(batch_paths[0], output_path)
        run_command([bcftools_bin, "index", "-t", "-f", str(output_path)])
        return

    # bcftools merge 通过 --file-list 读取输入，规避命令行长度限制
    list_file = temp_dir / (output_path.stem + ".filelist.txt")
    list_file.write_text("\n".join(batch_paths) + "\n", encoding="utf-8")

    command = [bcftools_bin, "merge", "--file-list", str(list_file),
               "--threads", str(threads)]
    if missing_to_ref:
        command.append("--missing-to-ref")
    command += ["-Oz", "-o", str(output_path)]
    run_command(command)
    run_command([bcftools_bin, "index", "-t", "-f", str(output_path)])


def merge_layered(bcftools_bin: str,
                  vcf_paths: Sequence[str],
                  output_vcf: str,
                  temp_dir: str,
                  threads: int,
                  batch_size: int,
                  missing_to_ref: bool) -> int:
    """按 ``batch_size`` 分层合并，返回合并层数。"""
    temp_path = Path(temp_dir)
    temp_path.mkdir(parents=True, exist_ok=True)

    current: List[str] = list(vcf_paths)
    level = 0
    while len(current) > 1:
        level += 1
        level_dir = temp_path / f"merge_level_{level}"
        level_dir.mkdir(parents=True, exist_ok=True)
        next_round: List[str] = []

        for batch_index in range(0, len(current), batch_size):
            batch = current[batch_index:batch_index + batch_size]
            batch_output = level_dir / f"batch_{batch_index // batch_size:05d}.vcf.gz"
            log.info("第 %d 层：合并第 %d 批（%d 个输入）",
                     level, batch_index // batch_size + 1, len(batch))
            merge_one_batch(bcftools_bin, batch, batch_output, threads,
                            missing_to_ref, level_dir)
            next_round.append(str(batch_output))

        log.info("第 %d 层完成：%d 个输入 -> %d 个中间文件",
                 level, len(current), len(next_round))
        current = next_round

    final_source = Path(current[0])
    output_path = Path(output_vcf)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(final_source, output_path)
    run_command([bcftools_bin, "index", "-t", "-f", str(output_path)])
    return level


def write_merge_stats(bcftools_bin: str, merged_vcf: str, stats_tsv: str) -> None:
    """记录合并结果的样本数与位点数（tidy long）。"""
    sample_result = subprocess.run([bcftools_bin, "query", "-l", merged_vcf],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if sample_result.returncode != 0:
        raise MergeVcfError("读取合并结果样本名失败: "
                            f"{sample_result.stderr.decode(errors='replace')}")
    sample_names = [name for name in
                    sample_result.stdout.decode().splitlines() if name.strip()]

    site_result = subprocess.run([bcftools_bin, "index", "-n", merged_vcf],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if site_result.returncode != 0:
        raise MergeVcfError("读取合并结果位点数失败: "
                            f"{site_result.stderr.decode(errors='replace')}")
    n_sites = int(site_result.stdout.decode().strip() or 0)

    # bcftools merge 遇到重名样本会自动加后缀，这里做一次显式检查
    duplicated = len(sample_names) - len(set(sample_names))

    stats_path = Path(stats_tsv)
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    with stats_path.open("w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"n_samples\t{len(sample_names)}\n")
        handle.write(f"n_sites\t{n_sites}\n")
        handle.write(f"n_duplicated_sample_names\t{duplicated}\n")

    if duplicated:
        log.warning("合并结果中有 %d 个重复样本名，请检查 input/path.txt", duplicated)


def run(vcf_list: str,
        output_vcf: str,
        stats_tsv: str,
        temp_dir: str,
        bcftools_bin: str,
        threads: int = 4,
        batch_size: int = 500,
        missing_to_ref: bool = True) -> int:
    """分层合并单样本 VCF，并写出合并结果的基本统计。

    参数
    ----
    vcf_list:
        每行一个单样本 ``.vcf.gz`` 路径的清单文件。
    output_vcf:
        合并输出的 ``.vcf.gz`` 路径。
    stats_tsv:
        合并统计输出路径。
    missing_to_ref:
        上游 ``site_mode=variant`` 时必须为 True，``site_mode=all`` 时应为 False。

    返回
    ----
    成功返回 0。
    """
    if batch_size < 2:
        raise MergeVcfError(f"batch_size 至少为 2，收到: {batch_size}")
    if threads < 1:
        raise MergeVcfError(f"threads 至少为 1，收到: {threads}")
    if shutil.which(bcftools_bin) is None and not Path(bcftools_bin).is_file():
        raise MergeVcfError(f"bcftools 不可用: {bcftools_bin}")

    vcf_paths = read_vcf_list(vcf_list)
    log.info("待合并单样本 VCF 数量: %d（batch_size=%d, missing_to_ref=%s）",
             len(vcf_paths), batch_size, missing_to_ref)

    levels = merge_layered(bcftools_bin, vcf_paths, output_vcf, temp_dir,
                           threads, batch_size, missing_to_ref)
    log.info("分层合并完成，共 %d 层，输出: %s", levels, output_vcf)

    write_merge_stats(bcftools_bin, output_vcf, stats_tsv)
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
    parser = argparse.ArgumentParser(description="分层合并单样本 VCF。")
    parser.add_argument("--vcf-list", required=True, help="单样本 VCF 清单文件")
    parser.add_argument("--output-vcf", required=True, help="合并输出 .vcf.gz")
    parser.add_argument("--stats-tsv", required=True, help="合并统计 TSV 输出路径")
    parser.add_argument("--temp-dir", required=True, help="中间文件目录")
    parser.add_argument("--bcftools-bin", required=True, help="bcftools 可执行文件")
    parser.add_argument("--threads", type=int, default=4, help="bcftools 线程数")
    parser.add_argument("--batch-size", type=int, default=500, help="每批合并的文件数")
    parser.add_argument("--missing-to-ref", type=str2bool, default=True,
                        help="是否把未记录位点补为 0/0")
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
            vcf_list=args.vcf_list,
            output_vcf=args.output_vcf,
            stats_tsv=args.stats_tsv,
            temp_dir=args.temp_dir,
            bcftools_bin=args.bcftools_bin,
            threads=args.threads,
            batch_size=args.batch_size,
            missing_to_ref=args.missing_to_ref,
        )
    except MergeVcfError as exc:
        log.error("%s", exc)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
