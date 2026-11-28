#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
0_fasta_to_csv.py — 将 FASTA 文件逐碱基转换为 pos/base CSV。

作为模块使用：
    from script.fasta_to_csv import run
    run(input_path="ref.fna", output_path="ref.csv")

命令行使用：
    python 0_fasta_to_csv.py --input ref.fna --output ref.csv
"""

import argparse
import csv
import logging
import os

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# 核心逻辑
# ---------------------------------------------------------------------------

def run(input_path: str, output_path: str) -> int:
    """
    将 FASTA 文件转换为 CSV：
      - 第一列 pos  : 碱基在序列中的位置（从 1 开始）
      - 第二列 base : 对应位置的碱基字符

    Parameters
    ----------
    input_path  : FASTA 文件路径
    output_path : 输出 CSV 文件路径

    Returns
    -------
    int : 0 表示成功，非 0 表示失败
    """
    if not os.path.isfile(input_path):
        log.error("FASTA 文件不存在: %s", input_path)
        return 1

    out_dir = os.path.dirname(output_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    pos = 0
    try:
        with (
            open(input_path, "r", encoding="utf-8") as fasta_file,
            open(output_path, "w", encoding="utf-8", newline="") as csv_file,
        ):
            writer = csv.writer(csv_file)
            writer.writerow(["pos", "base"])

            for line in fasta_file:
                line = line.strip()
                if not line or line.startswith(">"):
                    continue
                for base in line:
                    pos += 1
                    writer.writerow([pos, base])
    except OSError as exc:
        log.error("I/O 错误: %s", exc)
        return 1

    log.info("已生成 CSV 文件（共 %d 个碱基位点）: %s", pos, output_path)
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="将 FASTA 文件逐碱基转换为 pos/base CSV",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input",  required=True, metavar="FASTA", help="输入 FASTA 文件路径")
    p.add_argument("--output", required=True, metavar="CSV",   help="输出 CSV 文件路径")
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

    return run(input_path=args.input, output_path=args.output)


if __name__ == "__main__":
    raise SystemExit(main())
