#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
2_process.py — 合并 2_tsv_df + 3_trim_csv + 3_coord_csv + 3_fillN，
               内存中完成全部转换，仅在最终输出时写一次磁盘。

命令行使用：
    python 2_process.py \\
        --snps-tsv   <OTHER_DIR/sample_vs_ref.snps.tsv> \\
        --coords-tsv <COORDS_DIR/sample_vs_ref.coords.tsv> \\
        --reference-csv <REFERENCE_CSV> \\
        --output-dir <FINAL_CSV_N_DIR>
"""

import argparse
import logging
import os

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# 参考序列容器
# ---------------------------------------------------------------------------

class ReferenceSeq:
    """按 1-based 位点随机访问参考碱基。

    内部用 numpy ``S1`` 数组存储（每位点 1 字节），取代原先的
    ``dict[int, str]``。
    """

    __slots__ = ("_bases", "length")

    def __init__(self, bases: np.ndarray):
        # 下标 0 留空不用，使 bases[pos] 即为 1-based 位点的碱基
        self._bases = bases
        self.length = len(bases) - 1

    @classmethod
    def from_csv(cls, reference_csv: str, chunk_rows: int = 500_000) -> "ReferenceSeq":
        """从 ``pos,base`` 两列的参考 CSV 构建。

        分块读取，避免一次性把整列字符串读成 object 数组占用几百 MB。
        """
        pos_chunks: list[np.ndarray] = []
        base_chunks: list[np.ndarray] = []
        for chunk in pd.read_csv(
            reference_csv,
            usecols=["pos", "base"],
            dtype={"pos": np.int64, "base": str},
            chunksize=chunk_rows,
        ):
            pos_chunks.append(chunk["pos"].to_numpy(dtype=np.int64))
            base_chunks.append(chunk["base"].to_numpy().astype("S1"))

        if not pos_chunks:
            raise RuntimeError(f"参考 CSV 为空: {reference_csv}")

        positions = np.concatenate(pos_chunks)
        bases = np.concatenate(base_chunks)
        del pos_chunks, base_chunks

        # 参考 CSV 的 pos 未必连续，未出现的位点一律视作 N
        max_pos = int(positions.max())
        table = np.full(max_pos + 1, b"N", dtype="S1")
        table[positions] = bases
        return cls(table)

    def base_at(self, pos: int):
        """取单个位点的碱基；越界返回 None（等价于原 dict.get 的缺省行为）。"""
        if pos < 1 or pos > self.length:
            return None
        return self._bases[pos].decode()

    def bases_at(self, positions, default=None) -> np.ndarray:
        """向量化取碱基，返回 object 数组；越界位置填 ``default``。"""
        pos = np.asarray(positions, dtype=np.int64)
        out = np.full(pos.shape, default, dtype=object)
        valid = (pos >= 1) & (pos <= self.length)
        if valid.any():
            out[valid] = self._bases[pos[valid]].astype("U1")
        return out


# ---------------------------------------------------------------------------
# 步骤一：解析 snps.tsv → DataFrame（原 2_tsv_df 逻辑）
# ---------------------------------------------------------------------------

def _parse_snps_tsv(snps_tsv: str, sample_name: str) -> pd.DataFrame:
    with open(snps_tsv, "r", encoding="utf-8", errors="ignore") as f:
        lines = [ln.strip() for ln in f if ln.strip()]

    try:
        header_idx = next(i for i, ln in enumerate(lines) if ln.startswith("[P1]"))
    except StopIteration:
        raise RuntimeError(f"无法在文件中找到 [P1] 表头行: {snps_tsv}")

    records = []
    for ln in lines[header_idx + 1:]:
        if ln.startswith("[") or ln.startswith("/"):
            continue
        parts = ln.split()
        if len(parts) < 12:
            continue
        records.append(parts[:12])

    columns = [
        "P1", "SUB_REF", "SUB_ALT", "P2", "BUFF", "DIST",
        "LEN_R", "LEN_Q", "FRM_ref", "FRM_qry", "REF_TAG", "QRY_TAG",
    ]
    df = pd.DataFrame(records, columns=columns)
    df["Ref_dir"]  = df["FRM_ref"]
    df["Samp_dir"] = df["FRM_qry"]
    df = df.drop(columns=["FRM_ref", "FRM_qry"])
    df["QRY_TAG"] = sample_name
    return df


# ---------------------------------------------------------------------------
# 步骤二：变异标准化（原 3_trim_csv 逻辑，用 pos→base dict 替代 FASTA）
# ---------------------------------------------------------------------------

def _trim_variants(df_hp: pd.DataFrame, ref: ReferenceSeq) -> pd.DataFrame:
    df_trim = df_hp[["P1", "SUB_REF", "SUB_ALT", "REF_TAG", "QRY_TAG"]].copy()
    df_trim["P1"] = df_trim["P1"].astype(int)
    # 按需向量化查表，越界位点为 NaN/None。
    df_trim["REAL_REF"] = ref.bases_at(df_trim["P1"].to_numpy())

    # POS_OUT：写入 VCF 的最终坐标。除缺失事件需左移到锚碱基外，均等于 P1。
    # 用独立列承载，避免改动 P1 干扰后面按 P1 的回填 merge 与 drop_duplicates。
    df_trim["POS_OUT"] = df_trim["P1"]

    # —— 插入事件（SUB_REF == '.'）
    # show-snps 的 P1 是插入点前一个参考碱基，直接用作锚碱基即符合 VCF 规范。
    ins = df_trim[df_trim["SUB_REF"] == "."]
    if not ins.empty:
        proc_ins = ins.groupby("P1").agg({
            "SUB_REF":  "first",
            "SUB_ALT":  "".join,
            "REF_TAG":  "first",
            "QRY_TAG":  "first",
            "REAL_REF": "first",
            "POS_OUT":  "first",
        }).reset_index()
        proc_ins["SUB_REF"] = proc_ins["REAL_REF"]
        proc_ins["SUB_ALT"] = proc_ins["REAL_REF"] + proc_ins["SUB_ALT"]
    else:
        proc_ins = pd.DataFrame(columns=df_trim.columns)

    # —— 缺失事件（SUB_ALT == '.'）
    delet = df_trim[df_trim["SUB_ALT"] == "."].sort_values("P1")
    if not delet.empty:
        deletion_groups: list[list] = []
        current_group = [delet.iloc[0]]
        for i in range(1, len(delet)):
            if delet.iloc[i]["P1"] == current_group[-1]["P1"] + 1:
                current_group.append(delet.iloc[i])
            else:
                deletion_groups.append(current_group)
                current_group = [delet.iloc[i]]
        deletion_groups.append(current_group)

        proc_del_list = []
        for group in deletion_groups:
            first_row = group[0].copy()
            start = int(first_row["P1"])
            deleted = "".join(row["SUB_REF"] for row in group)

            anchor = ref.base_at(start - 1)
            if anchor is not None:
                first_row["POS_OUT"] = start - 1
                first_row["SUB_REF"] = anchor + deleted
                first_row["SUB_ALT"] = anchor
            else:
                anchor = ref.base_at(start + len(deleted))
                if anchor is None:
                    log.warning(
                        "缺失事件无可用锚碱基，跳过: %s POS=%d LEN=%d",
                        first_row["QRY_TAG"], start, len(deleted),
                    )
                    continue
                first_row["POS_OUT"] = start
                first_row["SUB_REF"] = deleted + anchor
                first_row["SUB_ALT"] = anchor
            proc_del_list.append(first_row)
        proc_del = (
            pd.DataFrame(proc_del_list) if proc_del_list
            else pd.DataFrame(columns=df_trim.columns)
        )
    else:
        proc_del = pd.DataFrame(columns=df_trim.columns)

    # —— 其他（SNP/替换）
    other = df_trim[(df_trim["SUB_REF"] != ".") & (df_trim["SUB_ALT"] != ".")]

    parts = [df for df in (other, proc_ins, proc_del) if not df.empty]
    final_data = (
        pd.concat(parts, ignore_index=True) if parts
        else pd.DataFrame(columns=df_trim.columns)
    )

    # 回填原始其他列
    df_hp_rest = df_hp.drop(columns=["SUB_REF", "SUB_ALT", "REF_TAG", "QRY_TAG"]).copy()
    df_hp_rest["P1"] = df_hp_rest["P1"].astype(int)
    df_out = (
        final_data.merge(df_hp_rest, on="P1", how="left")
        .drop_duplicates(subset="P1")
        .sort_values(by="P1")
    )
    # 回填完成后再把坐标切换为 VCF 坐标（缺失事件已左移一位）
    if "POS_OUT" in df_out.columns:
        df_out["P1"] = df_out["POS_OUT"].astype(int)
        df_out = df_out.drop(columns=["POS_OUT"]).sort_values(by="P1")
    return df_out


# ---------------------------------------------------------------------------
# 步骤三：解析 coords.tsv → 未覆盖位点集合（原 3_coord_csv 逻辑）
# ---------------------------------------------------------------------------

def _parse_uncovered(coords_tsv: str) -> tuple[np.ndarray, str | None]:
    """解析 coords.tsv，返回（未覆盖位点数组, 参考序列名）。

    参考序列名取自 [TAGS] 列，用于样本无任何变异、无法从变异表反推
    REF_TAG 时兜底。
    """
    blocks: list[tuple[int, int]] = []
    ref_len: int | None = None
    ref_tag: str | None = None

    with open(coords_tsv, "r") as f:
        idx_s1 = idx_e1 = idx_lenr = idx_tags = -1
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("[S1]"):
                header = line.split("\t")
                idx_s1   = header.index("[S1]")
                idx_e1   = header.index("[E1]")
                idx_lenr = header.index("[LEN R]")
                idx_tags = header.index("[TAGS]") if "[TAGS]" in header else -1
                break
        else:
            raise RuntimeError(f"coords 文件缺少 [S1] 表头行: {coords_tsv}")

        for line in f:
            line = line.strip()
            if not line or line.startswith("["):
                continue
            cols = line.split("\t")
            blocks.append((int(cols[idx_s1]), int(cols[idx_e1])))
            if ref_len is None:
                ref_len = int(cols[idx_lenr])
            if ref_tag is None and 0 <= idx_tags < len(cols):
                ref_tag = cols[idx_tags]

    if ref_len is None:
        raise RuntimeError(f"无法从 coords 文件中获取参考序列长度: {coords_tsv}")

    # numpy 布尔数组切片赋值
    covered = np.zeros(ref_len + 1, dtype=bool)
    for s, e in blocks:
        start = max(1, s)
        end = min(ref_len, e)
        if start <= end:
            covered[start:end + 1] = True

    uncovered = np.flatnonzero(~covered[1:]) + 1
    return uncovered, ref_tag


# ---------------------------------------------------------------------------
# 步骤四：补 N 位点
# ---------------------------------------------------------------------------

def _fill_n(
    df_trimmed:  pd.DataFrame,
    uncovered:   np.ndarray,
    ref:         ReferenceSeq,
    sample_name: str,
    ref_tag:     str | None = None,
) -> pd.DataFrame:
    """把未覆盖位点补成 N 记录。
    注意：这里**不能**因为 ``df_trimmed`` 为空就直接返回。
    """
    if uncovered.size == 0:
        return df_trimmed

    cols = df_trimmed.columns
    # REF_TAG 优先取自变异表；样本无任何变异时回退到 coords 解析出的参考名
    if not df_trimmed.empty:
        ref_tag = df_trimmed["REF_TAG"].iat[0]
    elif ref_tag is None:
        ref_tag = "N"

    df_n            = pd.DataFrame("N", index=range(uncovered.size), columns=cols)
    df_n["P1"]      = uncovered
    df_n["SUB_REF"] = ref.bases_at(uncovered, default="N")
    df_n["SUB_ALT"] = "N"

    df       = pd.concat([df_trimmed, df_n], ignore_index=True)
    df["P1"] = pd.to_numeric(df["P1"], errors="coerce")
    df.sort_values(by="P1", inplace=True)

    mask = df["SUB_ALT"] == "N"
    df.loc[mask, "REF_TAG"]  = ref_tag
    df.loc[mask, "QRY_TAG"]  = sample_name
    df.loc[mask, "REAL_REF"] = df.loc[mask, "SUB_REF"]
    for col in ["P2", "BUFF", "DIST", "LEN_R", "LEN_Q", "Ref_dir", "Samp_dir"]:
        df.loc[mask, col] = 1

    return df


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def run(
    snps_tsv:      str,
    coords_tsv:    str,
    reference_csv: str,
    output_dir:    str,
) -> int:
    sample_name = os.path.basename(snps_tsv).replace("_vs_ref.snps.tsv", "")

    for path, label in [
        (snps_tsv,      "snps TSV"),
        (coords_tsv,    "coords TSV"),
        (reference_csv, "参考碱基 CSV"),
    ]:
        if not os.path.isfile(path):
            log.error("%s 不存在: %s", label, path)
            return 1

    try:
        # 读取参考碱基，构建按位点随机访问的紧凑数组
        ref = ReferenceSeq.from_csv(reference_csv)

        # 步骤一：snps.tsv → DataFrame
        df_variants = _parse_snps_tsv(snps_tsv, sample_name)
        log.info("[%s] snps 解析完成，行数: %d", sample_name, len(df_variants))

        # 步骤二：变异标准化
        df_trimmed = _trim_variants(df_variants, ref)
        log.info("[%s] 变异标准化完成，行数: %d", sample_name, len(df_trimmed))

        # 步骤三：coords.tsv → 未覆盖位点
        uncovered, ref_tag = _parse_uncovered(coords_tsv)
        log.info("[%s] 未覆盖位点数: %d", sample_name, uncovered.size)

        # 步骤四：补 N 位点
        df_final = _fill_n(df_trimmed, uncovered, ref, sample_name, ref_tag)
        log.info("[%s] 补 N 完成，行数: %d", sample_name, len(df_final))

        # 唯一落盘
        os.makedirs(output_dir, exist_ok=True)
        out_csv = os.path.join(output_dir, f"{sample_name}.csv")
        df_final.to_csv(out_csv, index=False, encoding="utf-8")
        log.info("[%s] -> %s", sample_name, out_csv)

    except Exception as exc:
        log.error("[%s] 处理失败: %s", sample_name, exc)
        return 1

    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="合并 SNP 解析 + 变异标准化 + 覆盖度 + N 补全，仅最终写一次磁盘",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--snps-tsv",      required=True, help="show-snps 输出的 .snps.tsv 文件")
    p.add_argument("--coords-tsv",    required=True, help="show-coords 输出的 .coords.tsv 文件")
    p.add_argument("--reference-csv", required=True, help="参考碱基 CSV（pos, base 两列）")
    p.add_argument("--output-dir",    required=True, help="输出 CSV 的目录")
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
        snps_tsv      = args.snps_tsv,
        coords_tsv    = args.coords_tsv,
        reference_csv = args.reference_csv,
        output_dir    = args.output_dir,
    )


if __name__ == "__main__":
    raise SystemExit(main())
