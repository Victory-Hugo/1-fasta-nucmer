#!/usr/bin/env python3
"""步骤 1-1：将单个 schmutzi endocaller 日志转换为单样本 VCF。
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

log = logging.getLogger(__name__)

# schmutzi 日志的期望表头，用于校验输入文件确实是 endocaller 日志
EXPECTED_HEADER: Tuple[str, ...] = (
    "pos", "refBase", "base", "qual", "avgmapq", "cov", "supp",
    "pa", "pc", "pg", "pt",
)

# 合法的 DNA 碱基字符集合
VALID_BASES = frozenset("ACGT")

# 位点判定结果的四种状态
STATE_CONF_REF = "conf_ref"    # 高置信且等于参考
STATE_CONF_ALT = "conf_alt"    # 高置信且为替换变异
STATE_CONF_DEL = "conf_del"    # 高置信且为参考碱基缺失
STATE_LOWCONF = "lowconf"      # 低置信（无覆盖、质量不足、被 mask 等）


class Log2VcfError(RuntimeError):
    """本模块的领域异常，便于上层区分预期错误与意外崩溃。"""


# --------------------------------------------------------------------------
# 输入解析
# --------------------------------------------------------------------------

def parse_mask_region(spec: str) -> frozenset:
    """把 ``"3106-3107,303-315"`` 形式的区间字符串展开为位点集合。

    参数
    ----
    spec:
        逗号分隔的区间或单点，空串表示不 mask 任何位点。

    返回
    ----
    被 mask 的 1-based 位点集合。
    """
    masked: set = set()
    for chunk in (spec or "").split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "-" in chunk:
            start_text, _, end_text = chunk.partition("-")
            try:
                start, end = int(start_text), int(end_text)
            except ValueError as exc:
                raise Log2VcfError(f"mask_region 区间格式非法: {chunk}") from exc
            if start > end:
                raise Log2VcfError(f"mask_region 区间起点大于终点: {chunk}")
            masked.update(range(start, end + 1))
        else:
            try:
                masked.add(int(chunk))
            except ValueError as exc:
                raise Log2VcfError(f"mask_region 位点格式非法: {chunk}") from exc
    return frozenset(masked)


def parse_float(text: str) -> float:
    """把 qual 列解析为浮点数；``-nan``/``nan``/空值一律返回 NaN。

    实测存在 ``qual=-nan`` 的异常行，NaN 与任何阈值比较均为 False，
    因此这类位点会自然落入低置信分支，无需额外分支判断。
    """
    try:
        return float(text)
    except (TypeError, ValueError):
        return float("nan")


def parse_int(text: str) -> int:
    """把 cov/supp 列解析为整数；非法值返回 0（等价于无支持）。"""
    try:
        return int(text)
    except (TypeError, ValueError):
        return 0


class SubstitutionRecord:
    """一个替换位点（``pos`` 为纯数字的日志行）。"""

    __slots__ = ("pos", "ref_base", "base", "qual", "cov")

    def __init__(self, pos: int, ref_base: str, base: str, qual: float, cov: int):
        self.pos = pos
        self.ref_base = ref_base
        self.base = base
        self.qual = qual
        self.cov = cov


class InsertionRecord:
    """一条插入候选（``pos`` 形如 ``309i`` 的日志行）。"""

    __slots__ = ("pos", "base", "qual", "cov")

    def __init__(self, pos: int, base: str, qual: float, cov: int):
        self.pos = pos
        self.base = base
        self.qual = qual
        self.cov = cov


def read_endo_log(log_path: str) -> Tuple[Dict[int, SubstitutionRecord],
                                          Dict[int, List[InsertionRecord]]]:
    """读取 endocaller 日志，返回（替换位点表, 按锚点分组的插入候选表）。

    参数
    ----
    log_path:
        ``<sample>.endo.log`` 的路径。

    返回
    ----
    ``(substitutions, insertions)``，前者以位点为键，后者以插入锚点为键、
    值为该锚点上的全部候选行（保持文件中的原始顺序）。
    """
    path = Path(log_path)
    if not path.is_file():
        raise Log2VcfError(f"schmutzi 日志不存在: {log_path}")

    substitutions: Dict[int, SubstitutionRecord] = {}
    insertions: Dict[int, List[InsertionRecord]] = {}

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if tuple(header[:len(EXPECTED_HEADER)]) != EXPECTED_HEADER:
            raise Log2VcfError(
                f"日志表头与 schmutzi endocaller 格式不符: {log_path}\n"
                f"  期望前 {len(EXPECTED_HEADER)} 列: {EXPECTED_HEADER}\n"
                f"  实际读到: {tuple(header)}"
            )

        for line_no, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                raise Log2VcfError(
                    f"{log_path} 第 {line_no} 行列数不足 7: {line!r}"
                )

            pos_text = fields[0]
            # base 列可能是单个空格（实测存在的异常行），统一去空白后再判定
            base = fields[2].strip().upper()
            qual = parse_float(fields[3])
            cov = parse_int(fields[5])

            if pos_text.endswith("i"):
                # 插入行：pos 去掉尾部 i 即为左锚点位点
                try:
                    anchor = int(pos_text[:-1])
                except ValueError as exc:
                    raise Log2VcfError(
                        f"{log_path} 第 {line_no} 行插入位点格式非法: {pos_text}"
                    ) from exc
                insertions.setdefault(anchor, []).append(
                    InsertionRecord(anchor, base, qual, cov)
                )
                continue

            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise Log2VcfError(
                    f"{log_path} 第 {line_no} 行位点格式非法: {pos_text}"
                ) from exc

            if pos in substitutions:
                raise Log2VcfError(
                    f"{log_path} 第 {line_no} 行位点 {pos} 重复出现，日志异常"
                )
            substitutions[pos] = SubstitutionRecord(
                pos, fields[1].strip().upper(), base, qual, cov
            )

    if not substitutions:
        raise Log2VcfError(f"日志中没有解析到任何替换位点: {log_path}")
    return substitutions, insertions


# --------------------------------------------------------------------------
# 位点状态判定
# --------------------------------------------------------------------------

def classify_sites(substitutions: Dict[int, SubstitutionRecord],
                   min_qual: float,
                   min_cov: int,
                   masked_positions: frozenset) -> Dict[int, str]:
    """对每个替换位点给出 STATE_* 判定。

    判定顺序：被 mask 或参考碱基非 ACGT 的位点直接判低置信；其余按
    ``qual >= min_qual and cov >= min_cov`` 判断置信度；通过后再按
    ``base`` 区分参考、替换与缺失。
    """
    states: Dict[int, str] = {}
    for pos, rec in substitutions.items():
        # rCRS 3107 等参考碱基本身不是 ACGT 的位点无法构造合法 REF，一律低置信
        if pos in masked_positions or rec.ref_base not in VALID_BASES:
            states[pos] = STATE_LOWCONF
            continue
        if not (rec.qual >= min_qual and rec.cov >= min_cov):
            states[pos] = STATE_LOWCONF
            continue
        if rec.base == "D":
            states[pos] = STATE_CONF_DEL
        elif rec.base in VALID_BASES:
            states[pos] = (STATE_CONF_REF if rec.base == rec.ref_base
                           else STATE_CONF_ALT)
        else:
            # base 为 N、空白或其它非法字符
            states[pos] = STATE_LOWCONF
    return states


def merge_deletion_runs(states: Dict[int, str],
                        positions: Sequence[int]) -> List[Tuple[int, int]]:
    """把连续的 STATE_CONF_DEL 位点合并为 ``[(start, end), ...]`` 区间。

    真实数据中 514+515、3106+3107、286+287 这类相邻缺失成对出现，
    必须合并为单条 VCF 记录，否则会产生互相重叠的 deletion。
    """
    runs: List[Tuple[int, int]] = []
    start: Optional[int] = None
    previous: Optional[int] = None

    for pos in positions:
        if states.get(pos) == STATE_CONF_DEL:
            if start is None:
                start = pos
            elif previous is not None and pos != previous + 1:
                # 位点不连续，先收束上一段
                runs.append((start, previous))
                start = pos
            previous = pos
        else:
            if start is not None and previous is not None:
                runs.append((start, previous))
            start = None
            previous = None

    if start is not None and previous is not None:
        runs.append((start, previous))
    return runs


# --------------------------------------------------------------------------
# VCF 记录构造
# --------------------------------------------------------------------------

class VcfRecord:
    """一条待输出的 VCF 记录。"""

    __slots__ = ("pos", "ref", "alt", "qual", "genotype", "depth", "order")

    def __init__(self, pos: int, ref: str, alt: str, qual: float,
                 genotype: str, depth: int, order: int):
        self.pos = pos
        self.ref = ref
        self.alt = alt
        self.qual = qual
        self.genotype = genotype
        self.depth = depth
        # 同一 POS 上的排序键：先输出替换记录，再输出 indel 记录
        self.order = order


def format_genotype(allele_index: Optional[int], ploidy: int) -> str:
    """生成基因型串；``allele_index`` 为 None 表示缺失。

    线粒体本身是单倍体，但既有的下游合并 VCF 使用 ``0/0``、``1/1``、``./.``
    这种二倍体写法，因此倍性可配置以保证与既有数据一致。
    """
    token = "." if allele_index is None else str(allele_index)
    return "/".join([token] * ploidy)


def build_records(substitutions: Dict[int, SubstitutionRecord],
                  insertions: Dict[int, List[InsertionRecord]],
                  states: Dict[int, str],
                  min_qual: float,
                  min_cov: int,
                  masked_positions: frozenset,
                  site_mode: str,
                  lowconf_repr: str,
                  ploidy: int,
                  insertion_policy: str) -> Tuple[List[VcfRecord], Dict[str, int]]:
    """把位点判定结果翻译为 VCF 记录列表，同时返回统计计数。

    参数
    ----
    site_mode:
        ``variant`` 只输出变异位点与低置信位点；``all`` 额外输出全部参考位点。
    lowconf_repr:
        ``missing`` 输出 ``ALT=.``、``GT=./.``；``N`` 输出 ``ALT=N``、``GT=1/1``
        以兼容旧的「N 值处理」后处理流程。
    insertion_policy:
        同一锚点存在多条插入候选时的策略：``skip`` 全部丢弃、``best`` 取 qual
        最高者（并列则丢弃）、``concat`` 按文件顺序拼接为多碱基插入。
    """
    positions = sorted(substitutions)
    stats: Dict[str, int] = {
        "n_sites_total": len(positions),
        "n_conf_ref": 0,
        "n_conf_alt": 0,
        "n_conf_del_positions": 0,
        "n_lowconf": 0,
        "n_masked": 0,
        "n_ref_ambiguous": 0,
        "n_deletion_records": 0,
        "n_deletion_unanchored_skipped": 0,
        "n_deletion_ambiguous_ref_skipped": 0,
        "n_insertion_records": 0,
        "n_insertion_ambiguous_skipped": 0,
        "n_insertion_unanchored_skipped": 0,
        "n_indel_absorbed_snv": 0,
    }
    stats["n_masked"] = sum(1 for pos in positions if pos in masked_positions)
    # rCRS 3107 这类参考碱基本身不是 ACGT 的位点：无法写出合法 REF，单独计数
    stats["n_ref_ambiguous"] = sum(
        1 for pos in positions if substitutions[pos].ref_base not in VALID_BASES)

    # 被 indel 记录吸收掉的锚点位置，不再单独输出替换记录
    absorbed: set = set()
    records: List[VcfRecord] = []

    # ---- 1. deletion：合并连续区间后左锚定输出 ----
    deletion_runs = merge_deletion_runs(states, positions)
    for start, end in deletion_runs:
        stats["n_conf_del_positions"] += end - start + 1
        anchor = start - 1
        anchor_rec = substitutions.get(anchor)
        anchor_state = states.get(anchor)

        # 锚点必须存在、参考碱基合法、且自身高置信，否则整段缺失无法可靠表达
        if (anchor_rec is None
                or anchor_rec.ref_base not in VALID_BASES
                or anchor_state not in (STATE_CONF_REF, STATE_CONF_ALT)):
            stats["n_deletion_unanchored_skipped"] += 1
            for pos in range(start, end + 1):
                states[pos] = STATE_LOWCONF
            continue

        ref_allele = anchor_rec.ref_base + "".join(
            substitutions[pos].ref_base for pos in range(start, end + 1)
        )
        # 缺失段右侧紧邻的参考碱基若不是 ACGT（典型如 rCRS 3107 的人为占位 N），
        # 说明这段「缺失」是参考序列占位造成的假象而非真实变异，整段丢弃。
        # 只针对确实报出 D 的样本生效，不影响该位点报出正常碱基的样本。
        next_rec = substitutions.get(end + 1)
        ambiguous_neighbour = (next_rec is not None
                               and next_rec.ref_base not in VALID_BASES)
        if ambiguous_neighbour or any(char not in VALID_BASES for char in ref_allele):
            stats["n_deletion_ambiguous_ref_skipped"] += 1
            for pos in range(start, end + 1):
                states[pos] = STATE_LOWCONF
            continue

        # 锚点自身若是 SNV，把该替换并入 ALT，避免同位点输出两条矛盾记录
        if anchor_state == STATE_CONF_ALT:
            alt_allele = anchor_rec.base
            stats["n_indel_absorbed_snv"] += 1
        else:
            alt_allele = anchor_rec.ref_base
        absorbed.add(anchor)

        run_qual = min(substitutions[pos].qual for pos in range(start, end + 1))
        run_cov = min(substitutions[pos].cov for pos in range(start, end + 1))
        records.append(VcfRecord(anchor, ref_allele, alt_allele, run_qual,
                                 format_genotype(1, ploidy), run_cov, order=1))
        stats["n_deletion_records"] += 1

    # ---- 2. insertion：按锚点逐个处理 ----
    for anchor in sorted(insertions):
        candidates = insertions[anchor]
        chosen: Optional[InsertionRecord] = None
        inserted_seq: Optional[str] = None

        if len(candidates) == 1:
            chosen = candidates[0]
            inserted_seq = chosen.base
        elif insertion_policy == "concat":
            # 视为多碱基插入，按文件出现顺序拼接
            chosen = max(candidates, key=lambda item: item.qual)
            inserted_seq = "".join(item.base for item in candidates)
        elif insertion_policy == "best":
            ranked = sorted(candidates, key=lambda item: item.qual, reverse=True)
            # qual 并列说明 schmutzi 无法区分候选，不做武断选择
            if len(ranked) >= 2 and ranked[0].qual == ranked[1].qual:
                stats["n_insertion_ambiguous_skipped"] += 1
                continue
            chosen = ranked[0]
            inserted_seq = chosen.base
        else:  # skip
            stats["n_insertion_ambiguous_skipped"] += 1
            continue

        if (chosen is None or inserted_seq is None
                or any(char not in VALID_BASES for char in inserted_seq)):
            stats["n_insertion_ambiguous_skipped"] += 1
            continue
        if not (chosen.qual >= min_qual and chosen.cov >= min_cov):
            continue

        anchor_rec = substitutions.get(anchor)
        anchor_state = states.get(anchor)
        # 锚点已被 deletion 占用，或锚点本身不可靠时，插入无法安全表达
        if (anchor_rec is None
                or anchor in absorbed
                or anchor_rec.ref_base not in VALID_BASES
                or anchor_state not in (STATE_CONF_REF, STATE_CONF_ALT)):
            stats["n_insertion_unanchored_skipped"] += 1
            continue

        anchor_base = (anchor_rec.base if anchor_state == STATE_CONF_ALT
                       else anchor_rec.ref_base)
        if anchor_state == STATE_CONF_ALT:
            stats["n_indel_absorbed_snv"] += 1
        absorbed.add(anchor)
        records.append(VcfRecord(anchor, anchor_rec.ref_base,
                                 anchor_base + inserted_seq, chosen.qual,
                                 format_genotype(1, ploidy), chosen.cov, order=2))
        stats["n_insertion_records"] += 1

    # ---- 3. 替换位点与低置信位点 ----
    for pos in positions:
        state = states[pos]
        rec = substitutions[pos]

        if state == STATE_CONF_REF:
            stats["n_conf_ref"] += 1
            if pos in absorbed or site_mode != "all":
                continue
            records.append(VcfRecord(pos, rec.ref_base, ".", rec.qual,
                                     format_genotype(0, ploidy), rec.cov, order=0))
        elif state == STATE_CONF_ALT:
            stats["n_conf_alt"] += 1
            if pos in absorbed:
                continue
            records.append(VcfRecord(pos, rec.ref_base, rec.base, rec.qual,
                                     format_genotype(1, ploidy), rec.cov, order=0))
        elif state == STATE_CONF_DEL:
            # 基因型已由左锚定的 deletion 记录统一表达。但 all 模式必须为段内位点
            # 占一行写 ./.，否则该样本的位点集合会比别人少几行，合并时这些位点会被
            # 当成「参考型」。
            if site_mode != "all" or pos in absorbed:
                continue
            if rec.ref_base not in VALID_BASES:
                continue
            records.append(VcfRecord(pos, rec.ref_base, ".", rec.qual,
                                     format_genotype(None, ploidy), rec.cov,
                                     order=0))
        else:
            stats["n_lowconf"] += 1
            if pos in absorbed:
                continue
            # 参考碱基非法的位点（如 rCRS 3107 的 N）无法写出合法 REF，跳过
            if rec.ref_base not in VALID_BASES:
                continue
            if lowconf_repr == "N":
                records.append(VcfRecord(pos, rec.ref_base, "N", rec.qual,
                                         format_genotype(1, ploidy), rec.cov,
                                         order=0))
            else:
                records.append(VcfRecord(pos, rec.ref_base, ".", rec.qual,
                                         format_genotype(None, ploidy), rec.cov,
                                         order=0))

    records.sort(key=lambda item: (item.pos, item.order, item.ref, item.alt))
    return records, stats


# --------------------------------------------------------------------------
# 输出
# --------------------------------------------------------------------------

def format_qual(value: float) -> str:
    """把 qual 格式化为 VCF QUAL 列；NaN 输出缺失符号 ``.``。"""
    if value != value:  # NaN 自身不等于自身
        return "."
    return f"{value:.2f}"


def write_vcf_text(records: Iterable[VcfRecord],
                   handle,
                   sample_id: str,
                   contig_name: str,
                   contig_length: int,
                   emit_dp: bool,
                   params_note: str) -> None:
    """把记录写为未压缩的 VCF 文本。"""
    format_key = "GT:DP" if emit_dp else "GT"
    handle.write("##fileformat=VCFv4.2\n")
    handle.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
    handle.write(f"##contig=<ID={contig_name},length={contig_length}>\n")
    handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    if emit_dp:
        handle.write('##FORMAT=<ID=DP,Number=1,Type=Integer,'
                     'Description="Read depth from schmutzi endocaller cov column">\n')
    handle.write("##source=schmutzi-log2vcf/1-1-log2vcf.py\n")
    handle.write(f"##schmutzi_log2vcf_params={params_note}\n")
    handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 f"{sample_id}\n")

    for rec in records:
        sample_field = (f"{rec.genotype}:{rec.depth}" if emit_dp else rec.genotype)
        handle.write(
            f"{contig_name}\t{rec.pos}\t.\t{rec.ref}\t{rec.alt}\t"
            f"{format_qual(rec.qual)}\tPASS\t.\t{format_key}\t{sample_field}\n"
        )


def compress_and_index(plain_vcf: Path, output_vcf: Path,
                       bgzip_bin: str, tabix_bin: str) -> None:
    """用 bgzip 压缩并用 tabix 建索引，产物原子性地落到 ``output_vcf``。"""
    for tool in (bgzip_bin, tabix_bin):
        if shutil.which(tool) is None and not Path(tool).is_file():
            raise Log2VcfError(f"依赖工具不可用: {tool}")

    tmp_gz = plain_vcf.with_suffix(plain_vcf.suffix + ".gz")
    with tmp_gz.open("wb") as gz_handle:
        completed = subprocess.run([bgzip_bin, "-c", str(plain_vcf)],
                                   stdout=gz_handle, stderr=subprocess.PIPE)
    if completed.returncode != 0:
        raise Log2VcfError(f"bgzip 压缩失败: {completed.stderr.decode(errors='replace')}")

    completed = subprocess.run([tabix_bin, "-f", "-p", "vcf", str(tmp_gz)],
                               stderr=subprocess.PIPE)
    if completed.returncode != 0:
        raise Log2VcfError(f"tabix 建索引失败: {completed.stderr.decode(errors='replace')}")

    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    os.replace(str(tmp_gz), str(output_vcf))
    os.replace(str(tmp_gz) + ".tbi", str(output_vcf) + ".tbi")
    plain_vcf.unlink(missing_ok=True)


def write_stats_tsv(stats: Dict[str, float], sample_id: str, stats_path: Path) -> None:
    """把统计计数写成 tidy long 表：sample_id / metric / value。"""
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    with stats_path.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tmetric\tvalue\n")
        for metric in sorted(stats):
            value = stats[metric]
            formatted = f"{value:.8f}" if isinstance(value, float) else str(value)
            handle.write(f"{sample_id}\t{metric}\t{formatted}\n")


# --------------------------------------------------------------------------
# 主流程
# --------------------------------------------------------------------------

def run(log_path: str,
        sample_id: str,
        output_vcf: str,
        stats_tsv: str,
        temp_dir: str,
        bgzip_bin: str,
        tabix_bin: str,
        min_qual: float = 20.0,
        min_cov: int = 1,
        ploidy: int = 2,
        emit_dp: bool = True,
        site_mode: str = "variant",
        lowconf_repr: str = "missing",
        contig_name: str = "chrM",
        contig_length: int = 16569,
        mask_region: str = "",
        insertion_policy: str = "skip") -> int:
    """把一个 schmutzi 日志转换为单样本 bgzip VCF，并写出转换统计。

    参数
    ----
    log_path:
        输入的 ``<sample>.endo.log``。
    sample_id:
        输出 VCF 中的样本名。
    output_vcf:
        输出的 ``.vcf.gz`` 路径，索引写到同名 ``.tbi``。
    stats_tsv:
        转换统计输出路径（tidy long）。
    temp_dir:
        中间未压缩 VCF 的存放目录。

    返回
    ----
    成功返回 0；预期错误以 :class:`Log2VcfError` 抛出。
    """
    if site_mode not in ("variant", "all"):
        raise Log2VcfError(f"site_mode 只能是 variant 或 all，收到: {site_mode}")
    if lowconf_repr not in ("missing", "N"):
        raise Log2VcfError(f"lowconf_repr 只能是 missing 或 N，收到: {lowconf_repr}")
    if insertion_policy not in ("skip", "best", "concat"):
        raise Log2VcfError(
            f"insertion_policy 只能是 skip/best/concat，收到: {insertion_policy}")
    if ploidy < 1:
        raise Log2VcfError(f"ploidy 必须为正整数，收到: {ploidy}")
    if not sample_id or any(char.isspace() for char in sample_id):
        raise Log2VcfError(f"样本名非法（不能为空或含空白）: {sample_id!r}")

    masked_positions = parse_mask_region(mask_region)
    substitutions, insertions = read_endo_log(log_path)
    log.info("样本 %s：解析到 %d 个替换位点、%d 个插入锚点",
             sample_id, len(substitutions), len(insertions))

    states = classify_sites(substitutions, min_qual, min_cov, masked_positions)
    records, stats = build_records(
        substitutions, insertions, states, min_qual, min_cov, masked_positions,
        site_mode, lowconf_repr, ploidy, insertion_policy,
    )
    stats["n_vcf_records"] = len(records)
    # 与 schmutzi endo.fa 的 No-N-ratio 同口径，可直接与 metadata 表里
    # 「覆盖度 / Schmutzi(No-N-ratio)」一列对照：
    #   分母为参考全长（而非合并后的位点数）；
    #   分子只计「因数据缺失而无法判定」的位点，不计 rCRS 3107 这类参考碱基
    #   本身非 ACGT、无法写出合法 REF 的位点——schmutzi 的 fasta 在这些位置
    #   照样给出碱基，把它们算作缺失会低估覆盖率。
    n_data_missing = stats["n_lowconf"] - stats["n_ref_ambiguous"]
    stats["no_n_ratio"] = 1.0 - n_data_missing / stats["n_sites_total"]
    log.info("样本 %s：生成 %d 条 VCF 记录（变异 %d、缺失 %d、插入 %d、低置信 %d）",
             sample_id, len(records), stats["n_conf_alt"],
             stats["n_deletion_records"], stats["n_insertion_records"],
             stats["n_lowconf"])

    params_note = (f"min_qual={min_qual},min_cov={min_cov},site_mode={site_mode},"
                   f"lowconf_repr={lowconf_repr},ploidy={ploidy},"
                   f"mask_region={mask_region or 'none'},"
                   f"insertion_policy={insertion_policy}")

    temp_path = Path(temp_dir)
    temp_path.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", suffix=".vcf", delete=False, dir=str(temp_path))
    plain_vcf = Path(handle.name)
    try:
        with handle:
            write_vcf_text(records, handle, sample_id, contig_name,
                           contig_length, emit_dp, params_note)
        compress_and_index(plain_vcf, Path(output_vcf), bgzip_bin, tabix_bin)
    except Exception:
        plain_vcf.unlink(missing_ok=True)
        raise

    write_stats_tsv(stats, sample_id, Path(stats_tsv))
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
    parser = argparse.ArgumentParser(
        description="将单个 schmutzi endocaller 日志转换为单样本 VCF。")
    parser.add_argument("--log-path", required=True, help="输入 .endo.log 路径")
    parser.add_argument("--sample-id", required=True, help="输出 VCF 的样本名")
    parser.add_argument("--output-vcf", required=True, help="输出 .vcf.gz 路径")
    parser.add_argument("--stats-tsv", required=True, help="转换统计 TSV 输出路径")
    parser.add_argument("--temp-dir", required=True, help="中间文件目录")
    parser.add_argument("--bgzip-bin", required=True, help="bgzip 可执行文件")
    parser.add_argument("--tabix-bin", required=True, help="tabix 可执行文件")
    parser.add_argument("--min-qual", type=float, default=20.0, help="qual 下限")
    parser.add_argument("--min-cov", type=int, default=1, help="cov 下限")
    parser.add_argument("--ploidy", type=int, default=2, help="输出基因型倍性")
    parser.add_argument("--emit-dp", type=str2bool, default=True,
                        help="是否输出 FORMAT/DP")
    parser.add_argument("--site-mode", default="variant", choices=("variant", "all"),
                        help="variant=仅变异与低置信位点；all=全部位点")
    parser.add_argument("--lowconf-repr", default="missing", choices=("missing", "N"),
                        help="低置信位点表示方式")
    parser.add_argument("--contig-name", default="chrM", help="染色体名")
    parser.add_argument("--contig-length", type=int, default=16569, help="染色体长度")
    parser.add_argument("--mask-region", default="",
                        help="强制低置信的区间，逗号分隔，可为空串")
    parser.add_argument("--insertion-policy", default="skip",
                        choices=("skip", "best", "concat"),
                        help="同一锚点多条插入候选时的处理策略")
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
            log_path=args.log_path,
            sample_id=args.sample_id,
            output_vcf=args.output_vcf,
            stats_tsv=args.stats_tsv,
            temp_dir=args.temp_dir,
            bgzip_bin=args.bgzip_bin,
            tabix_bin=args.tabix_bin,
            min_qual=args.min_qual,
            min_cov=args.min_cov,
            ploidy=args.ploidy,
            emit_dp=args.emit_dp,
            site_mode=args.site_mode,
            lowconf_repr=args.lowconf_repr,
            contig_name=args.contig_name,
            contig_length=args.contig_length,
            mask_region=args.mask_region,
            insertion_policy=args.insertion_policy,
        )
    except Log2VcfError as exc:
        log.error("%s", exc)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
