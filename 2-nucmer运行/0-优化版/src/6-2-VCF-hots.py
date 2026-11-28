#!/usr/bin/env python3
from cyvcf2 import VCF, Writer

vcf_in = VCF("/home/luolintao/0_现代DNA处理流程/output/Archive/merged_clean.vcf.gz")
vcf_out = Writer("/home/luolintao/0_现代DNA处理流程/output/Archive/merged_clean_remmove_hots.vcf.gz", vcf_in)

def is_insertion(record):
    return record.REF != "." and any(len(alt) > len(record.REF) for alt in record.ALT if alt != ".")

def is_deletion(record):
    return record.REF != "." and any(len(alt) < len(record.REF) for alt in record.ALT if alt != ".")

def is_indel(record):
    return is_insertion(record) or is_deletion(record)

def should_filter(rec):
    pos = rec.POS
    ref = rec.REF
    alts = rec.ALT

    # Rule 1: POS 300–315 插入 & 含 A 或 C
    if 300 <= pos <= 315 and is_insertion(rec):
        if any('A' in alt or 'C' in alt for alt in alts):
            return True

    # Rule 2: POS 510–530 Indel & 含 A 或 C
    if 510 <= pos <= 530 and is_indel(rec):
        if any('A' in alt or 'C' in alt for alt in alts):
            return True

    # Rule 3: POS 16180–16183, A→C SNP
    if 16180 <= pos <= 16183 and ref == "A":
        if any(alt == "C" for alt in alts):
            return True

    # Rule 4: POS 16190–16195 插入 & 含 C
    if 16190 <= pos <= 16195 and is_insertion(rec):
        if any('C' in alt for alt in alts):
            return True

    # Rule 5: POS == 16519, ALT 或 REF 包含 T 或 C
    if pos == 16519:
        if 'T' in ref or 'C' in ref:
            return True
        if any('T' in alt or 'C' in alt for alt in alts):
            return True

    # Rule 6: 任意位置，只要插入长度 > 3bp，就删除
    if is_insertion(rec):
        if any((len(alt) - len(ref)) > 3 for alt in alts if alt != "."):
            return True

    # Rule 7: POS == 3107，统一删除这个位点
    if pos == 3107:
        return True

    return False

# 主循环
for rec in vcf_in:
    if not should_filter(rec):
        vcf_out.write_record(rec)

vcf_out.close()
vcf_in.close()
