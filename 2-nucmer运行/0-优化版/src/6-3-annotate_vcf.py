#!/usr/bin/env python3
import csv
import sys
from cyvcf2 import VCF, Writer

# 参数：
# 1. 注释CSV路径
# 2. 输入VCF路径
# 3. 输出VCF路径
if len(sys.argv) != 4:
    print(f"用法: {sys.argv[0]} <annotation_csv> <input_vcf> <output_vcf>")
    sys.exit(1)

csv_path = sys.argv[1]
vcf_in_path = sys.argv[2]
vcf_out_path = sys.argv[3]

# 1. 读取注释 CSV 到字典
ann = {}
with open(csv_path) as f:
    reader = csv.DictReader(f)
    for row in reader:
        key = (int(row['POS']), row['REF'], row['ALT'])
        ann[key] = {
            'Substitution': row['Substitution'],
            'Maplocus':     row['Maplocus'],
            'Category':     row['Category']
        }

# 2. 打开原始 VCF，向 header 添加 INFO 注释字段
vcf_in = VCF(vcf_in_path)
vcf_in.add_info_to_header({
    'ID': 'Substitution',
    'Description': 'Substitution type',
    'Type': 'String',
    'Number': 1
})
vcf_in.add_info_to_header({
    'ID': 'Maplocus',
    'Description': 'Map locus',
    'Type': 'String',
    'Number': 1
})
vcf_in.add_info_to_header({
    'ID': 'Category',
    'Description': 'Category',
    'Type': 'String',
    'Number': 1
})

# 3. 创建输出 VCF Writer
vcf_out = Writer(vcf_out_path, vcf_in)

# 4. 逐条遍历、注释并写入
for rec in vcf_in:
    alts = rec.ALT
    # 只有单等位且 ALT 不为 "." 时，才尝试从 ann 中取注释
    if len(alts) == 1 and alts[0] != '.':
        key = (rec.POS, rec.REF, alts[0])
        if key in ann:
            rec.INFO['Substitution'] = ann[key]['Substitution']
            rec.INFO['Maplocus']     = ann[key]['Maplocus']
            rec.INFO['Category']     = ann[key]['Category']
    # 始终写入，保留所有位点
    vcf_out.write_record(rec)

# 5. 关闭文件句柄
vcf_out.close()
vcf_in.close()
