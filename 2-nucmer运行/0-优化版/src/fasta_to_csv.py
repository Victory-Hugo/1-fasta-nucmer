#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import csv

# 输入 FASTA 文件路径
fasta_path = '/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-mtDNA/conf/chrM.fasta'
# 输出 CSV 文件路径
csv_path = '/mnt/f/OneDrive/文档（科研）/脚本/Download/1-fasta-nucmer/2-nucmer运行/1-mtDNA/conf/chrM.csv'

def fasta_to_csv(fasta_path, csv_path):
    """
    将 FASTA 文件转换为 CSV：
    - 第一列 pos：碱基在序列中的位置（从1开始）
    - 第二列 碱基：对应位置的碱基字符
    """
    pos = 0
    with open(fasta_path, 'r', encoding='utf-8') as fasta_file, \
         open(csv_path, 'w', encoding='utf-8', newline='') as csv_file:
        
        writer = csv.writer(csv_file)
        # 写入表头
        writer.writerow(['pos', 'base'])
        
        for line in fasta_file:
            line = line.strip()
            # 跳过注释行
            if not line or line.startswith('>'):
                continue
            # 逐碱基写入
            for base in line:
                pos += 1
                writer.writerow([pos, base])

if __name__ == '__main__':
    fasta_to_csv(fasta_path, csv_path)
    print(f'已生成 CSV 文件：{csv_path}')
