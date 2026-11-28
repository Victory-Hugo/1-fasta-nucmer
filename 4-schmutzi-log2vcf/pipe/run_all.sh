#!/usr/bin/env bash
# 串联三个步骤：log 转 VCF -> 分层合并 -> 后处理与质控
# 用法：bash pipe/run_all.sh [起始步骤编号]
#   bash pipe/run_all.sh      # 从步骤 1 开始跑完整流程
#   bash pipe/run_all.sh 2    # 跳过步骤 1，从合并开始（步骤 1 已完成时可用）
# 步骤 1 自带断点续跑，中断后重跑会自动跳过 log/success.log 中已完成的样本
set -euo pipefail

PIPE_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
START_STEP="${1:-1}"

if [[ ! "$START_STEP" =~ ^[123]$ ]]; then
    echo "[ERROR] 起始步骤编号只能是 1、2 或 3，收到: $START_STEP" >&2
    exit 1
fi

if [[ "$START_STEP" -le 1 ]]; then
    echo "===== 步骤 1: log2vcf ====="
    bash "$PIPE_DIR/1-log2vcf.sh"
fi

if [[ "$START_STEP" -le 2 ]]; then
    echo "===== 步骤 2: merge_vcf ====="
    bash "$PIPE_DIR/2-merge_vcf.sh"
fi

if [[ "$START_STEP" -le 3 ]]; then
    echo "===== 步骤 3: postprocess ====="
    bash "$PIPE_DIR/3-postprocess.sh"
fi

echo "[OK] 全部步骤完成。"
