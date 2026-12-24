#!/usr/bin/env python3
import pandas as pd
import argparse
import os

# ----------------------
# 参数解析
# ----------------------
parser = argparse.ArgumentParser(description="筛选 windowed FST 前5% 行（基于 WEIGHTED_FST）并生成分析 log")
parser.add_argument("-i", "--input", required=True, help="输入 windowed.weir.fst 文件")
parser.add_argument("-o", "--output", default="top5_percent_weighted_fst.txt", help="输出筛选结果文件")
parser.add_argument("-l", "--log", default="analysis.log", help="输出分析 log 文件")
args = parser.parse_args()

# ----------------------
# 读取文件
# ----------------------
df = pd.read_csv(args.input, sep="\t")

# ----------------------
# 计算前5%阈值
# ----------------------
fst_threshold = df['WEIGHTED_FST'].quantile(0.95)

# 筛选前5%
df_top5 = df[df['WEIGHTED_FST'] >= fst_threshold].copy()

# ----------------------
# 输出结果
# ----------------------
df_top5.to_csv(args.output, sep="\t", index=False)

# ----------------------
# 生成 log
# ----------------------
with open(args.log, "w") as logf:
    logf.write(f"Input file: {args.input}\n")
    logf.write(f"Total rows: {len(df)}\n")
    logf.write(f"WEIGHTED_FST 95% percentile threshold: {fst_threshold:.6f}\n")
    logf.write(f"Rows in top 5%: {len(df_top5)}\n")
    logf.write(f"Output file: {args.output}\n")

print(f"完成！筛选前5%的行已输出到 {args.output}，分析 log 已生成 {args.log}")
