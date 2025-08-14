#!/usr/bin/python
# -*-coding:utf8-*-

#Anthor: DongAoqian
#Email:dong_aoqian123@foxmail.com

import argparse
from collections import defaultdict

parser = argparse.ArgumentParser(description="从GWAS结果中提取显著性区间,并输出区间内最显著的SNP/Kmer")

parser.add_argument("-f", "--gwas_result", required=True, help="四列:SNP Chr pos pvalue ")
parser.add_argument("-r", "--region", default="50000", help="连锁区间，默认50000")
parser.add_argument("-p", "--pvalue", default="1e-7", help="显著性阈值，默认1e-7")

args = parser.parse_args()

# 筛选P值小于该值的SNP
thr_val = eval(args.pvalue)

pos_dic = defaultdict(list)
snp_info = defaultdict(list)  # 保存每个染色体对应的 SNP 信息

# 合并区间的阈值
merge_distance = int(args.region)

# 读取SNP数据
with open(args.gwas_result) as result:
    for line in result:
        line = line.strip().split("\t")
        if float(line[3]) < thr_val:
            # 保存 SNP 信息到 snp_info，键是染色体
            snp_info[line[1]].append((line[0], int(line[2]), float(line[3])))  # (SNP 名称, 位置, p-value)
            # 将 SNP 位置添加到字典中
            pos_dic[line[1]].append(int(line[2]))

merged_intervals = {}

for chromosome, positions in pos_dic.items():
    # 对SNP位置进行排序
    positions.sort()

    # 存储当前染色体的合并区间
    merged_intervals[chromosome] = []

    # 初始化第一个区间
    start = positions[0]
    end = positions[0]
    snp_count = 1  # 初始区间的SNP个数
    region_snps = [(snp, pos, pval) for snp, pos, pval in snp_info[chromosome] if pos == start]

    # 遍历排序后的SNP位置
    for i in range(1, len(positions)):
        # 如果当前SNP和上一个SNP之间的距离小于设定的阈值，则合并为一个区间
        if positions[i] - end <= merge_distance:
            end = positions[i]  # 更新区间的结束位置
            snp_count += 1  # 该区间内增加一个SNP
            region_snps.extend([(snp, pos, pval) for snp, pos, pval in snp_info[chromosome] if pos == positions[i]])
        else:
            # 找到该区间内最小 p-value 的 SNP
            min_snp = min(region_snps, key=lambda x: x[2])  # 根据 p-value 排序
            merged_intervals[chromosome].append((start, end, snp_count, min_snp))
            # 开始新的区间
            start = positions[i]
            end = positions[i]
            snp_count = 1  # 重新计数，新的区间开始
            region_snps = [(snp, pos, pval) for snp, pos, pval in snp_info[chromosome] if pos == positions[i]]

    # 处理最后一个区间
    min_snp = min(region_snps, key=lambda x: x[2])
    merged_intervals[chromosome].append((start, end, snp_count, min_snp))

num = 1

# 输出为BED格式，增加显著性 SNP 名称、p-value 以及其坐标
for chromosome, intervals in merged_intervals.items():
    for start, end, count, min_snp in intervals:
        snp_name, snp_pos, min_pval = min_snp
        print(
            f"{chromosome}\t{start}\t{end}\t{chromosome}Region{num}\t{thr_val}\t{count}\t{snp_name}\t{min_pval}\t{snp_pos}"
        )
        num += 1
    num = 1

