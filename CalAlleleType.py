#!/usr/bin/python
# -*-coding:utf8-*-

#Anthor: DongAoqian
#Email:dong_aoqian123@foxmail.com

import argparse
import numpy as np
import os
import logging
from collections import defaultdict
import itertools # 导入 itertools 模块用于生成组合

# 配置日志
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('allele_analysis.log'),
        logging.StreamHandler()
    ]
)
logger = logging.getLogger(__name__)

def parse_gene_expression_for_merge(gene_expr_str, cluster_id, rep_idx):
    """
    解析基因表达字符串，返回基因ID到TPM值的字典。
    处理'NA'值和无效数据，记录基因ID冲突。
    """
    gene_tpm_map = {}
    if gene_expr_str != '.':
        for gene_expr_item in gene_expr_str.split(','):
            if ':' in gene_expr_item:
                parts = gene_expr_item.split(':')
                gene_id = parts[0].strip()
                tpm_str = ':'.join(parts[1:]).strip()  # 处理可能包含冒号的值
                
                # 处理特殊值
                if tpm_str.upper() == 'NA':
                    tpm_val = 0.0
                else:
                    try:
                        tpm_val = float(tpm_str)
                    except ValueError:
                        logger.warning(f"Invalid TPM value '{tpm_str}' for gene {gene_id} in cluster {cluster_id}, rep {rep_idx+1}. Using 0.0.")
                        tpm_val = 0.0
                
                # 检查基因ID冲突
                if gene_id in gene_tpm_map:
                    logger.warning(f"Duplicate gene ID {gene_id} in cluster {cluster_id}, rep {rep_idx+1}. Overwriting previous value.")
                
                gene_tpm_map[gene_id] = tpm_val
    return gene_tpm_map

def merge_replicates_data(input_files):
    """
    读取并合并来自多个重复的基因表达数据，正确处理同一ClusterID多次出现的情况。
    返回一个字典，结构为:
    {
        ClusterID: {
            Rep_Index: {
                'total_tpm': float,
                'gene_tpm_map': {GeneID: TPM_value, ...}
            }
        }
    }
    """
    merged_data = defaultdict(lambda: defaultdict(dict))
    cluster_counts = defaultdict(lambda: defaultdict(int))  # 跟踪每个cluster在文件中的出现次数

    for rep_idx, filepath in enumerate(input_files):
        if not os.path.isfile(filepath):
            logger.error(f"Input file not found: {filepath}. Skipping this replicate.")
            continue

        logger.info(f"Processing replicate {rep_idx + 1}: {filepath}")
        with open(filepath, 'r') as infile:
            header = next(infile)  # Skip header
            for line_num, line in enumerate(infile, 2):  # 从第2行开始计数
                parts = line.strip().split('\t')
                if len(parts) < 6:
                    logger.warning(f"Skipping malformed line {line_num} in {filepath}: {line.strip()}")
                    continue

                cluster_id = parts[0]
                so_genes_str = parts[1]
                ss_genes_str = parts[2]
                
                # 记录cluster出现次数
                cluster_counts[cluster_id][rep_idx] += 1
                
                # 解析总TPM值，处理科学计数法和NA
                total_tpm_str = parts[5].strip()
                try:
                    if total_tpm_str.upper() == 'NA':
                        cluster_total_tpm = 0.0
                    else:
                        cluster_total_tpm = float(total_tpm_str)
                except ValueError:
                    logger.warning(f"Invalid Cluster_totalTPM value '{total_tpm_str}' for {cluster_id} in rep {rep_idx+1}, line {line_num}. Using 0.0.")
                    cluster_total_tpm = 0.0

                # 解析基因表达
                so_gene_map = parse_gene_expression_for_merge(so_genes_str, cluster_id, rep_idx)
                ss_gene_map = parse_gene_expression_for_merge(ss_genes_str, cluster_id, rep_idx)
                
                # 合并基因映射
                combined_gene_map = {**so_gene_map, **ss_gene_map}
                
                # 检查是否已存在该cluster在重复中的数据
                if rep_idx in merged_data[cluster_id]:
                    # 合并数据：总TPM相加，基因映射合并（后出现的覆盖先出现的）
                    existing = merged_data[cluster_id][rep_idx]
                    existing['total_tpm'] += cluster_total_tpm
                    
                    # 合并基因映射，记录冲突
                    for gene_id, tpm in combined_gene_map.items():
                        if gene_id in existing['gene_tpm_map']:
                            logger.info(f"Overwriting gene {gene_id} in cluster {cluster_id}, rep {rep_idx+1}")
                        existing['gene_tpm_map'][gene_id] = tpm
                else:
                    merged_data[cluster_id][rep_idx] = {
                        'total_tpm': cluster_total_tpm,
                        'gene_tpm_map': combined_gene_map
                    }
    
    # 记录重复cluster信息
    for cluster_id, rep_counts in cluster_counts.items():
        for rep_idx, count in rep_counts.items():
            if count > 1:
                logger.info(f"Cluster {cluster_id} appeared {count} times in replicate {rep_idx+1}")
    
    return merged_data

def calculate_pearson_correlation(gene_tpm_maps):
    """
    计算多个重复之间基因表达量的平均皮尔逊相关系数。
    排除恒定向量（标准差接近0的向量）。
    """
    if len(gene_tpm_maps) < 2:
        return None  # 至少需要两个重复才能计算相关性

    # 收集所有重复中出现过的所有基因
    all_genes = set()
    for rep_map in gene_tpm_maps:
        all_genes.update(rep_map.keys())
    
    if len(all_genes) < 2:
        return None  # 至少需要两个基因才能计算相关性
    
    # 为每个重复构建对齐的TPM向量
    aligned_vectors = []
    gene_list = sorted(all_genes)  # 固定基因顺序
    
    for rep_map in gene_tpm_maps:
        current_vector = [rep_map.get(gene, 0.0) for gene in gene_list]
        aligned_vectors.append(current_vector)
    
    # 过滤恒定向量（标准差接近0）
    valid_vectors = []
    for vec in aligned_vectors:
        # 使用极小阈值避免浮点误差
        if np.std(vec) > 1e-10:
            valid_vectors.append(vec)
    
    if len(valid_vectors) < 2:
        return None  # 不足以计算相关性
    
    try:
        # 计算相关系数矩阵
        np_arrays = [np.array(vec, dtype=float) for vec in valid_vectors]
        corr_matrix = np.corrcoef(np_arrays)
        
        # 提取非对角线的相关系数
        upper_triangle = np.triu_indices_from(corr_matrix, k=1)
        correlations = corr_matrix[upper_triangle]
        
        # 过滤NaN值
        valid_correlations = correlations[~np.isnan(correlations)]
        
        if len(valid_correlations) > 0:
            return np.mean(valid_correlations)
        else:
            return None
    except Exception as e:
        logger.error(f"Error calculating correlation: {e}")
        return None

def calculate_cv(values):
    """计算值的变异系数 (CV = std / mean)，处理边界情况"""
    valid_values = [v for v in values if v is not None and not np.isnan(v)]
    
    if len(valid_values) < 2:
        return np.inf  # 无值或值太少，CV无穷大
    
    mean_val = np.mean(valid_values)
    std_val = np.std(valid_values)
    
    if abs(mean_val) < 1e-10:  # 接近零
        return np.inf
    
    return std_val / mean_val

def calculate_expression_dominance(tpm_values):
    """计算表达优势指标，处理各种边界情况"""
    # 过滤无效值
    tpm_values = [v for v in tpm_values if v is not None and not np.isnan(v)]
    
    total_genes = len(tpm_values)
    
    # 处理total_genes=0的特殊情况
    if total_genes == 0:
        return {
            "total_genes": 0,
            "expressed_genes": 0,
            "expressed_ratio": 0.0,
            "total_tpm": 0.0,
            "n80": "NA",
            "p80": "NA",
            "n80_total_ratio": "NA",
            "cv": "NA",
            "dominance_type": "no_genes"
        }
    
    # 过滤零表达基因
    non_zero_tpm = [v for v in tpm_values if v > 1e-10]  # 使用极小阈值避免浮点误差
    expressed_genes = len(non_zero_tpm)
    total_tpm_sum = sum(non_zero_tpm)
    
    # 计算表达基因比例
    expressed_ratio = expressed_genes / total_genes if total_genes > 0 else 0.0
    
    # 处理无表达情况
    if expressed_genes == 0 or total_tpm_sum < 1e-10:
        return {
            "total_genes": total_genes,
            "expressed_genes": 0,
            "expressed_ratio": round(expressed_ratio, 6),
            "total_tpm": 0.0,
            "n80": "NA",
            "p80": "NA",
            "n80_total_ratio": "NA",
            "cv": "NA",
            "dominance_type": "no_expression"
        }
    
    # 计算每个基因的表达比例
    proportions = [tpm / total_tpm_sum for tpm in non_zero_tpm]
    sorted_props = sorted(proportions, reverse=True)
    
    # 计算累积达到80%所需的基因数 (N80)
    cumulative = 0.0
    n80 = 0
    for prop in sorted_props:
        cumulative += prop
        n80 += 1
        if cumulative >= 0.8:
            break
    
    # N80占总表达基因数的比例 (P80)
    p80 = n80 / expressed_genes
    
    # N80占总基因数的比例
    n80_total_ratio = n80 / total_genes
    
    # 计算主导基因的变异系数 (CV)
    dominant_genes = sorted_props[:n80]
    if len(dominant_genes) > 1:
        mean_val = np.mean(dominant_genes)
        std_val = np.std(dominant_genes)
        cv = std_val / mean_val if mean_val > 1e-10 else 0.0
    else:
        cv = 0.0  # 只有一个主导基因时CV为0
    
    # ---- START OF MODIFICATIONS ----
    # 确定优势类型
    if n80 == 1:
        dominance_type = "single_dominant"
    elif p80 <= 0.4 and cv < 0.3:
        dominance_type = "few_balanced"
    elif p80 <= 0.4 and cv >= 0.3:
        dominance_type = "few_unbalanced"  # MODIFIED: 'few_variable' 更名为 'few_unbalanced'
    else:  # NEW LOGIC: 此处处理 p80 > 0.4 的情况，并根据CV进一步细分
        if cv < 0.3:
            dominance_type = "many_balanced"
        else: # cv >= 0.3
            dominance_type = "many_unbalanced"
    # ---- END OF MODIFICATIONS ----
    
    return {
        "total_genes": total_genes,
        "expressed_genes": expressed_genes,
        "expressed_ratio": round(expressed_ratio, 6),
        "total_tpm": round(total_tpm_sum, 6),  # 保留6位小数确保精度
        "n80": n80,
        "p80": round(p80, 6),
        "n80_total_ratio": round(n80_total_ratio, 6),
        "cv": round(cv, 6),
        "dominance_type": dominance_type
    }

def main():
    parser = argparse.ArgumentParser(
        description='Advanced allele expression dominance analysis with replicate merging and filtering. This version can find a subset of replicates that meet correlation and CV criteria.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument('-i', '--inputs', required=True, nargs='+', 
                        help='Input file paths for all replicates (e.g., rep1.txt rep2.txt rep3.txt)')
    parser.add_argument('-o', '--output', required=True, 
                        help='Output file path for analysis results')
    parser.add_argument('--min_avg_total_tpm', type=float, default=10.0,
                        help='Minimum average Cluster_totalTPM for initial filtering across all provided replicates.')
    parser.add_argument('--min_cor', type=float, default=0.8,
                        help='Minimum Pearson correlation coefficient required for a replicate subset.')
    parser.add_argument('--max_cv', type=float, default=0.2,
                        help='Maximum CV for total TPM within a replicate subset.')
    parser.add_argument('--min_replicates_for_analysis', type=int, default=2,
                        help='Minimum number of replicates required in a valid subset for analysis.')
    parser.add_argument('--log_level', default='INFO', choices=['DEBUG', 'INFO', 'WARNING', 'ERROR'],
                        help='Set the logging level')
    
    args = parser.parse_args()
    
    # 设置日志级别
    logger.setLevel(args.log_level)
    
    # 确保所有输入文件存在
    missing_files = [f for f in args.inputs if not os.path.isfile(f)]
    if missing_files:
        logger.error(f"Missing input files: {', '.join(missing_files)}")
        exit(1)

    # 1. 合并重复数据
    logger.info("Step 1: Merging replicate data...")
    merged_replicates_data = merge_replicates_data(args.inputs)
    logger.info(f"Merging complete. Processed {len(merged_replicates_data)} clusters.")
    
    if not merged_replicates_data:
        logger.error("No data found in input files. Exiting.")
        exit(1)

    final_results = {}
    skipped_low_tpm = 0
    skipped_insufficient_replicates = 0 # 新增：跳过因重复数不足而无法分析的簇
    skipped_no_valid_subset = 0     # 新增：跳过因无有效子集通过相关性/CV过滤的簇
    processed_count = 0

    for cluster_id, rep_data in merged_replicates_data.items():
        # 获取当前簇可用的所有重复索引
        available_rep_indices = sorted(rep_data.keys()) 

        # 检查是否该簇在所有预期重复中都有数据（排除输入文件本身就缺失的情况）
        # 如果某个文件完全没有该cluster_id的数据，那么rep_data中就不会有那个rep_idx
        # 这里确保我们只考虑那些实际读取到数据的重复
        if len(available_rep_indices) != len(args.inputs):
                 logger.warning(f"Cluster {cluster_id}: Data not found for all expected replicates. Found {len(available_rep_indices)} out of {len(args.inputs)}. Proceeding with available.")
        
        # 确保有足够的重复来尝试形成一个子集
        if len(available_rep_indices) < args.min_replicates_for_analysis:
            logger.warning(f"Skipping cluster {cluster_id}: Only {len(available_rep_indices)} replicate(s) available, which is less than --min_replicates_for_analysis ({args.min_replicates_for_analysis}).")
            skipped_insufficient_replicates += 1
            continue

        # 计算所有可用重复的平均总TPM，用于初步过滤
        all_available_total_tpms = [rep_data[i]['total_tpm'] for i in available_rep_indices]
        avg_overall_total_tpm = np.mean(all_available_total_tpms)

        # 过滤步骤1: 平均 totalTPM (基于所有可用的重复)
        if avg_overall_total_tpm < args.min_avg_total_tpm:
            skipped_low_tpm += 1
            continue
        
        best_subset_indices = []
        best_subset_cor = -2.0 # 初始值低于任何可能的相关性
        best_subset_cv = np.inf # 初始值高于任何可能的CV
        
        # 遍历所有可能的重复子集，从最大子集开始向下寻找
        # 确保子集大小至少为 args.min_replicates_for_analysis
        for k in range(len(available_rep_indices), args.min_replicates_for_analysis - 1, -1):
            # itertools.combinations 生成所有大小为 k 的子集组合
            for subset_indices_tuple in itertools.combinations(available_rep_indices, k):
                current_subset_indices = list(subset_indices_tuple)
                
                # 提取当前子集的数据
                subset_gene_tpm_maps = [rep_data[idx]['gene_tpm_map'] for idx in current_subset_indices]
                subset_total_tpms = [rep_data[idx]['total_tpm'] for idx in current_subset_indices]

                # 计算当前子集的相关性和总TPM的CV
                current_subset_cor = calculate_pearson_correlation(subset_gene_tpm_maps)
                current_subset_cv = calculate_cv(subset_total_tpms)

                # 检查当前子集是否通过过滤条件：相关性和CV都满足
                if current_subset_cor is not None and \
                   current_subset_cor >= args.min_cor and \
                   (current_subset_cv <= args.max_cv and current_subset_cv != np.inf):
                    
                    # 如果找到一个有效的子集
                    # 优先选择更大的子集；如果大小相同，选择相关性更好的子集
                    # 或者简单地选择第一个满足条件的最大的子集
                    if not best_subset_indices or \
                       k > len(best_subset_indices) or \
                       (k == len(best_subset_indices) and current_subset_cor > best_subset_cor):
                        best_subset_indices = current_subset_indices
                        best_subset_cor = current_subset_cor
                        best_subset_cv = current_subset_cv
            
            # 优化：如果已经找到了一个最佳子集（即当前 k 找到了一个），则无需检查更小的子集
            # 因为我们从大到小遍历 k，第一个找到的符合条件的子集就是最大且符合条件的子集
            if best_subset_indices:
                break 

        # 如果没有找到任何满足条件的子集，则跳过该簇
        if not best_subset_indices:
            skipped_no_valid_subset += 1
            continue
        
        # 如果找到了最佳子集，则只使用该子集的数据进行后续分析
        logger.info(f"Cluster {cluster_id} passed filters using {len(best_subset_indices)} replicates: {best_subset_indices}. Cor: {best_subset_cor:.4f}, CV: {best_subset_cv:.4f}.")
        
        # 从原始 rep_data 中提取选定子集的数据
        selected_rep_data = {idx: rep_data[idx] for idx in best_subset_indices}
        
        # 重新计算选定子集的平均总TPM（用于输出）
        selected_total_tpms = [selected_rep_data[i]['total_tpm'] for i in best_subset_indices]
        avg_selected_total_tpm = np.mean(selected_total_tpms)
        
        # 收集选定子集中所有基因的平均TPM
        all_genes_in_subset = set()
        for idx in best_subset_indices:
            all_genes_in_subset.update(selected_rep_data[idx]['gene_tpm_map'].keys())
        
        averaged_tpm_values = []
        for gene_id in sorted(all_genes_in_subset):
            gene_tpms = [selected_rep_data[i]['gene_tpm_map'].get(gene_id, 0.0) for i in best_subset_indices]
            avg_tpm = np.mean(gene_tpms)
            averaged_tpm_values.append(avg_tpm)
        
        # 计算表达优势
        dominance_result = calculate_expression_dominance(averaged_tpm_values)
        
        # 添加额外指标
        dominance_result['ClusterCor'] = round(best_subset_cor, 6)
        dominance_result['ClusterTotalTPMCV'] = round(best_subset_cv, 6) if best_subset_cv != np.inf else 'NA'
        dominance_result['AvgClusterTotalTPM'] = round(avg_selected_total_tpm, 6)
        dominance_result['NumReplicatesUsed'] = len(best_subset_indices) # 新增输出列，记录使用的重复数
        
        final_results[cluster_id] = dominance_result
        processed_count += 1
    
    # 输出统计信息
    logger.info(f"Analysis summary:")
    logger.info(f"  Total clusters processed: {len(merged_replicates_data)}")
    logger.info(f"  Clusters skipped due to low overall TPM: {skipped_low_tpm}")
    logger.info(f"  Clusters skipped due to insufficient replicates for analysis: {skipped_insufficient_replicates}")
    logger.info(f"  Clusters skipped because no valid subset passed correlation/CV filters: {skipped_no_valid_subset}")
    logger.info(f"  Clusters successfully analyzed: {processed_count}")
    
    # 写入结果
    logger.info(f"Step 2: Writing results to {args.output}")
    with open(args.output, 'w') as outfile:
        # 更新标题行，新增 NumReplicatesUsed 列
        outfile.write("ClusterID\tTotalGenes\tExpressedGenes\tExpressedRatio\tN80\tP80\tN80TotalRatio\tCV\tDominanceType\tClusterCor\tClusterTotalTPMCV\tAvgClusterTotalTPM\tNumReplicatesUsed\n")
        
        for cluster_id in sorted(final_results.keys()):
            result = final_results[cluster_id]
            # 格式化输出，确保数值精度
            outfile.write(
                f"{cluster_id}\t"
                f"{result['total_genes']}\t"
                f"{result['expressed_genes']}\t"
                f"{result['expressed_ratio']}\t"
                f"{result['n80']}\t"
                f"{result['p80']}\t"
                f"{result['n80_total_ratio']}\t"
                f"{result['cv']}\t"
                f"{result['dominance_type']}\t"
                f"{result['ClusterCor']}\t"
                f"{result['ClusterTotalTPMCV']}\t"
                f"{result['AvgClusterTotalTPM']:.6f}\t"
                f"{result['NumReplicatesUsed']}\n" # 输出使用的重复数
            )
    
    logger.info("Analysis complete.")

if __name__ == "__main__":
    main()
