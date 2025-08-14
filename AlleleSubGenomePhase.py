#!/usr/bin/python
# -*-coding:utf8-*-

#Anthor: DongAoqian
#Email:dong_aoqian123@foxmail.com

import argparse

def process_cluster(line_num, line, rename_dict, expression_data):
    line = line.strip()
    if not line:
        return None, None
    
    columns = line.split('\t')
    new_columns = []
    so_genes = []  # 存储SO基因（格式：ID:TPM）
    ss_genes = []  # 存储SS基因（格式：ID:TPM）
    so_total = 0.0
    ss_total = 0.0
    cluster_total = 0.0

    for col in columns:
        if col == '.':
            new_col = col
        else:
            processed_ids = []
            current_so = []
            current_ss = []
            
            for old_id in col.split(','):
                new_id = rename_dict.get(old_id, old_id)
                processed_ids.append(new_id)
                
                # 提取基础ID（去掉后缀）
                base_id = new_id[:-3] if new_id.endswith(('.so', '.ss')) else new_id
                tpm = expression_data.get(base_id, 'NA')
                
                # 分类并记录表达量
                if new_id.endswith('.so'):
                    current_so.append(f"{base_id}:{tpm}")
                    if tpm != 'NA':
                        try:
                            tpm_val = float(tpm)
                            so_total += tpm_val
                            cluster_total += tpm_val
                        except ValueError:
                            pass
                elif new_id.endswith('.ss'):
                    current_ss.append(f"{base_id}:{tpm}")
                    if tpm != 'NA':
                        try:
                            tpm_val = float(tpm)
                            ss_total += tpm_val
                            cluster_total += tpm_val
                        except ValueError:
                            pass
            
            # 合并结果
            so_genes.extend(current_so)
            ss_genes.extend(current_ss)
            new_col = ','.join(processed_ids)
        
        new_columns.append(new_col)

    # 生成行名
    header = f"Cluster{line_num}_{len(so_genes)}_{len(ss_genes)}"
    new_columns.insert(0, header)
    
    # 格式化基因列表（处理空值）
    so_str = ','.join(so_genes) if so_genes else '.'
    ss_str = ','.join(ss_genes) if ss_genes else '.'

    # 计算 Bias
    bias_str = "NA"
    if cluster_total != 0:
        bias_value = (so_total - ss_total) / cluster_total
        bias_str = f"{bias_value:.2f}" # 格式化为两位小数
    else:
        bias_str = "NA"
        
    return (
        '\t'.join(new_columns) + '\n',  # 同源表输出行
        f"{header}\t{so_str}\t{ss_str}\t{so_total:.2f}\t{ss_total:.2f}\t{cluster_total:.2f}\t{bias_str}\n"  # 谱系文件行 (已添加Bias)
    )

def main():
    # 配置命令行参数
    parser = argparse.ArgumentParser(
        description="Gene cluster analysis with expression integration",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--homology", "-i", required=True,  
                        help="Input homology table file")
    parser.add_argument("--rename", "-r", required=True,
                        help="Gene ID rename mapping file")
    parser.add_argument("--expression", "-e", required=True,
                        help="Gene expression data file (TSV format)")
    parser.add_argument("--output_homology", "-oh", default="Renamed_HomologyTable.txt",
                        help="Output renamed homology table")
    parser.add_argument("--output_phase", "-op", default="Ancestry_gene_phase.txt",
                        help="Output ancestry gene phase file")
    
    args = parser.parse_args()

    # 加载重命名映射表
    rename_dict = {}
    with open(args.rename, "r") as f:
        for line in f:
            try:
                old_id, new_id = line.strip().split()
                rename_dict[old_id] = new_id
            except ValueError:
                continue

    # 加载表达量数据
    expression_data = {}
    with open(args.expression, "r") as f:
        headers = next(f)  # 跳过标题行
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 5:
                gene_id = parts[0]
                tpm = parts[4]
                expression_data[gene_id] = tpm

    # 处理数据
    with open(args.homology, "r") as infile, \
         open(args.output_homology, "w") as hom_out, \
         open(args.output_phase, "w") as phase_out:

        # 修改谱系文件的表头以包含 Bias 列
        phase_out.write("ClusterID\tSO_genes\tSS_genes\tSO_totalTPM\tSS_totalTPM\tCluster_totalTPM\tBias\n")
        
        for line_num, line in enumerate(infile, 1):
            hom_line, phase_line = process_cluster(
                line_num, line, rename_dict, expression_data
            )
            
            if hom_line and phase_line:
                hom_out.write(hom_line)
                phase_out.write(phase_line)

if __name__ == "__main__":
    main()
