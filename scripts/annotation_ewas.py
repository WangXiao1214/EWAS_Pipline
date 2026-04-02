#!/usr/bin/env python3
"""
EWAS结果注释脚本
功能：根据P值和/或FDR阈值过滤EWAS结果，并添加探针注释信息

用法: python annotate_ewas.py <ewas_file> <annotation_file> <output_file> [options]
"""

import sys
import pandas as pd
import argparse

def parse_arguments():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(
        description='根据P值和/或FDR阈值过滤EWAS结果并添加注释',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 使用默认P值阈值(5e-8)过滤，FDR不做过滤
  python annotate_ewas.py ewas_results.txt annotation.txt output.txt
  
  # 指定P值阈值和FDR阈值
  python annotate_ewas.py ewas_results.txt annotation.txt output.txt -p 1e-6 -f 0.05
  
  # 只使用FDR过滤
  python annotate_ewas.py ewas_results.txt annotation.txt output.txt -f 0.01 -p 1
  
  # 指定自定义分隔符
  python annotate_ewas.py ewas_results.txt annotation.txt output.txt -p 5e-8 --sep ','
        """
    )
    
    parser.add_argument('ewas_file', help='EWAS结果文件路径')
    parser.add_argument('annotation_file', help='注释文件路径')
    parser.add_argument('output_file', help='输出文件路径')
    
    # 过滤参数
    parser.add_argument('-p', '--pvalue', type=float, default=5e-8,
                       help='P值阈值（默认：5e-8）')
    parser.add_argument('-f', '--fdr', type=float, default=1.0,
                       help='FDR阈值，设为1表示不进行FDR过滤（默认：1.0）')
    
    # 其他参数
    parser.add_argument('--sep', default='\t', 
                       help='文件分隔符（默认：制表符）')
    parser.add_argument('--p-col', default='P.value', 
                       help='P值列名（默认：P.value）')
    parser.add_argument('--fdr-col', default='FDR', 
                       help='FDR列名（默认：FDR）')
    parser.add_argument('--probe-col', default='CPG.Labels', 
                       help='探针名列名（默认：CPG.Labels）')
    
    return parser.parse_args()

def validate_input_files(ewas_file, annotation_file):
    """验证输入文件是否存在"""
    import os
    
    if not os.path.exists(ewas_file):
        print(f"错误：EWAS结果文件不存在：{ewas_file}")
        return False
    
    if not os.path.exists(annotation_file):
        print(f"错误：注释文件不存在：{annotation_file}")
        return False
    
    return True

def load_annotation(annotation_file, sep='\t'):
    """
    加载注释文件并创建探针到注释信息的映射
    注释文件格式：Probe, CHR, MAPINFO, gene, tx.id, feature
    """
    try:
        # 读取注释文件
        annotation_df = pd.read_csv(annotation_file, sep=sep)
        
        # 检查必要的列是否存在
        required_columns = ['Probe', 'CHR', 'MAPINFO', 'gene', 'tx.id', 'feature']
        missing_columns = [col for col in required_columns if col not in annotation_df.columns]
        
        if missing_columns:
            print(f"错误：注释文件中缺少必要的列：{missing_columns}")
            print(f"现有列：{list(annotation_df.columns)}")
            return None
        
        # 检查是否有重复探针
        duplicate_probes = annotation_df['Probe'].duplicated().sum()
        if duplicate_probes > 0:
            print(f"警告：注释文件中有 {duplicate_probes} 个重复探针，将使用第一个出现的注释")
            annotation_df = annotation_df.drop_duplicates(subset=['Probe'], keep='first')
        
        # 创建探针到注释信息的映射字典
        probe_annotation = {}
        for _, row in annotation_df.iterrows():
            probe_name = row['Probe']
            probe_annotation[probe_name] = {
                'CHR': row['CHR'],
                'MAPINFO': row['MAPINFO'],
                'gene': row['gene'],
                'tx.id': row['tx.id'],
                'feature': row['feature']
            }
        
        print(f"成功加载 {len(probe_annotation)} 个探针的注释信息")
        return probe_annotation
    
    except Exception as e:
        print(f"加载注释文件时出错：{e}")
        return None

def filter_and_annotate(ewas_file, probe_annotation, args):
    """
    过滤EWAS结果并添加注释
    """
    try:
        # 读取EWAS结果文件
        ewas_df = pd.read_csv(ewas_file, sep=args.sep)
        
        # 检查必要的列是否存在
        required_columns = [args.probe_col]
        if args.pvalue < 1:
            required_columns.append(args.p_col)
        if args.fdr < 1:
            required_columns.append(args.fdr_col)
        
        missing_columns = [col for col in required_columns if col not in ewas_df.columns]
        if missing_columns:
            print(f"错误：EWAS结果文件中缺少必要的列：{missing_columns}")
            print(f"现有列：{list(ewas_df.columns)}")
            return False
        
        # 记录过滤前的行数
        original_count = len(ewas_df)
        print(f"\n原始EWAS结果行数：{original_count}")
        
        # 应用过滤条件
        filtered_df = ewas_df.copy()
        filter_conditions = []
        
        # P值过滤
        if args.pvalue < 1:
            p_condition = filtered_df[args.p_col] <= args.pvalue
            filter_conditions.append(f"P值 <= {args.pvalue}")
            filtered_df = filtered_df[p_condition]
            print(f"P值过滤后行数：{len(filtered_df)}")
        
        # FDR过滤
        if args.fdr < 1:
            fdr_condition = filtered_df[args.fdr_col] <= args.fdr
            filter_conditions.append(f"FDR <= {args.fdr}")
            filtered_df = filtered_df[fdr_condition]
            print(f"FDR过滤后行数：{len(filtered_df)}")
        
        # 如果没有过滤条件，显示提示
        if not filter_conditions:
            print("注意：未应用任何过滤条件（P值和FDR阈值都设为不过滤）")
        
        filtered_count = len(filtered_df)
        if filtered_count == 0:
            print(f"警告：没有探针满足过滤条件")
            # 创建空的数据框但保留列结构
            filtered_df = pd.DataFrame(columns=ewas_df.columns)
        
        # 添加注释信息
        print("\n开始添加注释信息...")
        
        # 初始化注释列
        for col in ['CHR', 'MAPINFO', 'gene', 'tx.id', 'feature']:
            filtered_df[col] = None
        
        # 记录未找到注释的探针
        not_found_probes = []
        
        # 为每个探针添加注释
        for idx, row in filtered_df.iterrows():
            probe_name = row[args.probe_col]
            
            if probe_name in probe_annotation:
                annotation = probe_annotation[probe_name]
                filtered_df.at[idx, 'CHR'] = annotation['CHR']
                filtered_df.at[idx, 'MAPINFO'] = annotation['MAPINFO']
                filtered_df.at[idx, 'gene'] = annotation['gene']
                filtered_df.at[idx, 'tx.id'] = annotation['tx.id']
                filtered_df.at[idx, 'feature'] = annotation['feature']
            else:
                not_found_probes.append(probe_name)
        
        # 统计注释结果
        annotated_count = filtered_df['CHR'].notna().sum()
        print(f"成功注释的探针数：{annotated_count}")
        
        if not_found_probes:
            print(f"未找到注释的探针数：{len(not_found_probes)}")
            if len(not_found_probes) <= 10:
                print("未找到注释的探针：", not_found_probes)
            else:
                print("未找到注释的探针示例（前10个）：", not_found_probes[:10])
        
        # 保存结果
        filtered_df.to_csv(args.output_file, sep=args.sep, index=False)
        print(f"\n结果已保存到：{args.output_file}")
        
        return True
        
    except Exception as e:
        print(f"处理EWAS结果时出错：{e}")
        return False

def main():
    """主函数"""
    args = parse_arguments()
    
    # 打印参数信息
    print("=" * 60)
    print("EWAS注释脚本运行参数：")
    print(f"  EWAS文件：{args.ewas_file}")
    print(f"  注释文件：{args.annotation_file}")
    print(f"  输出文件：{args.output_file}")
    print(f"  P值阈值：{args.pvalue}" + (" (不过滤)" if args.pvalue >= 1 else ""))
    print(f"  FDR阈值：{args.fdr}" + (" (不过滤)" if args.fdr >= 1 else ""))
    print(f"  文件分隔符：'{args.sep}'")
    print("=" * 60)
    
    # 验证输入文件
    if not validate_input_files(args.ewas_file, args.annotation_file):
        sys.exit(1)
    
    # 加载注释文件
    probe_annotation = load_annotation(args.annotation_file, args.sep)
    if probe_annotation is None:
        sys.exit(1)
    
    # 过滤并注释EWAS结果
    success = filter_and_annotate(args.ewas_file, probe_annotation, args)
    
    if success:
        print("\n✓ 脚本执行完成！")
    else:
        print("\n✗ 脚本执行失败！")
        sys.exit(1)

if __name__ == "__main__":
    main()
