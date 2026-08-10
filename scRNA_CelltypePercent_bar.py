#!/usr/bin/env python3
"""
Cell Type Barplot Tool
用于绘制细胞类型在各样本中占比的柱状图，支持多组比较

输入格式: CSV文件，行名=细胞类型，列=样本
示例（第一列没有列名）:
    ,Con_HUA1,Con_HUA2,Con_HUA3,Con_Veh1,Con_Veh2,Treat1_1,Treat1_2
    Blymph,0.00574,0.00553,0.00696,0.00385,0.00286,0.00812,0.00789
    CD_IC,0.01286,0.03767,0.02855,0.05890,0.06104,0.04523,0.05234

Usage:
    # 多组比较
    python celltype_barplot.py -i data.csv -o output.png -c group \\
        --group "Control:Con_HUA1,Con_HUA2,Con_HUA3;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2" \\
        --compare Control Veh Treat  # 比较所有组
        --compare Control Veh Control Treat  # 只比较 Control vs Veh 和 Control vs Treat
        --vs_control Control  # 所有组都与Control比较
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_ind, mannwhitneyu, f_oneway, kruskal
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from itertools import combinations
import argparse
import sys
import warnings
warnings.filterwarnings('ignore')


def perform_stat_test(data1, data2, method='ttest'):
    """执行两组之间的统计检验"""
    # 去除NaN
    data1 = data1[~pd.isna(data1)]
    data2 = data2[~pd.isna(data2)]
    
    if len(data1) < 2 or len(data2) < 2:
        return 1.0
    
    try:
        if method == 'ttest':
            _, p_val = ttest_ind(data1, data2)
        elif method == 'mannwhitney':
            _, p_val = mannwhitneyu(data1, data2, alternative='two-sided')
        else:
            _, p_val = ttest_ind(data1, data2)
        return p_val
    except:
        return 1.0


def perform_anova(all_groups_data, method='anova'):
    """执行多组ANOVA或Kruskal-Wallis检验"""
    # 过滤掉空组
    groups_data = [data for data in all_groups_data if len(data) >= 2]
    
    if len(groups_data) < 2:
        return 1.0
    
    try:
        if method == 'anova':
            _, p_val = f_oneway(*groups_data)
        elif method == 'kruskal':
            _, p_val = kruskal(*groups_data)
        else:
            _, p_val = f_oneway(*groups_data)
        return p_val
    except:
        return 1.0


def get_p_value_symbol(p_val):
    """获取显著性标记"""
    if pd.isna(p_val) or p_val >= 0.05:
        return 'ns'
    elif p_val < 0.001:
        return '***'
    elif p_val < 0.01:
        return '**'
    else:
        return '*'


def parse_group_mapping(group_str):
    """解析分组映射，支持多种格式"""
    groups = {}
    
    # 尝试多种分隔符
    if ';' in group_str:
        items = group_str.split(';')
    elif ',' in group_str and ':' in group_str:
        # 可能用逗号分隔不同组
        items = group_str.split(',')
    else:
        items = group_str.split()
    
    for item in items:
        item = item.strip()
        if ':' in item:
            group_name, samples = item.split(':', 1)
            sample_list = [s.strip() for s in samples.split(',')]
            groups[group_name] = sample_list
    
    return groups


def plot_celltype_barplot(df, args):
    """
    绘制细胞类型占比柱状图
    
    Parameters:
    -----------
    df : DataFrame
        行名=细胞类型，列=样本
    args : argparse.Namespace
        命令行参数
    """
    
    # 设置样式
    if args.style:
        plt.style.use(args.style)
    
    # 获取细胞类型（行名）和样本（列名）
    cell_types = df.index.tolist()
    samples = df.columns.tolist()
    
    print(f"Cell types ({len(cell_types)}): {cell_types}")
    print(f"Samples ({len(samples)}): {samples}")
    
    # 解析分组信息
    if args.group:
        group_mapping = parse_group_mapping(args.group)
        print(f"Group mapping: {group_mapping}")
    else:
        # 自动从样本名提取分组（假设格式为 Group_SampleID）
        group_mapping = {}
        for col in samples:
            parts = col.split('_')
            if len(parts) >= 2:
                group = parts[0]
                if group not in group_mapping:
                    group_mapping[group] = []
                group_mapping[group].append(col)
            else:
                group_mapping[col] = [col]
        print(f"Auto-detected groups: {group_mapping}")
    
    # 准备数据：转换为长格式
    data_list = []
    for celltype in cell_types:
        for sample in samples:
            prop = df.loc[celltype, sample]
            if not pd.isna(prop):
                # 找到该样本属于哪个分组
                group = None
                for g, sample_list in group_mapping.items():
                    if sample in sample_list:
                        group = g
                        break
                if group is None:
                    group = 'Unknown'
                data_list.append({
                    'CellType': celltype,
                    'Sample': sample,
                    'Group': group,
                    'Proportion': prop * 100  # 转换为百分比
                })
    
    plot_df = pd.DataFrame(data_list)
    
    # 获取所有分组
    groups = plot_df['Group'].unique()
    print(f"Groups ({len(groups)}): {groups}")
    
    # 设置颜色
    if args.palette:
        palette = {}
        for item in args.palette:
            if ':' in item:
                key, val = item.split(':', 1)
                palette[key] = val
    else:
        if args.color_by == 'group':
            n_colors = len(groups)
            colors = sns.color_palette(args.colormap, n_colors)
            palette = {group: colors[i] for i, group in enumerate(groups)}
        else:
            n_colors = len(cell_types)
            colors = sns.color_palette(args.colormap, n_colors)
            palette = {celltype: colors[i] for i, celltype in enumerate(cell_types)}
    
    # 创建图形
    fig, ax = plt.subplots(figsize=(args.figsize[0], args.figsize[1]))
    
    # 计算每个细胞类型在各分组中的统计量
    grouped_stats = plot_df.groupby(['CellType', 'Group'])['Proportion'].agg([
        'mean', 'std', 'count'
    ]).reset_index()
    # 计算SEM
    grouped_stats['sem'] = grouped_stats.apply(
        lambda row: row['std'] / np.sqrt(row['count']) if row['count'] > 1 else 0, 
        axis=1
    )
    
    # 绘图
    if args.color_by == 'group':
        # 按分组着色：每个细胞类型内，不同分组并列
        bar_width = 0.8 / len(groups)
        
        for i, celltype in enumerate(cell_types):
            x_base = i
            cell_data = grouped_stats[grouped_stats['CellType'] == celltype]
            
            for j, group in enumerate(groups):
                group_data = cell_data[cell_data['Group'] == group]
                if not group_data.empty:
                    x_pos = x_base + (j - (len(groups)-1)/2) * bar_width
                    mean_val = group_data['mean'].values[0]
                    sem_val = group_data['sem'].values[0]
                    count = group_data['count'].values[0]
                    
                    # 绘制柱子
                    bar = ax.bar(x_pos, mean_val, width=bar_width * 1,
                                color=palette[group],
                                edgecolor='black', linewidth=0.5,
                                label=group if i == 0 else "")
                    
                    # 添加误差棒
                    if args.errorbar and sem_val > 0 and count > 1:
                        ax.errorbar(x_pos, mean_val, yerr=sem_val,
                                  fmt='none', ecolor='black', capsize=3, capthick=1)
                    
                    # 显示数值
                    if args.show_values:
                        y_pos = mean_val + sem_val + args.value_offset
                        ax.text(x_pos, y_pos, f'{mean_val:.1f}%',
                               ha='center', va='bottom', fontsize=args.value_fontsize,
                               rotation=args.value_rotation)
        
        # 设置X轴标签
        ax.set_xticks(range(len(cell_types)))
        ax.set_xticklabels(cell_types, rotation=args.xlabel_rotation, ha='right')
        ax.legend(title='Group', bbox_to_anchor=(1.05, 1), loc='upper left')
    
    else:  # color_by == 'celltype'
        # 按细胞类型着色：每个分组内，不同细胞类型并列
        bar_width = 0.8 / len(cell_types)
        
        for i, group in enumerate(groups):
            x_base = i
            group_data = grouped_stats[grouped_stats['Group'] == group]
            
            for j, celltype in enumerate(cell_types):
                cell_data = group_data[group_data['CellType'] == celltype]
                if not cell_data.empty:
                    x_pos = x_base + (j - (len(cell_types)-1)/2) * bar_width
                    mean_val = cell_data['mean'].values[0]
                    sem_val = cell_data['sem'].values[0]
                    count = cell_data['count'].values[0]
                    
                    bar = ax.bar(x_pos, mean_val, width=bar_width * 0.85,
                                color=palette[celltype],
                                edgecolor='black', linewidth=0.5,
                                label=celltype if i == 0 else "")
                    
                    if args.errorbar and sem_val > 0 and count > 1:
                        ax.errorbar(x_pos, mean_val, yerr=sem_val,
                                  fmt='none', ecolor='black', capsize=3, capthick=1)
                    
                    if args.show_values:
                        y_pos = mean_val + sem_val + args.value_offset
                        ax.text(x_pos, y_pos, f'{mean_val:.1f}%',
                               ha='center', va='bottom', fontsize=args.value_fontsize,
                               rotation=args.value_rotation)
        
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(groups, rotation=args.xlabel_rotation, ha='right')
        ax.legend(title='Cell Type', bbox_to_anchor=(1.05, 1), loc='upper left')
    
    # ============ 统计检验（支持多组） ============
    if args.show_stats and (args.compare or args.vs_control or args.anova_all):
        
        # 确定要比较的分组对
        compare_pairs = []
        
        # 1. 如果指定了 vs_control，生成所有组 vs 对照组的配对
        if args.vs_control:
            control = args.vs_control
            if control in groups:
                for group in groups:
                    if group != control:
                        compare_pairs.append((control, group))
                print(f"Comparing all groups vs {control}: {compare_pairs}")
        
        # 2. 如果指定了 compare，添加指定的配对
        if args.compare:
            # 如果只有两个参数，说明是比较这两个组
            if len(args.compare) == 2:
                compare_pairs.append((args.compare[0], args.compare[1]))
            # 如果参数多于2个，两两配对
            elif len(args.compare) > 2:
                for i in range(0, len(args.compare), 2):
                    if i+1 < len(args.compare):
                        compare_pairs.append((args.compare[i], args.compare[i+1]))
        
        # 3. 如果指定了 anova_all，先做整体ANOVA，显著后再做两两比较
        if args.anova_all:
            print("\nPerforming overall ANOVA/Kruskal-Wallis test...")
            # 对每个细胞类型做多组比较
            for celltype in cell_types:
                cell_data = plot_df[plot_df['CellType'] == celltype]
                group_values = []
                group_names = []
                for group in groups:
                    vals = cell_data[cell_data['Group'] == group]['Proportion'].values
                    if len(vals) >= 2:
                        group_values.append(vals)
                        group_names.append(group)
                
                if len(group_values) >= 3:  # 至少3组才能做ANOVA
                    p_anova = perform_anova(group_values, 
                                           'kruskal' if args.test_method == 'mannwhitney' else 'anova')
                    
                    if p_anova < 0.05:
                        print(f"  {celltype}: ANOVA p={p_anova:.4f} (significant)")
                        # 如果ANOVA显著，做两两比较（所有组对）
                        for pair in combinations(group_names, 2):
                            compare_pairs.append(pair)
                    else:
                        print(f"  {celltype}: ANOVA p={p_anova:.4f} (not significant)")
        
        # 去重
        compare_pairs = list(set(compare_pairs))
        
        if compare_pairs:
            print(f"\nPerforming pair-wise comparisons: {compare_pairs}")
            
            y_max = ax.get_ylim()[1]
            y_offset = y_max * 0.05
            stat_annotations = []
            
            for celltype in cell_types:
                cell_data = plot_df[plot_df['CellType'] == celltype]
                group_values = {}
                for group in groups:
                    vals = cell_data[cell_data['Group'] == group]['Proportion'].values
                    if len(vals) > 0:
                        group_values[group] = vals
                
                # 对每个配对进行检验
                for pair in compare_pairs:
                    if pair[0] in group_values and pair[1] in group_values:
                        p_val = perform_stat_test(group_values[pair[0]], 
                                                 group_values[pair[1]], 
                                                 args.test_method)
                        
                        # 如果使用了FDR校正，可以在这里添加
                        # 这里简化处理，只显示原始p值
                        
                        if p_val < 0.05:
                            # 获取该细胞类型的位置
                            if args.color_by == 'group':
                                cell_idx = list(cell_types).index(celltype)
                                x_pos = cell_idx
                                x1 = cell_idx - 0.25
                                x2 = cell_idx + 0.25
                            else:
                                # 找到两个分组的位置
                                group_indices = [list(groups).index(pair[0]), 
                                               list(groups).index(pair[1])]
                                x_pos = (group_indices[0] + group_indices[1]) / 2
                                x1 = min(group_indices) - 0.2
                                x2 = max(group_indices) + 0.2
                            
                            # 计算y位置，避免重叠
                            # 为每个细胞类型创建单独的y位置层
                            cell_idx = list(cell_types).index(celltype)
                            layer_offset = len([a for a in stat_annotations if a[0] == cell_idx]) * 0.5
                            y_pos = y_max + y_offset * (1 + layer_offset)
                            
                            # 画连接线
                            ax.plot([x1, x2], [y_pos, y_pos], 'k-', linewidth=0.8)
                            
                            # 添加显著性标记
                            sig_symbol = get_p_value_symbol(p_val)
                            if sig_symbol != 'ns':
                                ax.text(x_pos, y_pos + y_offset * 0.2, sig_symbol,
                                       ha='center', va='bottom', fontsize=args.star_fontsize,
                                       fontweight='bold')
                                
                                # 可选：显示p值
                                if args.show_pvalue:
                                    ax.text(x_pos, y_pos - y_offset * 0.3, f'p={p_val:.3f}',
                                           ha='center', va='top', fontsize=8, color='gray')
                            
                            stat_annotations.append((cell_idx, y_pos, pair, p_val))
            
            # 调整Y轴为显著性标记留空间
            if stat_annotations:
                new_ymax = y_max + y_offset * (max([a[1] for a in stat_annotations]) / y_max + 1.5)
                ax.set_ylim(0, new_ymax)
        else:
            print("\nNo comparisons to perform.")
    
    # 设置标签和标题
    ax.set_ylabel(args.ylabel, fontsize=args.label_fontsize)
    ax.set_xlabel(args.xlabel, fontsize=args.label_fontsize)
    
    if args.title:
        ax.set_title(args.title, fontsize=args.title_fontsize, fontweight='bold')
    
    # 设置Y轴范围
    if args.ylim:
        ax.set_ylim(args.ylim[0], args.ylim[1])
    
    # 网格线
    if args.grid:
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
    
    # 调整布局
    plt.tight_layout()
    
    # 保存
    if args.output:
        plt.savefig(args.output, dpi=args.dpi, bbox_inches='tight')
        print(f"Figure saved to: {args.output}")
    
    # 显示
    if args.show:
        plt.show()
    
    return fig, ax


def main():
    parser = argparse.ArgumentParser(
        description='绘制细胞类型占比柱状图，支持多组比较',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 基础用法 - 自动提取分组
  python celltype_barplot.py -i data.csv -o output.png -c group
  
  # 指定分组映射（3个组）
  python celltype_barplot.py -i data.csv -o output.png -c group \\
      --group "Control:Con_HUA1,Con_HUA2,Con_HUA3;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2"
  
  # 方式1: 比较所有组 vs 对照组
  python celltype_barplot.py -i data.csv -o output.png -c group \\
      --group "Control:Con_HUA1,Con_HUA2;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2" \\
      --vs_control Control
  
  # 方式2: 指定特定的组对进行比较
  python celltype_barplot.py -i data.csv -o output.png -c group \\
      --group "Control:Con_HUA1,Con_HUA2;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2" \\
      --compare Control Veh Control Treat  # 只比较 Control vs Veh 和 Control vs Treat
  
  # 方式3: 先做ANOVA，显著后再两两比较（推荐用于多组）
  python celltype_barplot.py -i data.csv -o output.png -c group \\
      --group "Control:Con_HUA1,Con_HUA2;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2" \\
      --anova_all --test kruskal
  
  # 比较所有组的两两组合
  python celltype_barplot.py -i data.csv -o output.png -c group \\
      --group "Control:Con_HUA1,Con_HUA2;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2" \\
      --compare Control Veh Treat  # 自动两两配对
        """
    )
    
    # 必需参数
    parser.add_argument('-i', '--input', required=True,
                       help='输入CSV文件路径 (行名=细胞类型，列=样本)')
    parser.add_argument('-o', '--output', required=True,
                       help='输出图片文件路径 (如: output.png)')
    parser.add_argument('-c', '--color_by', required=True, 
                       choices=['group', 'celltype'],
                       help='着色方式: group(按分组着色) 或 celltype(按细胞类型着色)')
    
    # 分组参数
    parser.add_argument('--group', 
                       help='''分组映射，格式: "Group1:sample1,sample2;Group2:sample3,sample4"
                       例如: "Control:Con_HUA1,Con_HUA2,Con_HUA3;Veh:Con_Veh1,Con_Veh2;Treat:Treat1_1,Treat1_2"''')
    
    # ============ 统计检验参数（支持多组） ============
    parser.add_argument('--compare', nargs='+', metavar='GROUP',
                       help='''指定要比较的分组对:
                       1) 两个组: --compare Control Treatment
                       2) 多个配对: --compare Control Veh Control Treat  (比较Control vs Veh 和 Control vs Treat)
                       3) 所有两两组合: --compare GroupA GroupB GroupC  (自动配对)''')
    
    parser.add_argument('--vs_control', metavar='CONTROL_GROUP',
                       help='指定对照组，所有其他组都与该组比较: --vs_control Control')
    
    parser.add_argument('--anova_all', action='store_true',
                       help='先对所有组做ANOVA/Kruskal-Wallis，显著后再两两比较（推荐多组使用）')
    
    parser.add_argument('--test', dest='test_method', 
                       choices=['ttest', 'mannwhitney'],
                       default='ttest',
                       help='两组比较的统计检验方法 (默认: ttest)')
    
    parser.add_argument('--no-stats', dest='show_stats', action='store_false',
                       help='不显示统计显著性标记')
    parser.add_argument('--show-pvalue', action='store_true',
                       help='显示具体的p值')
    
    # 图形样式参数
    parser.add_argument('--figsize', nargs=2, type=float, default=[12, 8],
                       metavar=('WIDTH', 'HEIGHT'),
                       help='图形大小 (默认: 12 8)')
    parser.add_argument('--style', default='default',
                       help='Matplotlib样式 (如: seaborn, ggplot)')
    parser.add_argument('--colormap', default='husl',
                       help='颜色映射 (默认: husl)')
    parser.add_argument('--palette', nargs='+', metavar='KEY:VALUE',
                       help='自定义颜色，格式: --palette Control:blue Veh:green Treat:red')
    
    # 轴标签和标题
    parser.add_argument('--title', help='图表标题')
    parser.add_argument('--xlabel', default='Cell Type', help='X轴标签')
    parser.add_argument('--ylabel', default='Proportion (%)', help='Y轴标签')
    parser.add_argument('--xlabel-rotation', type=int, default=45,
                       help='X轴标签旋转角度 (默认: 45)')
    parser.add_argument('--title-fontsize', type=int, default=14,
                       help='标题字体大小')
    parser.add_argument('--label-fontsize', type=int, default=12,
                       help='轴标签字体大小')
    
    # 数值显示参数
    parser.add_argument('--show-values', action='store_true',
                       help='在柱子上显示数值')
    parser.add_argument('--value-offset', type=float, default=0.5,
                       help='数值显示偏移量')
    parser.add_argument('--value-fontsize', type=int, default=8,
                       help='数值字体大小')
    parser.add_argument('--value-rotation', type=int, default=0,
                       help='数值旋转角度')
    
    # 其他参数
    parser.add_argument('--errorbar', action='store_true',
                       help='显示误差棒 (SEM)')
    parser.add_argument('--grid', action='store_true',
                       help='显示网格线')
    parser.add_argument('--ylim', nargs=2, type=float,
                       metavar=('YMIN', 'YMAX'),
                       help='Y轴范围，如: --ylim 0 10')
    parser.add_argument('--dpi', type=int, default=300,
                       help='输出图片分辨率 (默认: 300)')
    parser.add_argument('--star-fontsize', type=int, default=12,
                       help='显著性标记字体大小')
    parser.add_argument('--no-show', dest='show', action='store_false',
                       help='不显示图片 (只保存)')
    parser.set_defaults(show=True, show_stats=True)
    
    args = parser.parse_args()
    
    # 读取数据
    try:
        df = pd.read_csv(args.input, index_col=0)
        print(f"Loaded data from: {args.input}")
        print(f"Shape: {df.shape}")
        print(f"Row names (cell types): {df.index.tolist()}")
        print(f"Column names (samples): {df.columns.tolist()}")
    except Exception as e:
        print(f"Error reading input file: {e}")
        return
    
    if df.empty:
        print("Error: DataFrame is empty!")
        return
    
    # 检查数据范围
    max_val = df.max().max()
    if max_val < 1:
        print(f"Note: Data values are in range [0, {max_val:.4f}], will multiply by 100 for percentage display")
    
    # 绘制图形
    try:
        fig, ax = plot_celltype_barplot(df, args)
    except Exception as e:
        print(f"Error during plotting: {e}")
        import traceback
        traceback.print_exc()
        return
    
    print("\nDone!")


if __name__ == "__main__":
    main()