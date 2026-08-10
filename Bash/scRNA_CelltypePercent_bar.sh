#!/usr/bin/env python3

#### 脚本说明
#1) 运行环境: mamba activate r452
#2) 应用: 计算细胞类型统计学差异, 绘制柱状图

## 1. 基础用法 - 自动提取分组
# 自动从样本名提取分组（Con_ 和 Veh_）
python celltype_barplot.py -i cell_proportions.csv -o output.png -c group

## 2. 手动指定分组
# 使用分号分隔
python celltype_barplot.py -i cell_proportions.csv -o output.png -c group \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3;Treatment:Con_Veh1,Con_Veh2"

# 或者使用空格分隔（更简洁）
python celltype_barplot.py -i cell_proportions.csv -o output.png -c group \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3 Treatment:Con_Veh1,Con_Veh2"

## 3. 按细胞类型着色
python celltype_barplot.py -i cell_proportions.csv -o output.png -c celltype \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3 Treatment:Con_Veh1,Con_Veh2"

## 4. 添加统计检验
python celltype_barplot.py -i cell_proportions.csv -o output.png -c group \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3 Treatment:Con_Veh1,Con_Veh2" \
    --compare Control Treatment --test ttest \
    --show-values --errorbar --grid

## 5. 自定义颜色和标题
python celltype_barplot.py -i cell_proportions.csv -o output.png -c group \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3 Treatment:Con_Veh1,Con_Veh2" \
    --palette "Control:#4477AA" "Treatment:#CC6677" \
    --title "Cell Type Proportions" \
    --figsize 14 9

## 完整示例（所有功能）
python celltype_barplot.py \
    -i cell_proportions.csv \
    -o barplot.png \
    -c group \
    --group "Control:Con_HUA1,Con_HUA2,Con_HUA3 Treatment:Con_Veh1,Con_Veh2" \
    --compare Control Treatment \
    --test mannwhitney \
    --title "Cell Type Proportions in Control vs Treatment" \
    --xlabel "Cell Types" \
    --ylabel "Proportion (%)" \
    --figsize 14 9 \
    --palette "Control:#4477AA" "Treatment:#CC6677" \
    --show-values \
    --errorbar \
    --grid \
    --xlabel-rotation 45 \
    --dpi 300 \
    --star-fontsize 14