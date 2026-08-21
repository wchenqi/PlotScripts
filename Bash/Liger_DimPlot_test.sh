#!/bin/bash

#### 脚本说明
#1) mamba activate r452
#2) 测试dimplot重绘图脚本

source("/data/med-wangcq/01CondaEnv/02Git_repo/PlotScripts/Liger_DimPlot.r")

### 基本参数
outdir <- "/scratch/2026-08-19/med-wangcq/Others/AnJQ_source/AnalysisData/Sam68OECM_scFASTseq/02Result/01scRNA/03LIGER/02_Annotation/Replot_Test/"
inRDS <- "/scratch/2026-08-19/med-wangcq/Others/AnJQ_source/AnalysisData/Sam68OECM_scFASTseq/02Result/01scRNA/03LIGER/02_Annotation/00rds/Annotation_rmCluster_main_Seurat.qs"
useDimRed <- "liger_UMAP"
colorBy <- "Celltype"
split.by <- "Group"
pt.size <- 0.2
pt.alpha <- 0.5
shapeBy <- NULL
titles <- "DimPlot_Phase_splitGroup_Seurat"

### 基本处理
object <- qread(inRDS)
print(head(object@meta.data))

# 画图
plot_main(object, colorBy = colorBy, split.by = split.by,
          shapeBy = shapeBy, useDimRed = useDimRed, 
          ncol = 2, pt.size = pt.size, pt.alpha = pt.alpha,
          sWidth = 6, sHeight = 5, 
          gap = 1, outdir = outdir, PlotName = titles)
