#!/usr/bin/env Rscript

# ============================================================================
# 功能: 从 GO/KEGG 富集分析结果文件中筛选显著通路，绘制条形图
# 输入: CSV 文件（必须包含列: Description, RichFactor, p.adjust, ONTOLOGY 等）
# 输出: PDF/PNG 图片
# 环境: r452
# 依赖: optparse, ggplot2, dplyr
# ============================================================================

source("/data/med-wangcq/01CondaEnv/02Git_repo/00MyGit_wchenqi/Multi_omics/SplicingAnalysis/00Packages/01bulk/01_LoadPackages_v2.r")

# ----------------------------------------------------------------------------
# 命令行参数定义
# ----------------------------------------------------------------------------
option_list <- list(
    make_option(c("-i", "--input"), type = "character", default = NULL,
                help = "富集分析结果 CSV 文件路径 [必需]", metavar = "file"),
    make_option(c("-o", "--output"), type = "character", default = "enrichment_plot.pdf",
                help = "输出图片文件路径 [默认 %default]", metavar = "file"),
    make_option(c("--p_cutoff"), type = "double", default = 0.05,
                help = "p.adjust 显著性阈值 [默认 %default]"),
    make_option(c("--top_n"), type = "integer", default = 10,
                help = "最多显示的通路数量（总体或每个 ONTOLOGY） [默认 %default]"),
    make_option(c("--by_ontology"), type = "logical", action = "store_true", default = FALSE,
                help = "是否按 ONTOLOGY 分别取前 top_n 条（否则全局取前 top_n）"),
    make_option(c("--x_axis"), type = "character", default = "RichFactor",
                help = "X 轴变量: RichFactor 或 -log10padj [默认 %default]"),
    make_option(c("--color_by"), type = "character", default = "no",
                help = "条形填充颜色分组列，如 no [默认 %default]"),
    make_option(c("--species"), type = "character", default = "mouse",
                help = "物种'mouse' or 'human' [默认 %default]"),
    make_option(c("--filter_keyword"), type = "character", default = NULL,
                help = "只保留 Description 中包含这些关键词的通路（多个关键词用逗号分隔，如 'myofibril,sarcomere'）"),
    make_option(c("--ID"), type = "character", default = NULL,
                help = "根据 ID 提取通路（多个关键词用逗号分隔，如 'ID1,ID2,ID3'）"),
    make_option(c("--plotNet"), type = "logical", action = "store_true", default = FALSE,
                help = "是否绘制网络图 [默认 %default]"),
    make_option(c("--plotBar"), type = "logical", action = "store_true", default = FALSE,
                help = "是否绘制bar图 [默认 %default]"),
    make_option(c("--title"), type = "character", default = "GO Enrichment",
                help = "图表主标题 [默认 %default]"),
    make_option(c("--width"), type = "double", default = 8,
                help = "图片宽度（英寸） [默认 %default]"),
    make_option(c("--height"), type = "double", default = 6,
                help = "图片高度（英寸） [默认 %default]"),
    make_option(c("--dpi"), type = "integer", default = 300,
                help = "图片分辨率（仅对位图格式有效） [默认 %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ----------------------------------------------------------------------------
# 数据读取与预处理
# ----------------------------------------------------------------------------
if (is.null(opt$input)) {
    stop("请指定输入文件 (-i 或 --input)")
}
df <- fread(opt$input) %>% as.data.frame()

# 检查必需的列
required_cols <- c("Description", "RichFactor", "p.adjust")
missing <- base::setdiff(required_cols, colnames(df))
if (length(missing) > 0) {
    stop("输入文件缺少以下列: ", paste(missing, collapse = ", "))
}

# 显著性过滤
df <- df[df$p.adjust < opt$p_cutoff, ]
if (nrow(df) == 0) {
    stop(sprintf("没有 p.adjust < %g 的通路，请调整 --p_cutoff", opt$p_cutoff))
}

# ID过滤（如果提供）
if (!is.null(opt$ID)) {
    ids <- trimws(unlist(strsplit(opt$ID, ",")))
    keep <- rep(FALSE, nrow(df))
    for (j in ids) {
        keep <- keep | (j == df$ID)
    }
    df <- df[keep, ]
    if (nrow(df) == 0) {
        stop("没有包含指定IS的通路，请检查 --ID")
    }
    message("ID过滤后剩余 ", nrow(df), " 条通路")
}

# 关键词过滤（如果提供）
if (!is.null(opt$filter_keyword)) {
    keywords <- trimws(unlist(strsplit(opt$filter_keyword, ",")))
    keep <- rep(FALSE, nrow(df))
    for (kw in keywords) {
        keep <- keep | grepl(kw, df$Description, ignore.case = TRUE)
    }
    df <- df[keep, ]
    if (nrow(df) == 0) {
        stop("没有包含指定关键词的通路，请检查 --filter_keyword")
    }
    message("关键词过滤后剩余 ", nrow(df), " 条通路")
}

# 准备 X 轴变量
if (opt$x_axis == "RichFactor") {
    x_var <- "RichFactor"
    x_lab <- "Rich Factor"
    df <- df[order(-df$RichFactor), ]
} else if (opt$x_axis == "-log10padj") {
    df$log10padj <- -log10(df$p.adjust)
    x_var <- "log10padj"
    x_lab <- "-log10(p.adjust)"
    df <- df[order(-df$log10padj), ]
} else {
    stop("--x_axis 只能是 'RichFactor' 或 '-log10padj'")
}

# 按 ONTOLOGY 分组取 top_n 或全局取 top_n
if (opt$by_ontology) {
    if (!"ONTOLOGY" %in% colnames(df)) {
        warning("数据中没有 ONTOLOGY 列，将忽略 --by_ontology 选项")
        df <- df[1:min(opt$top_n, nrow(df)), ]
    } else {
        df <- df %>%
            group_by(ONTOLOGY) %>%
            slice_head(n = opt$top_n) %>%
            ungroup()
    }
} else {
    df <- df[1:min(opt$top_n, nrow(df)), ]
}

# ----------------------------------------------------------------------------
# 绘图
# ----------------------------------------------------------------------------

### 绘制网络图直接调用Enrich_compare_v2.r
if (opt$plotNet){
    source("/data/med-wangcq/01CondaEnv/02Git_repo/00MyGit_wchenqi/Multi_omics/SplicingAnalysis/00Packages/01bulk/脚本调整/Enrich_compare_v2.r")
    paired_GO(EnrichTable, outdir=opt$output, species=opt$species, prefix="no")
}

### 重新绘制bar图
# 确保 Description 列按当前排序变为因子（用于绘图时保持顺序）
df$Descrip_use <- paste0(df$ID,"_",df$Description)
df$Descrip_use <- factor(df$Descrip_use, levels = rev(df$Descrip_use))

colr <- opt$color_by
if (colr != "no"){
    p <- ggplot(df, aes_string(x = "Descrip_use", y = x_var, fill = colr)) +
        geom_col(width = 0.7) +
        coord_flip() +
        labs(x = "", y = x_lab, title = opt$title) +
        theme_bw(base_size = 9) +
        theme(
            axis.text.y = element_text(size = 10),
            plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.position = "right"
        )
}else{
    p <- ggplot(df, aes_string(x = "Descrip_use", y = x_var)) +
        geom_col(width = 0.7, fill = "#F2736A") +
        coord_flip() +
        labs(x = "", y = x_lab, title = opt$title) +
        theme_bw(base_size = 9) +
        theme(
            axis.text.y = element_text(size = 10),
            plot.title = element_text(hjust = 0.5, face = "bold"),
            legend.position = "right"
        )
}
# 可选：在 RichFactor 柱子上添加数值标签
if (opt$x_axis == "RichFactor") {
    p <- p + geom_text(aes(label = round(RichFactor, 2)),
                       hjust = -0.05, size = 3)
}

ggsave(file.path(opt$output,paste0("EnrichBar_",opt$x_axis,".pdf")), plot = p, width = opt$width, height = opt$height)


message("图片已保存至: ", opt$output)

