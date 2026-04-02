#!/mnt/beegfs/Research/Users/wangxiao01/anaconda3/envs/clusterprofiler/bin/Rscript
# CpG甲基化位点对应的基因GO/KEGG富集分析和可视化

# 安装必要的包（如果还没有安装）
packages_needed <- c("data.table", "dplyr", "tidyr", "ggplot2", 
                     "clusterProfiler", "org.Hs.eg.db", "enrichplot",
                     "RColorBrewer", "stringr", "AnnotationDbi", "writexl")

for (pkg in packages_needed) {
  if (!require(pkg, character.only = TRUE)) {
    BiocManager::install(pkg)
    library(pkg, character.only = TRUE)
  }
}

# 解析命令行参数
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript cpg_go_kegg.R input_file output_prefix p_threshold [fdr_threshold] [effect_threshold]")
}

input_file <- args[1]
output_prefix <- args[2]
p_threshold <- as.numeric(args[3])
fdr_threshold <- ifelse(length(args) >= 4, as.numeric(args[4]), 0.1)
effect_threshold <- ifelse(length(args) >= 5, as.numeric(args[5]), 0)

# 创建输出目录
dir.create(output_prefix, showWarnings = FALSE)


# 定义保存图片的函数（同时保存PDF和PNG）
save_plot <- function(plot, filename, width = 10, height = 8, dpi = 300) {
  # 保存为PDF
  pdf_file <- paste0(filename, ".pdf")
  ggsave(pdf_file, plot, width = width, height = height, device = "pdf")
  
  # 保存为PNG
  png_file <- paste0(filename, ".png")
  ggsave(png_file, plot, width = width, height = height, dpi = dpi, device = "png")
  
  cat("    已保存:", pdf_file, "和", png_file, "\n")
}


save_results <- function(result, filename) {
  if (!is.null(result) && nrow(result) > 0) {
    write.table(as.data.frame(result), file = filename, row.names = FALSE, sep = "\t")
    writexl::write_xlsx(as.data.frame(result), path = paste0(gsub("\\.txt$", ".xlsx", filename)))
    cat("已保存结果到:", filename, "\n")
  } else {
    cat("没有显著结果，未保存:", filename, "\n")
    
  }
}


# 1. 读取数据
cat("========================================\n")
cat("1. 读取数据文件:", input_file, "\n")
cat("========================================\n")
data <- fread(input_file, data.table = FALSE)
cat("总CpG位点数:", nrow(data), "\n")

# 查看数据结构
cat("\n数据列名:\n")
print(colnames(data))

# 2. 筛选显著位点
cat("\n========================================\n")
cat("2. 筛选显著CpG位点\n")
cat("========================================\n")
cat("阈值设置:\n")
cat("  P值 <", p_threshold, "\n")
cat("  FDR <", fdr_threshold, "\n")
cat("  |效应值| >", effect_threshold, "\n")

sig_data <- data %>%
  filter(P.value < p_threshold, 
         FDR < fdr_threshold, 
         abs(effect.size) > effect_threshold)

cat("\n显著CpG位点数:", nrow(sig_data), "\n")

# 3. 提取基因列表
cat("\n========================================\n")
cat("3. 提取基因列表\n")
cat("========================================\n")

# 从gene列提取基因
extract_genes <- function(gene_string) {
  if (is.na(gene_string) || gene_string == "") {
    return(character(0))
  }
  # 分割基因，去除空白
  genes <- unique(trimws(unlist(strsplit(as.character(gene_string), ";"))))
  # 过滤掉空字符串
  genes <- genes[genes != ""]
  return(genes)
}

# 从显著位点提取基因
sig_genes <- unique(unlist(lapply(sig_data$gene, extract_genes)))
cat("显著位点对应的基因数:", length(sig_genes), "\n")

# 从所有位点提取基因（作为背景）
all_genes <- unique(unlist(lapply(data$gene, extract_genes)))
cat("所有位点对应的基因数:", length(all_genes), "\n")

# 保存基因列表
writeLines(sig_genes, paste0(output_prefix, "_significant_genes.txt"))
writeLines(all_genes, paste0(output_prefix, "_all_genes.txt"))

# 显示前10个基因
cat("\n前10个显著基因:\n")
print(head(sig_genes, 10))

# 4. GO富集分析
cat("\n========================================\n")
cat("4. GO富集分析\n")
cat("========================================\n")

# 转换基因名为ENTREZID
cat("转换基因ID...\n")
sig_genes_entrez <- bitr(sig_genes, 
                         fromType = "SYMBOL", 
                         toType = c("ENTREZID", "ENSEMBL"),
                         OrgDb = org.Hs.eg.db)

all_genes_entrez <- bitr(all_genes, 
                         fromType = "SYMBOL", 
                         toType = c("ENTREZID", "ENSEMBL"),
                         OrgDb = org.Hs.eg.db)

cat("成功转换的显著基因数:", nrow(sig_genes_entrez), "\n")
cat("成功转换的所有基因数:", nrow(all_genes_entrez), "\n")

# 如果没有成功转换的基因，退出
if (nrow(sig_genes_entrez) == 0) {
  stop("没有成功转换的基因，请检查基因名格式")
}

# 4.1 BP (生物过程)
cat("\n进行BP富集分析...\n")
ego_BP <- enrichGO(gene = sig_genes_entrez$ENTREZID,
                   universe = all_genes_entrez$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

# 4.2 CC (细胞组分)
cat("进行CC富集分析...\n")
ego_CC <- enrichGO(gene = sig_genes_entrez$ENTREZID,
                   universe = all_genes_entrez$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   ont = "CC",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

# 4.3 MF (分子功能)
cat("进行MF富集分析...\n")
ego_MF <- enrichGO(gene = sig_genes_entrez$ENTREZID,
                   universe = all_genes_entrez$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   ont = "MF",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2,
                   readable = TRUE)

# 5. KEGG富集分析
cat("\n========================================\n")
cat("5. KEGG富集分析\n")
cat("========================================\n")

convert_geneID <- function(gene_string) {
  entrez_ids <- unlist(strsplit(as.character(gene_string), "/"))
  symbols <- entrez_to_symbol[entrez_ids]
  # 处理可能没有映射的ID
  symbols[is.na(symbols)] <- entrez_ids[is.na(symbols)]
  return(paste(symbols, collapse = "/"))
}

entrez_to_symbol <- setNames(all_genes_entrez$SYMBOL, all_genes_entrez$ENTREZID)

# 转换基因名
kegg_gene_list <- sig_genes_entrez$ENTREZID[!is.na(sig_genes_entrez$ENTREZID)]
kegg_universe <- all_genes_entrez$ENTREZID[!is.na(all_genes_entrez$ENTREZID)]

ekegg <- enrichKEGG(gene = kegg_gene_list,
                    universe = kegg_universe,
                    organism = "hsa",
                    pvalueCutoff = 0.05,
                    pAdjustMethod = "BH")

# 6. 保存结果
cat("\n========================================\n")
cat("6. 保存富集分析结果\n")
cat("========================================\n")



# 保存GO结果
go_results <- list(BP = ego_BP, CC = ego_CC, MF = ego_MF)
for (ont in names(go_results)) {
  if (!is.null(go_results[[ont]]) && nrow(go_results[[ont]]) > 0) {
    # 保存完整结果
    save_results(go_results[[ont]], paste0(output_prefix, "_GO_", ont, "_full.txt"))

    # 保存简化后的结果（去冗余）
    go_simplified <- clusterProfiler::simplify(go_results[[ont]])
    if (nrow(go_simplified) > 0) {
      save_results(go_simplified, paste0(output_prefix, "_GO_", ont, "_simplified.txt"))
    }
    
    cat(ont, "富集到", nrow(go_results[[ont]]), "个terms\n")
  } else {
    cat(ont, "没有富集到显著terms\n")
  }
}


# 7. 可视化
cat("\n========================================\n")
cat("7. 生成可视化图表\n")
cat("========================================\n")

# 设置统一的主题
theme_set(theme_bw())

# 7.1 条形图
plot_bar <- function(ego, ont_name, top_n = 20) {
  if (is.null(ego) || nrow(ego) == 0) return(NULL)
  
  p <- barplot(ego, showCategory = min(top_n, nrow(ego)), 
               title = paste0("GO ", ont_name, " Enrichment"))
  
  filename <- paste0(output_prefix, "_GO_", ont_name, "_barplot")
  save_plot(p, filename, width = 10, height = 8)
  
  return(p)
}

# 7.2 气泡图
plot_dot <- function(ego, ont_name, top_n = 20) {
  if (is.null(ego) || nrow(ego) == 0) return(NULL)
  
  p <- dotplot(ego, showCategory = min(top_n, nrow(ego)),
               title = paste0("GO ", ont_name, " Enrichment"))
  
  filename <- paste0(output_prefix, "_GO_", ont_name, "_dotplot")
  save_plot(p, filename, width = 10, height = 8)
  return(p)
}

# 7.3 网络图
plot_net <- function(ego, ont_name) {
  if (is.null(ego) || nrow(ego) < 5) {
    cat(ont_name, "富集到的terms太少，跳过网络图\n")
    return(NULL)
  }
  
  tryCatch({
    p <- cnetplot(ego, showCategory = 10,
                  categorySize = "pvalue",
                  foldChange = NULL)
    
    filename <- paste0(output_prefix, "_GO_", ont_name, "_network")
    save_plot(p, filename, width = 14, height = 12)
    
  }, error = function(e) {
    cat("生成网络图失败:", e$message, "\n")
  })
}

# 7.4 热图
plot_heatmap <- function(ego, ont_name) {
  if (is.null(ego) || nrow(ego) < 5) {
    return(NULL)
  }
  
  tryCatch({
    p <- heatplot(ego, showCategory = 15)
    
    filename <- paste0(output_prefix, "_GO_", ont_name, "_heatmap")
    save_plot(p, filename, width = 16, height = 12)
    
  }, error = function(e) {
    cat("生成热图失败:", e$message, "\n")
  })
}

# 7.5 KEGG可视化
plot_kegg <- function(ekegg) {
  if (is.null(ekegg) || nrow(ekegg) == 0) return(NULL)
  
  # 条形图
  p1 <- barplot(ekegg, showCategory = 20, title = "KEGG Pathway Enrichment")
  save_plot(p1, paste0(output_prefix, "_KEGG_barplot"), width = 10, height = 8)
  
  # 气泡图
  p2 <- dotplot(ekegg, showCategory = 20, title = "KEGG Pathway Enrichment")
  save_plot(p2, paste0(output_prefix, "_KEGG_dotplot"), width = 10, height = 8)
  
  # 网络图
  if (nrow(ekegg) >= 5) {
    tryCatch({
      p3 <- cnetplot(ekegg, showCategory = 10)
      save_plot(p3, paste0(output_prefix, "_KEGG_network"), width = 14, height = 12)
    }, error = function(e) {
      cat("生成KEGG网络图失败:", e$message, "\n")
    })
  }
}

# 生成所有可视化图表
for (ont in names(go_results)) {
  if (!is.null(go_results[[ont]]) && nrow(go_results[[ont]]) > 0) {
    cat("\n生成", ont, "可视化图表...\n")
    plot_bar(go_results[[ont]], ont)
    plot_dot(go_results[[ont]], ont)
    # plot_net(go_results[[ont]], ont)
    # plot_heatmap(go_results[[ont]], ont)
  }
}

# KEGG可视化
plot_kegg(ekegg)

# 保存KEGG结果
# convert entrzid to symbol
ekegg <- as.data.frame(ekegg)
ekegg$geneID_SYMBOL <- sapply(ekegg$geneID, convert_geneID)

# 保存KEGG结果
if (!is.null(ekegg) && nrow(ekegg) > 0) {
  save_results(ekegg, paste0(output_prefix, "_KEGG_full.txt"))
  cat("KEGG富集到", nrow(ekegg), "个通路\n")
} else {
  cat("KEGG没有富集到显著通路\n")
}

# 8. 生成汇总报告
cat("\n========================================\n")
cat("8. 生成分析报告\n")
cat("========================================\n")

sink(paste0(output_prefix, "_analysis_report.txt"))

cat("CpG甲基化位点GO/KEGG富集分析报告\n")
cat("================================\n\n")
cat("分析时间:", date(), "\n\n")
cat("数据概况:\n")
cat("  总CpG位点数:", nrow(data), "\n")
cat("  显著CpG位点数:", nrow(sig_data), "\n")
cat("  显著位点对应基因数:", length(sig_genes), "\n")
cat("  背景基因数:", length(all_genes), "\n\n")

cat("阈值设置:\n")
cat("  P值阈值:", p_threshold, "\n")
cat("  FDR阈值:", fdr_threshold, "\n")
cat("  效应值阈值:", effect_threshold, "\n\n")

cat("GO富集结果:\n")
for (ont in names(go_results)) {
  if (!is.null(go_results[[ont]]) && nrow(go_results[[ont]]) > 0) {
    cat("  ", ont, ":", nrow(go_results[[ont]]), "个显著terms\n")
    # 显示前5个
    cat("    前5个terms:\n")
    head_terms <- head(go_results[[ont]]$Description, 5)
    for (i in 1:length(head_terms)) {
      cat("      ", i, ". ", head_terms[i], "\n", sep = "")
    }
  } else {
    cat("  ", ont, ": 无显著富集\n")
  }
}

cat("\nKEGG富集结果:\n")
if (!is.null(ekegg) && nrow(ekegg) > 0) {
  cat("  ", nrow(ekegg), "个显著通路\n")
  cat("  前5个通路:\n")
  head_kegg <- head(ekegg$Description, 5)
  for (i in 1:length(head_kegg)) {
    cat("    ", i, ". ", head_kegg[i], "\n", sep = "")
  }
} else {
  cat("  无显著富集\n")
}

sink()

cat("\n========================================\n")
cat("分析完成！结果保存在:", output_prefix, "目录\n")
cat("========================================\n")

# 9. 如果结果为空，给出提示
if (all(sapply(go_results, function(x) is.null(x) || nrow(x) == 0)) && 
    (is.null(ekegg) || nrow(ekegg) == 0)) {
  cat("\n警告：没有富集到显著的结果。可能的原因：\n")
  cat("  1. 基因列表太小\n")
  cat("  2. 阈值设置过严格\n")
  cat("  3. 基因功能比较分散\n")
  cat("\n建议：\n")
  cat("  - 尝试放宽p值阈值\n")
  cat("  - 检查基因名格式是否正确\n")
  cat("  - 考虑使用所有基因作为背景\n")
}

