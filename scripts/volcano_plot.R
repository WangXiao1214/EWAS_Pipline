#!/usr/bin/env Rscript
# 火山图绘制脚本 - 使用P.value列
# 用法: Rscript volcano_plot.R <annotated_file> <p_threshold> <eff_threshold> <output_prefix>

# 安装和加载必要的包
packages <- c("ggplot2", "dplyr")

install_if_missing <- function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
    library(pkg, character.only = TRUE)
  }
}

invisible(lapply(packages, install_if_missing))

# 解析命令行参数
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("请提供足够的参数：Rscript volcano_plot.R <annotated_file> <p_threshold> <eff_threshold> <output_prefix>")
}

input_file <- args[1]
p_threshold <- as.numeric(args[2])
eff_threshold <- as.numeric(args[3])
output_prefix <- args[4]

cat("输入文件：", input_file, "\n")
cat("P值阈值：", p_threshold, "\n")
cat("效应值阈值：", eff_threshold, "\n")
cat("输出前缀：", output_prefix, "\n")

# 读取数据
cat("\n读取数据...\n")
df <- read.table(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 查看数据结构
cat("数据维度：", dim(df), "\n")
cat("列名：", paste(names(df), collapse = ", "), "\n")

# 确保必要的列存在
required_cols <- c("P.value", "effect.size", "CPG.Labels")
missing_cols <- required_cols[!required_cols %in% names(df)]

if (length(missing_cols) > 0) {
  stop("缺少必要的列：", paste(missing_cols, collapse = ", "))
}

# 计算 -log10(P.value)
df$logP <- -log10(df$P.value)

# 处理无限值（P值为0时）
df$logP[is.infinite(df$logP)] <- max(df$logP[is.finite(df$logP)], na.rm = TRUE) * 1.1

# 根据显著性和效应大小分类
df$category <- case_when(
  df$P.value <= p_threshold & df$effect.size > eff_threshold ~ "显著上调",
  df$P.value <= p_threshold & df$effect.size < -eff_threshold ~ "显著下调",
  TRUE ~ "不显著"
)

# 统计信息
cat("\n数据统计：\n")
cat("总探针数：", nrow(df), "\n")
cat("\n分类统计：\n")
print(table(df$category))

# 绘制火山图
cat("\n绘制火山图...\n")

p <- ggplot(df, aes(x = effect.size, y = logP)) +
  # 绘制所有点
  geom_point(aes(color = category), alpha = 0.6, size = 1.5) +
  # 添加阈值线
  geom_vline(xintercept = c(-eff_threshold, eff_threshold), 
             linetype = "dashed", color = "darkgrey", alpha = 0.7) +
  geom_hline(yintercept = -log10(p_threshold), 
             linetype = "dashed", color = "darkgrey", alpha = 0.7) +
  # 设置颜色
  scale_color_manual(
    values = c(
      "显著上调" = "red",
      "显著下调" = "blue",
      "不显著" = "grey"
    ),
    name = "分类"
  ) +
  # 标签和主题
  labs(
    title = paste0("火山图 (P ≤ ", p_threshold, ", |effect| ≥ ", eff_threshold, ")"),
    x = "效应大小",
    y = expression(-log[10](P))
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  ) +
  # 添加计数标签
  annotate("text", x = max(df$effect.size) * 0.8, 
           y = max(df$logP) * 0.9,
           label = paste("上调:", sum(df$category == "显著上调")), 
           color = "red", size = 5, hjust = 0) +
  annotate("text", x = min(df$effect.size) * 0.8, 
           y = max(df$logP) * 0.9,
           label = paste("下调:", sum(df$category == "显著下调")), 
           color = "blue", size = 5, hjust = 1)

# 保存图片
ggsave(
  paste0(output_prefix, "_volcano.png"),
  p,
  width = 10,
  height = 8,
  dpi = 300
)

ggsave(
  paste0(output_prefix, "_volcano.pdf"),
  p,
  width = 10,
  height = 8
)

cat("火山图已保存：", output_prefix, "_volcano.(png/pdf)\n")

# 输出显著位点信息
cat("\n输出显著位点信息...\n")

# 显著上调位点
up_sites <- df %>%
  filter(category == "显著上调") %>%
  select(CPG.Labels, effect.size, P.value, logP) %>%
  arrange(desc(effect.size))

# 显著下调位点
down_sites <- df %>%
  filter(category == "显著下调") %>%
  select(CPG.Labels, effect.size, P.value, logP) %>%
  arrange(effect.size)

# 保存结果
if (nrow(up_sites) > 0) {
  write.table(up_sites, file = paste0(output_prefix, "_significant_up.txt"), 
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("显著上调位点数：", nrow(up_sites), "\n")
}

if (nrow(down_sites) > 0) {
  write.table(down_sites, file = paste0(output_prefix, "_significant_down.txt"), 
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("显著下调位点数：", nrow(down_sites), "\n")
}

# 显示Top显著位点
if (nrow(up_sites) > 0) {
  cat("\nTop 10 显著上调位点：\n")
  print(head(up_sites, 10))
}

if (nrow(down_sites) > 0) {
  cat("\nTop 10 显著下调位点：\n")
  print(head(down_sites, 10))
}

cat("\n分析完成！\n")