#!/usr/bin/env Rscript
# 曼哈顿图绘制脚本（修正版）
# 用法: Rscript manhattan_plot.R <annotated_file> <pvalue_threshold> <output_prefix>

# 优化因为EWAS结果中可能存在部分CpG结果为NA，导致后续可视化有问题，所以进行优化，可视化前将这些探针omit掉

# 安装和加载必要的包
packages <- c("ggplot2", "dplyr", "tidyr", "ggrepel", "RColorBrewer")

install_if_missing <- function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
    library(pkg, character.only = TRUE)
  }
}

invisible(lapply(packages, install_if_missing))

# 解析命令行参数
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("请提供足够的参数：Rscript manhattan_plot.R <annotated_file> <pvalue_threshold> <output_prefix>")
}

input_file <- args[1]
pvalue_threshold <- as.numeric(args[2])
output_prefix <- args[3]

cat("输入文件：", input_file, "\n")
cat("P值阈值：", pvalue_threshold, "\n")
cat("输出前缀：", output_prefix, "\n")

# 读取数据
cat("\n读取数据...\n")
df <- read.table(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 查看数据结构
cat("数据维度：", dim(df), "\n")
cat("列名：", paste(names(df), collapse = ", "), "\n")

# 数据预处理函数
prepare_manhattan_data <- function(data, pval_col = "P.value") {
  
  # 确保必要的列存在
  required_cols <- c("CHR", "MAPINFO", pval_col, "CPG.Labels")
  missing_cols <- required_cols[!required_cols %in% names(data)]
  
  if (length(missing_cols) > 0) {
    stop("缺少必要的列：", paste(missing_cols, collapse = ", "))
  }
  
  # 处理染色体格式
  data$CHR_clean <- gsub("chr", "", data$CHR, ignore.case = TRUE)
  
  # 转换染色体为数值型（X->23, Y->24, MT->25）
  data$CHR_num <- sapply(data$CHR_clean, function(x) {
    if (x %in% c("X", "x")) {
      return(23)
    } else if (x %in% c("Y", "y")) {
      return(24)
    } else if (x %in% c("MT", "M", "mt")) {
      return(25)
    } else {
      return(as.numeric(x))
    }
  })
  
  # 过滤无效染色体
  data <- data[!is.na(data$CHR_num) & data$CHR_num %in% 1:25, ]
  
  # 计算每个染色体的位置累积和，用于x轴
  chr_lengths <- data %>%
    group_by(CHR_num) %>%
    summarise(max_pos = max(MAPINFO, na.rm = TRUE)) %>%
    arrange(CHR_num)
  
  chr_lengths$cum_pos <- cumsum(as.numeric(chr_lengths$max_pos))
  chr_lengths$prev_cum <- c(0, head(chr_lengths$cum_pos, -1))
  
  # 为每个SNP计算累积位置
  data <- data %>%
    left_join(chr_lengths, by = "CHR_num") %>%
    mutate(
      pos_cum = MAPINFO + prev_cum,
      # 计算 -log10(P值) 作为y轴
      logP = -log10(get(pval_col))
    )
  
  # 处理无限值（P值为0的情况）
  if (any(is.infinite(data$logP))) {
    max_finite <- max(data$logP[is.finite(data$logP)], na.rm = TRUE)
    data$logP[is.infinite(data$logP)] <- max_finite * 1.1
    cat("警告：存在P值为0的位点，已将其 -log10(P) 设置为最大有限值的1.1倍\n")
  }
  
  # 标记显著位点
  data$significant <- data[[pval_col]] <= pvalue_threshold
  
  # 为染色体设置颜色
  chr_colors <- rep(c("#1f78b4", "#33a02c"), length.out = length(unique(data$CHR_num)))
  names(chr_colors) <- sort(unique(data$CHR_num))
  
  # 创建染色体标签
  chr_labels <- chr_lengths %>%
    mutate(
      chr_display = ifelse(CHR_num == 23, "X", 
                          ifelse(CHR_num == 24, "Y",
                                ifelse(CHR_num == 25, "MT", as.character(CHR_num)))),
      mid_pos = (prev_cum + cum_pos) / 2
    )
  
  return(list(
    data = data,
    chr_lengths = chr_lengths,
    chr_labels = chr_labels,
    chr_colors = chr_colors
  ))
}

# 准备数据
cat("\n预处理数据...\n")

# 检测P值列名
possible_pval_cols <- c("P.value", "P", "pvalue", "p_value", "PValue")
pval_col <- NULL
for (col in possible_pval_cols) {
  if (col %in% names(df)) {
    pval_col <- col
    break
  }
}

if (is.null(pval_col)) {
  stop("未找到P值列，请确保数据中包含以下列之一：", 
       paste(possible_pval_cols, collapse = ", "))
}

cat("使用P值列：", pval_col, "\n")

manhattan_data <- prepare_manhattan_data(df, pval_col)
plot_data <- na.omit(manhattan_data$data)
chr_labels <- manhattan_data$chr_labels

# 统计信息
cat("\n数据统计：\n")
cat("总探针数：", nrow(plot_data), "\n")
cat("显著探针数 (P <=", pvalue_threshold, ")：", sum(plot_data$significant), "\n")
cat("染色体范围：", min(plot_data$CHR_num), "-", max(plot_data$CHR_num), "\n")
cat("-log10(P) 范围：", round(min(plot_data$logP), 2), "-", 
    round(max(plot_data$logP), 2), "\n")

# 绘制曼哈顿图
cat("\n绘制曼哈顿图...\n")

# 基础曼哈顿图
p1 <- ggplot(plot_data, aes(x = pos_cum, y = logP)) +
  # 绘制所有点
  geom_point(
    aes(color = as.factor(CHR_num %% 2)), 
    size = 1.2,
    alpha = 0.7
  ) +
  # 高亮显著位点
  geom_point(
    data = subset(plot_data, significant),
    aes(x = pos_cum, y = logP),
    color = "red",
    size = 2,
    alpha = 0.8
  ) +
  # 添加阈值线
  geom_hline(
    yintercept = -log10(pvalue_threshold),
    linetype = "dashed",
    color = "blue",
    alpha = 0.7,
    linewidth = 0.8
  ) +
  # 设置颜色
  scale_color_manual(values = c("#1f78b4", "#33a02c")) +
  # 设置x轴
  scale_x_continuous(
    breaks = chr_labels$mid_pos,
    labels = chr_labels$chr_display,
    expand = c(0.02, 0)
  ) +
  # 标签和主题
  labs(
    title = paste0("Manhatton Plot (P ≤ ", format(pvalue_threshold, scientific = TRUE), ")"),
    x = "Chromosome",
    y = expression(-log[10](P))
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

# 保存图片
ggsave(
  paste0(output_prefix, "_manhattan.png"),
  p1,
  width = 14,
  height = 7,
  dpi = 300
)

ggsave(
  paste0(output_prefix, "_manhattan.pdf"),
  p1,
  width = 14,
  height = 7
)

cat("曼哈顿图已保存：", output_prefix, "_manhattan.(png/pdf)\n")

# 如果有显著位点，创建带有标签的曼哈顿图
if (sum(plot_data$significant) > 0) {
  cat("\n绘制带标签的曼哈顿图...\n")
  
  # 选择要标记的位点（这里选择 -log10(P) 最大的前20个显著位点）
  top_sig <- plot_data %>%
    filter(significant) %>%
    arrange(desc(logP)) %>%
    head(20)
  
  p2 <- p1 +
    # 添加标签
    geom_text_repel(
      data = top_sig,
      aes(x = pos_cum, y = logP, label = CPG.Labels),
      size = 3,
      box.padding = 0.5,
      point.padding = 0.3,
      force = 2,
      max.overlaps = 20,
      segment.color = "grey50",
      segment.size = 0.2,
      min.segment.length = 0.1
    ) +
    labs(
      title = paste0("Manhattan Plot - Top 20 CpGs (P ≤ ", 
                     format(pvalue_threshold, scientific = TRUE), ")")
    )
  
  ggsave(
    paste0(output_prefix, "_manhattan_labeled.png"),
    p2,
    width = 16,
    height = 8,
    dpi = 300
  )
  
  ggsave(
    paste0(output_prefix, "_manhattan_labeled.pdf"),
    p2,
    width = 16,
    height = 8
  )
  
  cat("带标签的曼哈顿图已保存：", output_prefix, "_manhattan_labeled.(png/pdf)\n")
}

# 创建每个染色体的箱线图或小提琴图
cat("\n绘制染色体分布图...\n")

# 使用小提琴图+箱线图的组合
p3 <- ggplot(plot_data, aes(x = as.factor(CHR_num), y = logP)) +
  geom_violin(aes(fill = as.factor(CHR_num %% 2)), alpha = 0.5, trim = TRUE) +
  geom_boxplot(width = 0.1, alpha = 0.7, outlier.shape = NA) +
  geom_hline(
    yintercept = -log10(pvalue_threshold),
    linetype = "dashed",
    color = "red",
    alpha = 0.7,
    linewidth = 0.8
  ) +
  scale_fill_manual(values = c("#1f78b4", "#33a02c")) +
  scale_x_discrete(
    labels = chr_labels$chr_display[match(sort(unique(plot_data$CHR_num)), chr_labels$CHR_num)]
  ) +
  labs(
    title = paste0("All chromosome -log10(P) distribution (Threshold: ", 
                   format(pvalue_threshold, scientific = TRUE), ")"),
    x = "Chromosome",
    y = expression(-log[10](P))
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

ggsave(
  paste0(output_prefix, "_chromosome_distribution.png"),
  p3,
  width = 12,
  height = 6,
  dpi = 300
)

ggsave(
  paste0(output_prefix, "_chromosome_distribution.pdf"),
  p3,
  width = 12,
  height = 6
)

cat("染色体分布图已保存：", output_prefix, "_chromosome_distribution.(png/pdf)\n")

# ==================== 修正的QQ图 ====================
cat("\n绘制QQ图...\n")

# 获取原始的P值（不是-log10转换的）
original_pvalues <- plot_data[[pval_col]]

# 去除缺失值和无效值
original_pvalues <- original_pvalues[!is.na(original_pvalues) & original_pvalues > 0 & original_pvalues <= 1]

if (length(original_pvalues) > 0) {
  # 对观察到的P值进行排序（从小到大）
  observed_p <- sort(original_pvalues)
  
  # 计算理论期望的P值（均匀分布的分位数）
  n <- length(observed_p)
  expected_p <- ((1:n)- 0.5) / n  # 使用 (i)/(n+1) 避免0和1
  
  # 转换为 -log10 尺度
  observed_logp <- -log10(observed_p)
  expected_logp <- -log10(expected_p)
  
  # 创建QQ图数据框
  qq_df <- data.frame(
    expected = expected_logp,
    observed = observed_logp
  )
  
  # 计算基因组膨胀因子lambda（使用中位数卡方检验）
  # 对于P值，lambda = median(qchisq(1-p, 1)) / qchisq(0.5, 1)
  chisq_observed <- qchisq(1 - observed_p, df = 1, lower.tail = FALSE)
  lambda <- median(chisq_observed, na.rm = TRUE) / qchisq(0.5, 1)
  
  # 计算95%置信区间
  # 使用Beta分布计算期望P值的置信区间
  alpha <- 0.05
  lower_ci <- qbeta(alpha/2, 1:n, n:1)
  upper_ci <- qbeta(1 - alpha/2, 1:n, n:1)
  
  # 转换为-log10
  lower_ci_log <- -log10(lower_ci)
  upper_ci_log <- -log10(upper_ci)
  
  # 创建置信区间数据框
  ci_df <- data.frame(
    expected = expected_logp,
    lower = lower_ci_log,
    upper = upper_ci_log
  )
 
  x_max <- max(expected_logp, na.rm = TRUE) * 1.05  # 给x轴留5%余量
  y_max <- max(observed_logp, na.rm = TRUE) * 1.05  # 给y轴留5%余量

 
  # 绘制QQ图
  p4 <- ggplot() +
    # 添加置信区间带
    geom_ribbon(data = ci_df, 
                aes(x = expected, ymin = lower, ymax = upper),
                fill = "grey70", alpha = 0.3) +
    # 添加对角线
    geom_abline(intercept = 0, slope = 1, 
                color = "red", linetype = "dashed", linewidth = 0.8) +
    # 添加观察点
    geom_point(data = qq_df, 
               aes(x = expected, y = observed),
               size = 1.5, alpha = 0.5, color = "steelblue") +
    # 添加标签
    labs(
      title = paste0("Q-Q Plot (λ = ", round(lambda, 3), ")"),
      x = expression("Expected " * -log[10](P)),
      y = expression("Observed " * -log[10](P))
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title = element_text(size = 12),
      panel.grid.minor = element_blank()
    ) +
    # 设置坐标轴从0开始，独立范围
    scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, y_max), expand = c(0, 0))
  
  # 保存QQ图
  ggsave(
    paste0(output_prefix, "_qqplot.png"),
    p4,
    width = 8,
    height = 8,
    dpi = 300
  )
  
  ggsave(
    paste0(output_prefix, "_qqplot.pdf"),
    p4,
    width = 8,
    height = 8
  )
  
  cat("QQ图已保存：", output_prefix, "_qqplot.(png/pdf)\n")
  cat("基因组膨胀因子λ =", round(lambda, 3), "\n")
  
  # 添加一个额外的QQ图，突出显示显著区域
  p5 <- ggplot() +
    # 添加置信区间带
    geom_ribbon(data = ci_df, 
                aes(x = expected, ymin = lower, ymax = upper),
                fill = "grey70", alpha = 0.3) +
    # 添加对角线
    geom_abline(intercept = 0, slope = 1, 
                color = "red", linetype = "dashed", linewidth = 0.8) +
    # 添加观察点
    geom_point(data = qq_df, 
               aes(x = expected, y = observed),
               size = 1.5, alpha = 0.5, color = "steelblue") +
    # 高亮显著区域
    geom_hline(yintercept = -log10(pvalue_threshold), 
               linetype = "dotted", color = "darkgreen", linewidth = 0.6) +
    geom_vline(xintercept = -log10(pvalue_threshold), 
               linetype = "dotted", color = "darkgreen", linewidth = 0.6) +
    # 添加标签
    labs(
      title = paste0("Q-Q Plot - highlighted (P ≤ ", 
                     format(pvalue_threshold, scientific = TRUE), ")"),
      subtitle = paste0("λ = ", round(lambda, 3)),
      x = expression("Expected " * -log[10](P)),
      y = expression("Observed " * -log[10](P))
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 12),
      axis.title = element_text(size = 12),
      panel.grid.minor = element_blank()
    ) +
    # 设置坐标轴从0开始，独立范围
    scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, y_max), expand = c(0, 0))
  
  ggsave(
    paste0(output_prefix, "_qqplot_highlighted.png"),
    p5,
    width = 8,
    height = 8,
    dpi = 300
  )
  
  cat("带高亮的QQ图已保存：", output_prefix, "_qqplot_highlighted.png\n")
  
} else {
  cat("警告：没有有效的P值用于绘制QQ图\n")
}

# 输出显著位点列表
cat("\n显著位点列表：\n")
significant_sites <- plot_data %>%
  filter(significant) %>%
  select(CPG.Labels, CHR, MAPINFO, all_of(pval_col), gene, tx.id, feature) %>%
  arrange(!!sym(pval_col))

if (nrow(significant_sites) > 0) {
  print(head(significant_sites, 10))
  
  # 保存显著位点列表
  write.table(
    significant_sites,
    file = paste0(output_prefix, "_significant_sites.txt"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
  
  cat("\n显著位点列表已保存：", output_prefix, "_significant_sites.txt\n")
  cat("显著位点总数：", nrow(significant_sites), "\n")
}

# 创建摘要统计
summary_stats <- data.frame(
  Metric = c("总探针数", 
             paste0("显著探针数 (P ≤ ", format(pvalue_threshold, scientific = TRUE), ")"),
             "染色体数",
             "最小 -log10(P)",
             "最大 -log10(P)",
             "平均 -log10(P)",
             "中位数 -log10(P)",
             "基因组膨胀因子(λ)"),
  Value = c(nrow(plot_data),
            sum(plot_data$significant),
            length(unique(plot_data$CHR_num)),
            round(min(plot_data$logP), 4),
            round(max(plot_data$logP), 4),
            round(mean(plot_data$logP), 4),
            round(median(plot_data$logP), 4),
            round(lambda, 4))
)

write.table(
  summary_stats,
  file = paste0(output_prefix, "_summary_stats.txt"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\n摘要统计已保存：", output_prefix, "_summary_stats.txt\n")
cat("\n分析完成！\n")
