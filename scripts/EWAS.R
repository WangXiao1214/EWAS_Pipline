#!/usr/bin/env Rscript

# ======================================================
# EWAS分析脚本 - 使用CpGassoc包进行表观基因组关联分析
# ======================================================
# 作者: 
# 版本: 2.2
# 描述: 该脚本用于执行EWAS分析，支持自定义表型和协变量
# ======================================================

# ======================================================
# 首先解析命令行参数（在加载包之前）
# ======================================================

# 帮助信息函数
print_help <- function() {
  cat("\n")
  cat("========================================================\n")
  cat("EWAS分析脚本使用说明\n")
  cat("========================================================\n")
  cat("用法:\n")
  cat("  Rscript ewas_analysis.R [参数列表]\n\n")
  cat("必需参数:\n")
  cat("  --beta <file>       甲基化beta矩阵文件路径（行：CpG位点，列：样本）\n")
  cat("  --info <file>       样本信息文件路径（必须包含样本编号列）\n")
  cat("  --pheno <colname>   表型列名（连续性变量）\n\n")
  cat("  --chip <colname>    芯片类型列名（分类变量）\n\n")
  cat("可选参数:\n")
  cat("  --cov <col1,col2>   协变量列名列表，用逗号分隔（默认：无）\n")
  cat("  --sampleid <colname> 样本编号列名（默认：样本编号）\n")
  cat("  --outprefix <prefix> 输出文件前缀（默认：ewas）\n")
  cat("  --na.action <method> 缺失值处理方法:\n")
  cat("                       drop   - 删除有缺失的样本（默认）\n")
  cat("                       median - 连续变量用中位数填充，分类变量用众数填充\n")
  cat("                       mean   - 连续变量用均值填充，分类变量用众数填充\n")
  cat("                       omit   - 只在分析时忽略缺失（CpGassoc自动处理）\n")
  cat("  --help              显示此帮助信息\n\n")
  cat("示例:\n")
  cat("  Rscript ewas_analysis.R \\\n")
  cat("    --beta beta_matrix.txt \\\n")
  cat("    --info sample_info.txt \\\n")
  cat("    --pheno age \\\n")
  cat("    --cov SEX,BMI,group,drink_cat,smoke_cat \\\n")
  cat("    --sampleid '样本编号' \\\n")
  cat("    --na.action median \\\n")
  cat("    --outprefix my_ewas\n\n")
  cat("输入文件格式要求:\n")
  cat("  1. 甲基化矩阵：第一列为TargetID，后续每列为一个样本\n")
  cat("  2. 样本信息：制表符分隔的文本文件，必须包含样本编号列\n")
  cat("  3. 所有协变量和表型需为数值型或因子（分类变量会自动转换）\n")
  cat("========================================================\n")
  cat("\n")
}

# 解析命令行参数函数
parse_args <- function(args) {
  params <- list(
    beta = NULL,
    info = NULL,
    pheno = NULL,
    cov = NULL,
    chip = NULL,
    sampleid = "样本编号",
    outprefix = "ewas",
    na.action = "omit"  # 由CpGassoc自动处理缺失值
  )
  
  i <- 1
  while (i <= length(args)) {
    if (args[i] == "--help") {
      print_help()
      quit(status = 0)
    } else if (args[i] == "--beta") {
      params$beta <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--info") {
      params$info <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--pheno") {
      params$pheno <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--cov") {
      params$cov <- strsplit(args[i + 1], ",")[[1]]
      i <- i + 2
    } else if (args[i] == "--chip") {
      params$chip <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--sampleid") {
      params$sampleid <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--outprefix") {
      params$outprefix <- args[i + 1]
      i <- i + 2
    } else if (args[i] == "--na.action") {
      params$na.action <- args[i + 1]
      if (!params$na.action %in% c("drop", "median", "mean", "omit")) {
        stop("错误: --na.action 必须是 drop, median, mean, 或 omit")
      }
      i <- i + 2
    } else {
      stop(paste("未知参数:", args[i]))
    }
  }
  
  # 检查必需参数
  if (is.null(params$beta)) {
    stop("错误: 必须提供 --beta 参数")
  }
  if (is.null(params$info)) {
    stop("错误: 必须提供 --info 参数")
  }
  if (is.null(params$pheno)) {
    stop("错误: 必须提供 --pheno 参数")
  }
  
  return(params)
}

# 获取命令行参数
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  print_help()
  quit(status = 1)
}

# 解析参数
params <- parse_args(args)

# ======================================================
# 现在加载所需的包
# ======================================================

suppressPackageStartupMessages({
  library(data.table)   # 快速读取数据
  library(CpGassoc)     # EWAS分析
  library(tidyverse)    # 数据处理
})

# ======================================================
# 缺失值处理函数
# ======================================================

handle_missing_values <- function(data, pheno_col, cov_cols, method = "drop") {
  
  cat("\n    缺失值处理方法: ", method, "\n")
  
  # 检查各列的缺失情况
  na_summary <- data.frame(
    Variable = c(pheno_col, cov_cols),
    Missing = c(sum(is.na(data[[pheno_col]])), 
                sapply(data[cov_cols], function(x) sum(is.na(x)))),
    stringsAsFactors = FALSE
  )
  
  for (i in 1:nrow(na_summary)) {
    if (na_summary$Missing[i] > 0) {
      cat("      变量 '", na_summary$Variable[i], "' 有 ", 
          na_summary$Missing[i], " 个缺失值", sep = "")
      cat(" (", round(na_summary$Missing[i]/nrow(data)*100, 1), "%)\n", sep = "")
    }
  }
  
  if (method == "drop") {
    # 方法1：删除有缺失的样本
    complete_idx <- complete.cases(data[c(pheno_col, cov_cols)])
    data <- data[complete_idx, ]
    cat("    删除了", sum(!complete_idx), "个有缺失的样本\n")
    
  } else if (method %in% c("median", "mean")) {
    # 方法2：填充缺失值
    for (col in c(pheno_col, cov_cols)) {
      if (any(is.na(data[[col]]))) {
        if (is.numeric(data[[col]])) {
          # 连续变量：用中位数或均值填充
          if (method == "median") {
            fill_value <- median(data[[col]], na.rm = TRUE)
          } else {
            fill_value <- mean(data[[col]], na.rm = TRUE)
          }
          data[[col]][is.na(data[[col]])] <- fill_value
          cat("    变量 '", col, "' 的缺失值用 ", method, " (", 
              round(fill_value, 2), ") 填充\n", sep = "")
        } else {
          # 分类变量：用众数填充
          freq_table <- table(data[[col]])
          fill_value <- names(freq_table)[which.max(freq_table)]
          data[[col]][is.na(data[[col]])] <- fill_value
          cat("    变量 '", col, "' 的缺失值用众数 ('", fill_value, "') 填充\n", sep = "")
        }
      }
    }
    
  } else if (method == "omit") {
    # 方法3：不处理，让CpGassoc自动处理
    cat("    保留缺失值，由CpGassoc在分析时自动处理\n")
  }
  
  return(data)
}

# ======================================================
# 主函数
# ======================================================

main <- function(params) {
  
  cat("\n========================================================\n")
  cat("EWAS分析开始\n")
  cat("========================================================\n")
  cat("参数设置:\n")
  cat("  甲基化数据 (--beta): ", params$beta, "\n")
  cat("  样本信息 (--info): ", params$info, "\n")
  cat("  表型列 (--pheno): ", params$pheno, "\n")
  cat("  协变量列 (--cov): ", paste(params$cov, collapse = ", "), "\n")
  cat("  芯片类型列 (--chip): ", params$chip, "\n")
  cat("  样本编号列 (--sampleid): ", params$sampleid, "\n")
  cat("  缺失值处理 (--na.action): ", params$na.action, "\n")
  cat("  输出前缀 (--outprefix): ", params$outprefix, "\n")
  cat("========================================================\n\n")
  
  # ======================================================
  # 1. 读取数据（使用data.table加速）
  # ======================================================
  
  cat("[1/6] 读取甲基化数据 (使用data.table)...\n")
  start_time <- Sys.time()
  
  # 使用fread快速读取
  input_data <- fread(
    params$beta,
    header = TRUE,
    sep = "\t",
    data.table = FALSE,
    showProgress = T
  )
  
  # 设置行名
  rownames(input_data) <- input_data$TargetID
  input_data$TargetID <- NULL
  
  cat("    甲基化数据维度:", nrow(input_data), "CpG位点 x", 
      ncol(input_data), "样本\n")
  cat("    读取耗时:", round(difftime(Sys.time(), start_time, units = "secs"), 2), "秒\n")
  
  cat("[2/6] 读取样本信息...\n")
  sample_info <- fread(
    params$info,
    header = TRUE,
    sep = "\t",
    data.table = FALSE
  )
  cat("    样本信息维度:", nrow(sample_info), "行 x", 
      ncol(sample_info), "列\n")
  
  # ======================================================
  # 2. 样本一致性检查
  # ======================================================
  
  cat("[3/6] 样本一致性检查...\n")
  
  meth_sample <- colnames(input_data)
  
  # 检查样本编号列是否存在
  if (!params$sampleid %in% colnames(sample_info)) {
    stop("错误: 样本信息文件中不存在列 '", params$sampleid, "'\n",
         "可用列: ", paste(colnames(sample_info), collapse = ", "))
  }
  
  pheno_sample <- sample_info[[params$sampleid]]
  
  # 取交集样本
  common_sample <- intersect(meth_sample, pheno_sample)
  
  cat("    甲基化样本数:", length(meth_sample), "\n")
  cat("    表型样本数:", length(pheno_sample), "\n")
  cat("    共同样本数:", length(common_sample), "\n")
  
  if (length(common_sample) < 5) {
    stop("错误: 样本交集过少，请检查样本ID是否一致")
  }
  
  # 子集 + 强制顺序一致
  input_data <- input_data[, common_sample, drop = FALSE]
  
  sample_info <- sample_info %>%
    filter(!!sym(params$sampleid) %in% common_sample) %>%
    arrange(match(!!sym(params$sampleid), common_sample))
  
  # 最终一致性校验
  stopifnot(all(colnames(input_data) == sample_info[[params$sampleid]]))
  
  cat("    样本顺序完全一致\n")
  
  # ======================================================
  # 3. 构建表型和协变量
  # ======================================================
  
  cat("[4/6] 构建表型和协变量...\n")
  
  # 检查表型列是否存在
  if (!params$pheno %in% colnames(sample_info)) {
    stop("错误: 样本信息文件中不存在表型列 '", params$pheno, "'\n",
         "可用列: ", paste(colnames(sample_info), collapse = ", "))
  }
  
  # 检查协变量列是否存在
  if (!is.null(params$cov)) {
    missing_covars <- setdiff(params$cov, colnames(sample_info))
    if (length(missing_covars) > 0) {
      stop("错误: 样本信息文件中不存在以下协变量列: ", 
           paste(missing_covars, collapse = ", "))
    }
  }
  
  # 处理缺失值
  all_vars <- c(params$pheno, params$cov)
  sample_info_processed <- handle_missing_values(
    sample_info, 
    params$pheno, 
    params$cov, 
    params$na.action
  )
  
  # 提取表型
  pheno <- sample_info_processed[[params$pheno]]

  # 构建协变量数据框
  covar <- NULL
  if (!is.null(params$cov)) {
    covar_list <- list()
    for (cov in params$cov) {
      col_data <- sample_info_processed[[cov]]
      # 如果是字符型，转换为因子
      if (is.character(col_data)) {
        col_data <- as.factor(col_data)
      }
      covar_list[[cov]] <- col_data
    }
    covar <- as.data.frame(covar_list)
  }
  
  # 对于"omit"模式，我们需要记录哪些样本有缺失，但保留它们
  if (params$na.action == "omit") {
    # 找出有缺失的样本，但只警告不删除
    na_samples <- !complete.cases(cbind(pheno, covar))
    if (sum(na_samples) > 0) {
      cat("    警告: 有", sum(na_samples), "个样本存在缺失值，",
          "CpGassoc将自动排除这些样本\n")
    }
  } else {
    # 对于其他模式，我们已经处理了缺失值，所以应该没有缺失了
    # 但保险起见，再检查一次
    na_check <- complete.cases(cbind(pheno, covar))
    if (!all(na_check)) {
      cat("    警告: 仍有", sum(!na_check), "个样本存在未处理的缺失值，将被排除\n")
      input_data <- input_data[, na_check, drop = FALSE]
      pheno <- pheno[na_check]
      if (!is.null(covar)) {
        covar <- covar[na_check, , drop = FALSE]
      }
    }
  }
  
  cat("    最终用于EWAS的样本数:", length(pheno), "\n")
  
  # 输出变量统计信息
  cat("\n    表型 '", params$pheno, "' 统计:\n", sep = "")
  cat("      范围:", min(pheno, na.rm = TRUE), "-", 
      max(pheno, na.rm = TRUE), "\n")
  cat("      均值:", mean(pheno, na.rm = TRUE), "\n")
  cat("      标准差:", sd(pheno, na.rm = TRUE), "\n")
  
  if (!is.null(covar)) {
    cat("\n    协变量统计:\n")
    for (col in names(covar)) {
      if (is.factor(covar[[col]])) {
        cat("      ", col, ": ", paste(levels(covar[[col]]), collapse = "/"), 
            " (", length(unique(covar[[col]])), "个水平)\n", sep = "")
        # 显示频数分布
        freq <- table(covar[[col]])
        cat("        分布:", paste(names(freq), freq, sep = "=", collapse = ", "), "\n")
      } else {
        cat("      ", col, ": 范围 ", min(covar[[col]], na.rm = TRUE), "-", 
            max(covar[[col]], na.rm = TRUE), 
            ", 均值", round(mean(covar[[col]], na.rm = TRUE), 2), 
            ", 缺失", sum(is.na(covar[[col]])), "\n", sep = "")
      }
    }
  }
  
  # ======================================================
  # 4. EWAS分析
  # ======================================================
  
  cat("\n[5/6] 执行EWAS分析...\n")
  cat("    正在计算", nrow(input_data), "个CpG位点...\n")
  
  start_time <- Sys.time()
  

  # 在 EWAS 分析部分，改进芯片参数的处理
  if (!is.null(params$chip)) {
    # 提取芯片类型
    chip <- sample_info_processed[[params$chip]]
    
    # 检查芯片类型变量
    cat("    芯片类型变量 '", params$chip, "':\n", sep = "")
    cat("      类型:", class(chip), "\n")
    cat("      水平数:", length(unique(chip[!is.na(chip)])), "\n")
    

    # 如果是字符型，转换为因子（虽然CpGassoc可能自动处理）
    if (is.character(chip)) {
      chip <- as.factor(chip)
      cat("      已将字符型转换为因子\n")
    }
    
    # CpGassoc会自动处理缺失值（使用complete.cases）
    cat("    正在使用混合效应模型（芯片类型作为随机效应）...\n")
    result <- cpg.assoc(
      beta.val = input_data, 
      indep = pheno, 
      covariates = covar, 
      large.data = FALSE,
      chip.id = chip,
      random = TRUE
    )
  } else {
    cat("    正在使用固定效应模型...\n")
    result <- cpg.assoc(
      beta.val = input_data, 
      indep = pheno, 
      covariates = covar,
      large.data = TRUE
    )
  }
  
  end_time <- Sys.time()

 png("QQ_plot.png", width = 800, height = 800)
 plot(result)
 dev.off()

  cat("    分析完成，耗时:", round(difftime(end_time, start_time, units = "mins"), 2), "分钟\n")
  
  # ======================================================
  # 5. 输出结果
  # ======================================================
  
  cat("[6/6] 保存结果...\n")
  
  ewas_res <- result$results
  ewas_res <- ewas_res[order(ewas_res$P.value), ]
  
  # 得到CpG的id
  ewas_coeff <- result$coefficients %>% 
    mutate(CPG.Labels = row.names(.))
  
 
  ewas_allresult <- left_join(ewas_coeff[c("CPG.Labels", "adj.intercept", "effect.size", "std.error")],
                        ewas_res[c("CPG.Labels", "T.statistic", "P.value", "FDR")],
                        by = "CPG.Labels")

  # 保存主要结果
  out_file_main <- paste0(params$outprefix, "_result.txt")
  fwrite(
    as.data.table(ewas_res),
    file = out_file_main,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  cat("    结果保存至:", out_file_main, "\n")
  
  # 保存系数
  if (!is.null(result$coefficients)) {
    out_file_coef <- paste0(params$outprefix, "_coefficients.txt")
    fwrite(
      as.data.table(ewas_coeff),
      file = out_file_coef,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    cat("    系数保存至:", out_file_coef, "\n")
    
    out_file_allresult <- paste0(params$outprefix, "_allResult.txt")
    fwrite(
      as.data.table(ewas_allresult),
      file = out_file_allresult,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    cat("    最终结果保存至:", out_file_allresult, "\n")
    
  }
  
  # 保存摘要
  sink(paste0(params$outprefix, "_summary.txt"))
  print(summary(result))
  sink()
  cat("    摘要保存至:", paste0(params$outprefix, "_summary.txt"), "\n")
  
  # 输出基本统计
  cat("\n========================================================\n")
  cat("分析完成！结果摘要:\n")
  cat("  总CpG位点数:", nrow(ewas_res), "\n")
  cat("  显著位点 (P < 1e-5):", sum(ewas_res$P.value < 1e-5), "\n")
  cat("  显著位点 (FDR < 0.05):", sum(ewas_res$FDR < 0.05, na.rm = TRUE), "\n")
  cat("  最显著CpG位点:", ewas_res$CPG.Labels[1], 
      "(P =", format(ewas_res$P.value[1], scientific = TRUE), ")\n")
  cat("========================================================\n")
}

# ======================================================
# 运行主函数
# ======================================================

main(params)

