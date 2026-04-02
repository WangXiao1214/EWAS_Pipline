# ============================================================
# EWAS 分析 Snakemake 流程
# 流程说明：
#   Step 1: EWAS 分析（EWAS.R）
#   Step 2: 结果注释与过滤（annotation_ewas.py）
#   Step 3: 曼哈顿图 & QQ图（manhattan_plot.R）
#   Step 4: 火山图（volcano_plot.R）
#   Step 5: GO/KEGG 富集分析（cpg_go_kegg.R）
#
# 运行方式：
#   snakemake --configfile config.yaml --cores 4
#   snakemake --configfile config.yaml --cores 4 --dryrun   # 预览流程
# ============================================================

import os

# ------------------------------------------------------------
# 从配置文件读取参数
# ------------------------------------------------------------

SCRIPT_DIR = workflow.basedir + "/scripts"

BASE_DIR     = config["output"]["base_dir"]
RSCRIPT      = config["software"]["rscript"]
PYTHON       = config["software"]["python"]

# 输入文件
BETA         = config["input"]["beta_matrix"]
SAMPLE_INFO  = config["input"]["sample_info"]
ANNOTATION   = config["input"]["annotation"]

# EWAS 参数
PHENO        = config["ewas"]["pheno"]
SAMPLE_ID    = config["ewas"]["sample_id_col"]
COVARIATES   = config["ewas"]["covariates"]
CHIP_COL     = config["ewas"]["chip_col"]
NA_ACTION    = config["ewas"]["na_action"]
EWAS_PREFIX  = config["ewas"]["out_prefix"]

# 注释过滤参数
ANN_PVAL     = config["annotation"]["pvalue_threshold"]
ANN_FDR      = config["annotation"]["fdr_threshold"]
ANN_SEP      = config["annotation"]["sep"]
ANN_P_COL    = config["annotation"]["p_col"]
ANN_FDR_COL  = config["annotation"]["fdr_col"]
ANN_PROBE    = config["annotation"]["probe_col"]

# 曼哈顿图参数
MAN_PVAL     = config["manhattan"]["pvalue_threshold"]

# 火山图参数
VOL_PVAL     = config["volcano"]["pvalue_threshold"]
VOL_EFFECT   = config["volcano"]["effect_threshold"]

# 富集分析参数
ENR_PVAL     = config["enrichment"]["pvalue_threshold"]
ENR_FDR      = config["enrichment"]["fdr_threshold"]
ENR_EFFECT   = config["enrichment"]["effect_threshold"]

# ------------------------------------------------------------
# 路径定义（统一在此管理）
# ------------------------------------------------------------

# 各步骤输出子目录
EWAS_DIR     = os.path.join(BASE_DIR, "01_ewas")
ANN_DIR      = os.path.join(BASE_DIR, "02_annotation")
PLOT_DIR     = os.path.join(BASE_DIR, "03_plots")
ENR_DIR      = os.path.join(BASE_DIR, "04_enrichment")

# 关键中间文件路径
EWAS_RESULT      = os.path.join(EWAS_DIR, f"{EWAS_PREFIX}_allResult.txt")
ANNOTATED_RESULT = os.path.join(ANN_DIR, f"{EWAS_PREFIX}_annotated.txt")
PLOT_PREFIX      = os.path.join(PLOT_DIR, EWAS_PREFIX)
ENR_PREFIX       = os.path.join(ENR_DIR, EWAS_PREFIX)

# ------------------------------------------------------------
# 目标规则：定义最终输出文件
# ------------------------------------------------------------

rule all:
    input:
        # Step 1: EWAS 输出
        EWAS_RESULT,
        # Step 2: 注释输出
        ANNOTATED_RESULT,
        # Step 3: 曼哈顿图输出
        PLOT_PREFIX + "_manhattan.png",
        PLOT_PREFIX + "_qqplot.png",
        # Step 4: 火山图输出
        PLOT_PREFIX + "_volcano.png",
        PLOT_PREFIX + "_volcano.pdf",
        # Step 5: 富集分析输出（分析报告作为代表性输出）
        ENR_PREFIX + "_analysis_report.txt"


# ------------------------------------------------------------
# Step 1: EWAS 分析
# ------------------------------------------------------------

rule ewas:
    """
    使用 CpGassoc 包进行表观基因组关联分析
    输入: beta矩阵 + 样本信息
    输出: EWAS结果（含P值、FDR、效应值等）
    """
    input:
        beta   = BETA,
        info   = SAMPLE_INFO
    output:
        result  = EWAS_RESULT,
        summary = os.path.join(EWAS_DIR, f"{EWAS_PREFIX}_summary.txt")
    log:
        os.path.join(BASE_DIR, "logs", "ewas.log")
    params:
        outprefix  = os.path.join(EWAS_DIR, EWAS_PREFIX),
        pheno      = PHENO,
        sample_id  = SAMPLE_ID,
        covariates = COVARIATES,
        chip_col   = CHIP_COL,
        na_action  = NA_ACTION,
    threads: 8
    resources:
        mem_gb=32
    shell:
        """
        mkdir -p {EWAS_DIR} $(dirname {log})

        {RSCRIPT} {SCRIPT_DIR}/EWAS.R \
            --beta        "{input.beta}"         \
            --info        "{input.info}"         \
            --pheno       "{params.pheno}"       \
            --na.action   "{params.na_action}"   \
            --outprefix   "{params.outprefix}"   \
            $([ -n "{params.covariates}" ] && echo "--cov {params.covariates}") \
            $([ -n "{params.chip_col}"   ] && echo "--chip {params.chip_col}") \
            $([ -n "{params.sample_id}"  ] && echo "--sampleid {params.sample_id}") \
            > {log} 2>&1
        """


# ------------------------------------------------------------
# Step 2: EWAS 结果注释与过滤
# ------------------------------------------------------------

rule annotate:
    """
    根据P值/FDR阈值过滤EWAS结果，并添加CpG探针注释
    输入: EWAS原始结果 + 注释文件
    输出: 过滤并注释后的结果
    """
    input:
        ewas_result = EWAS_RESULT,
        annotation  = ANNOTATION
    output:
        annotated = ANNOTATED_RESULT
    log:
        os.path.join(BASE_DIR, "logs", "annotate.log")
    params:
        pvalue    = ANN_PVAL,
        fdr       = ANN_FDR,
        sep       = ANN_SEP,
        p_col     = ANN_P_COL,
        fdr_col   = ANN_FDR_COL,
        probe_col = ANN_PROBE
    threads: 1
    resources:
        mem_gb=10
    shell:
        """
        mkdir -p {ANN_DIR}

        {PYTHON} {SCRIPT_DIR}/annotation_ewas.py \
            "{input.ewas_result}"  \
            "{input.annotation}"   \
            "{output.annotated}"   \
            -p {params.pvalue}     \
            -f {params.fdr}        \
            --sep $'{params.sep}'  \
            --p-col   "{params.p_col}"     \
            --fdr-col "{params.fdr_col}"   \
            --probe-col "{params.probe_col}" \
            > {log} 2>&1
        """


# ------------------------------------------------------------
# Step 3: 曼哈顿图 & QQ图
# ------------------------------------------------------------

rule manhattan_plot:
    """
    基于注释后的EWAS结果绘制曼哈顿图、QQ图及染色体分布图
    输入: 注释后结果（含 CHR, MAPINFO, P.value 等列）
    输出: 多张图（PNG + PDF）及显著位点列表
    """
    input:
        annotated = ANNOTATED_RESULT
    output:
        manhattan = PLOT_PREFIX + "_manhattan.png",
        qqplot    = PLOT_PREFIX + "_qqplot.png"
    log:
        os.path.join(BASE_DIR, "logs", "manhattan.log")
    params:
        pvalue_threshold = MAN_PVAL,
        output_prefix    = PLOT_PREFIX
    threads: 1
    resources:
        mem_gb=5
    shell:
        """
        mkdir -p {PLOT_DIR}

        {RSCRIPT} {SCRIPT_DIR}/manhattan_plot.R \
            "{input.annotated}"        \
            {params.pvalue_threshold}  \
            "{params.output_prefix}"   \
            > {log} 2>&1
        """


# ------------------------------------------------------------
# Step 4: 火山图
# ------------------------------------------------------------

rule volcano_plot:
    """
    基于注释后的EWAS结果绘制火山图
    输入: 注释后结果（含 P.value, effect.size, CPG.Labels 列）
    输出: 火山图（PNG + PDF）及显著上调/下调位点列表
    """
    input:
        annotated = ANNOTATED_RESULT
    output:
        png = PLOT_PREFIX + "_volcano.png",
        pdf = PLOT_PREFIX + "_volcano.pdf"
    log:
        os.path.join(BASE_DIR, "logs", "volcano.log")
    params:
        pvalue_threshold = VOL_PVAL,
        effect_threshold = VOL_EFFECT,
        output_prefix    = PLOT_PREFIX
    threads: 1
    resources:
        mem_gb=5
    shell:
        """
        mkdir -p {PLOT_DIR}

        {RSCRIPT} {SCRIPT_DIR}/volcano_plot.R \
            "{input.annotated}"        \
            {params.pvalue_threshold}  \
            {params.effect_threshold}  \
            "{params.output_prefix}"   \
            > {log} 2>&1
        """


# ------------------------------------------------------------
# Step 5: GO/KEGG 富集分析
# ------------------------------------------------------------

rule enrichment:
    """
    对显著CpG位点对应的基因进行GO（BP/CC/MF）和KEGG富集分析
    输入: 注释后的EWAS结果（含 gene 列）
    输出: 富集结果表格 + 可视化图表 + 分析报告
    """
    input:
        annotated = ANNOTATED_RESULT
    output:
        report = ENR_PREFIX + "_analysis_report.txt"
    log:
        os.path.join(BASE_DIR, "logs", "enrichment.log")
    params:
        output_prefix = ENR_PREFIX,
        pvalue_threshold = ENR_PVAL,
        fdr_threshold    = ENR_FDR,
        effect_threshold = ENR_EFFECT
    threads: 6
    resources:
        mem_gb=16
    shell:
        """
        mkdir -p {ENR_DIR}

        {RSCRIPT} {SCRIPT_DIR}/cpg_go_kegg.R \
            "{input.annotated}"         \
            "{params.output_prefix}"    \
            {params.pvalue_threshold}   \
            {params.fdr_threshold}      \
            {params.effect_threshold}   \
            > {log} 2>&1
        """
