# EWAS 分析流程

## 目录结构

```
project/
├── Snakefile                  # Snakemake 主流程文件
├── config.yaml                # 参数配置文件（用户修改此文件）
├── scripts/                   # 分析脚本目录（将原脚本放在此处）
│   ├── EWAS.R
│   ├── annotation_ewas.py
│   ├── manhattan_plot.R
│   └── cpg_go_kegg.R
├── data/                      # 输入数据
│   ├── beta_matrix.txt
│   ├── sample_info.txt
│   └── cpg_annotation.txt
└── results/                   # 输出结果（自动创建）
    ├── logs/                  # 各步骤日志
    ├── 01_ewas/               # EWAS 原始结果
    ├── 02_annotation/         # 过滤+注释后结果
    ├── 03_plots/              # 曼哈顿图、QQ图
    └── 04_enrichment/         # GO/KEGG 富集结果
```

## 快速开始

**1. 准备环境**
```bash
pip install snakemake
# 确保 R 环境中已安装: CpGassoc, ggplot2, clusterProfiler 等包
# 确保 Python 环境中已安装: pandas
```

**2. 修改配置文件**

打开 `config.yaml`，按实际情况修改输入文件路径、表型列名、协变量等参数。

**3. 预览流程（dry run）**
```bash
snakemake --configfile config.yaml --cores 4 --dryrun
```

**4. 运行完整流程**
```bash
snakemake --configfile config.yaml --cores 4
```

**5. 集群提交（SLURM 示例）**
```bash
snakemake --configfile config.yaml --cores 4 \
    --cluster "sbatch -p normal -c {threads} --mem=32G" \
    --jobs 4
```

## 流程步骤说明

| 步骤 | 规则名 | 脚本 | 说明 |
|------|--------|------|------|
| 1 | `ewas` | `EWAS.R` | CpGassoc EWAS 分析，支持固定/混合效应模型 |
| 2 | `annotate` | `annotation_ewas.py` | 按 P 值/FDR 过滤，添加 CHR/基因等注释 |
| 3 | `manhattan_plot` | `manhattan_plot.R` | 曼哈顿图、QQ 图、染色体分布图 |
| 4 | `enrichment` | `cpg_go_kegg.R` | GO（BP/CC/MF）和 KEGG 富集分析 |

## 常见问题

**只运行某一步骤**
```bash
snakemake --configfile config.yaml results/02_annotation/ewas_annotated.txt
```

**强制重新运行**
```bash
snakemake --configfile config.yaml --forceall --cores 4
```

**查看失败日志**
```bash
cat results/logs/ewas.log
```
