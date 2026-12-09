# 实际 bulk 分析：方法、结果与使用限制

运行：`Rscript R/01_bulk.R ROOT`。`ROOT` 指本交付目录。脚本使用本机工作目录中的 R 包库或环境变量 `DOR_R_LIB`，不自行联网安装软件。绘图由 R/ggplot2 完成，使用白底与 Nature 常用 NPG 红/青配色，导出矢量 PDF 和 300 dpi PNG。

## 已运行结果

| 队列 | 病例/对照 | 测试条目 | BH FDR<0.05 且绝对 log2FC≥0.5 |
|---|---:|---:|---:|
| GSE315266：DOR 与正常卵巢储备 | 10/10 | 10,686 | 0 |
| GSE208668：失眠与对照，年龄/性别/BMI 调整 | 17/25 | 17,184 | 5,209 |
| GSE208668：仅女性，年龄/BMI 调整 | 11/13 | 17,184 | 4,997 |

两队列共同可测试背景为 8,449 个符号；严格共享 DEG 为 **0**。结果没有通过降低显著性标准改变。严格 `tables/shared_genes.tsv` 是保留字段名的空表；`tables/concordant_shared_genes.tsv` 同样为空。零个严格共享 DEG 不证明不存在共病机制，而是说明当前数据与预先定义的分析不能建立显著的共享差异基因集合。

另行保存的 `tables/exploratory_ranked_candidates.tsv` 为共同背景中方向一致、按两队列绝对 moderated t 排名和选择的前 100 个候选。这些是探索性假说，可能不满足任一疾病的显著性或效应阈值；不能替换严格共享集合。对其进行 STRING、单细胞表达定位或空间定位时，图标题与报告必须保留“Exploratory/探索性”。

## 数据处理

DOR 文件为 `GSE315266_Processed_data_files.txt.gz` 的 FPKM。过滤要求 FPKM≥1 出现在全部样本至少 20%（4例）中；以官方 HGNC complete set 派生的 `ensembl_hgnc_verified.tsv` 匹配 Ensembl ID，并限制为当前 Approved 符号。排除缺失、多义或仍为 ENSG 的未解析符号，重复符号选择全部样本总体平均表达最高的条目，再取 `log2(FPKM+1)`。差异分析使用 limma、`eBayes(trend=TRUE)`、模型 `~group`。不将 FPKM 输入 DESeq2，不伪造原始计数。此处 logFC 为 log2(FPKM+1) 的组间均值差；低表达下受伪计数影响，并非严格的平均 FPKM 比值。

ENSG 映射采用官方 HGNC complete set，共45,601个 Approved 符号，4个存在多个符号的 Ensembl ID 被排除，不猜测多义对应。下载来源、校验和及获取信息见 `data/bulk/hgnc_provenance.json`。旧本地 `ensg2symbol.tsv` 仍随原始材料保存，但不用于主分析。完整过滤与映射状态保存在 `tables/DOR_gene_mapping_audit.tsv`。去重与变异过滤后主分析测试10,686个基因。

失眠文件为 `GSE208668_series_matrix.txt.gz`；读取其真实样本元数据及官方 family SOFT 中的 GPL10904 注释表。官方平台标为 gene-symbol，采用其 `ID→ORF` 关系，不猜测 Illumina probe 转换。GEO 明示经分位数归一化并 log2 转换，输入分位数与此一致，因此不二次取对数或再次分位数归一化。重复符号取平均 log 表达。模型为 `~age+sex+BMI+group`；女性敏感性为 `~age+BMI+group`。BH 校正分别在每个队列全部可测试条目内执行。

GPL10904 原始33,210个平台条目中，只对17,185条与当前HGNC Approved符号**精确匹配**的条目进行主分析；排除16,025条旧内部标签、旧别名或未匹配条目，没有擅自猜测别名。去掉1条零方差后测试17,184个基因，BH检验族因此明确为该主分析宇宙。原先使用整个旧平台注释的结果另存 `tables/sensitivity_legacy_annotation/`，该敏感性同样未得到显著DOR基因或严格共享集合，不应与主分析混用。主分析的所有跨队列背景与候选排名均已按官方HGNC重算并冻结。

## 关键限制

GSE208668 的17例失眠来自 Behavioral Treatment of Insomnia in Aging 研究，25例对照来自 SHARE 研究。疾病与研究来源完全一致，`~group+study_origin` 设计矩阵只有2阶、3列，无法同时识别疾病和来源效应。年龄、性别、BMI调整及女性敏感性均不能消除这一结构性混杂，不能称为“批次校正后的纯失眠效应”。大批显著条目可能包含来源差异；原始强度数据已丢失，无法从原始数据重新处理来解除该问题。

该失眠队列为60–80岁老年人，DOR来源队列为40岁以下不孕女性。两个疾病队列不是同一批同时诊断DOR和失眠的患者。DOR为外周血，失眠为PBMC，细胞组成与分离流程也不同。因此结果只能用于跨队列表达假说，不能确证育龄女性真实共病，也不能建立卵巢—脑因果轴。

本分析不报告发现队列上的分类ROC、完美AUC或未经嵌套交叉验证的机器学习性能。

## 输出与验证

`tables/DOR_DE.tsv`、`insomnia_DE.tsv` 和 `insomnia_female_sensitivity_DE.tsv` 保存完整效应、原始P值、BH FDR及固定阈值状态；`common_background.txt` 保存共同可测试背景。`bulk_processed_objects.rds` 保存实际预处理表达矩阵与严格共享表，供后续透明复用。原始与模型元数据、设计矩阵、混杂列联表、输入分位数、R版本和分析记录均保留。

`tables/bulk_statistical_QA.tsv` 中17项独立检查全部通过：样本顺序、DOR系数与实际均值差、BH重算、三个模型阈值、唯一符号、独立线性模型对PROK2的协变量与女性系数、严格共享交集、共同背景及来源混杂。已目视检查主要火山图与跨队列效应图。DOR的FDR大多接近1，故其以FDR为纵轴的火山图呈底部水平分布，这反映实际结果。
