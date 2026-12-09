# STRING 蛋白关联与物理网络：R 使用说明

运行：`Rscript R/05_ppi.R /absolute/path/to/DOR_Insomnia 0.7`。路径参数指向本交付目录。脚本不联网、不扩增邻居；输入缺失会明确停止或跳过对应模块。真实输入尚未准备时，不生成结果占位图。

## 输入约定

| 相对路径 | 必需字段或格式 | 用途 |
|---|---|---|
| `tables/shared_genes.tsv` | `gene`，每行一个人类基因符号；可加 `logFC_DOR`、`logFC_insomnia` | 使用实际分析识别的完整共享基因，保留无互作基因；若实际来自 POI，表头与报告须清楚注明扩展证据 |
| `data/ppi/string_mapping.tsv` | STRING `get_string_ids` 响应 TSV：`queryItem`、`preferredName`，推荐保留 `stringId`、`ncbiTaxonId` | 将基因别名映射到 STRING 首选名；未映射名称不猜测替换。别名映射到同一蛋白时合并蛋白节点，原始基因保留在映射表 |
| `data/ppi/string_network.tsv` | STRING `network` 响应 TSV：`preferredName_A`、`preferredName_B`、`score`；推荐全部证据通道 | **功能关联网络**，须使用 `species=9606`、`network_type=functional`、`add_nodes=0`、`required_score=700` 获取 |
| `data/ppi/string_physical_network.tsv` | 同上 | **物理网络**，必须由 `network_type=physical` 单独请求，不得复制功能网络后改名 |
| `data/ppi/string_enrichment.tsv` | STRING `enrichment` 响应 TSV：`category`、`term`、`description`、`p_value`、`fdr` 等 | 保留服务端返回的多重检验校正，优先使用其 `fdr` |

`score` 可为 API 的 0–1 分数或下载文件的 0–1000 分数，脚本统一至 0–1。默认保留 ≥0.7；不区分方向的同一蛋白对去重时保留最高分。仅保留输入基因对应蛋白之间的边，避免 API 扩增邻居改变研究问题。若网络请求确实没有任何边，应保留正确 TSV 表头，内容为空；脚本将输出全部输入节点及零度数结果。

基因列表来源必须在分析报告中注明：严格共同 DEG、同向共同 DEG、预先指定的 12 基因模块或外部候选集，不能混用。输入只应有 `gene` 必需字段。若来自 POI 扩展数据，推荐不填 `logFC_DOR`，避免把 POI 效应误标为 DOR。只提供基因名时，节点使用中性色；有两组效应值时，上调一致为 NPG 红、下调一致为青、方向相反为绿。

## 富集背景与 FDR

STRING 的默认背景一般是所选物种的蛋白集合。对跨队列表达分析，优先以两队列均检测且通过过滤的基因交集作为可检验背景，并在 API 获取时记录背景参数、版本与全部 URL。若使用默认背景，应在报告中明确说明，并把结果视为探索性注释。

脚本保留 API `fdr`，不对已经筛选返回的显著项再次进行 BH。若输入没有 `fdr` 但有原始 P 值，仅对返回行计算 BH，并明确标记为 `BH over returned terms only`。如果服务端没有返回完整检验族，这种局部 BH 不能声称控制了完整富集分析的 FDR。无显著项时不生成显著富集图。

## 输出与图形

`tables/ppi/` 保存完整输入映射、功能和物理网络边表、全部节点的 degree、可计算时的 betweenness、网络概况、富集结果、运行记录及 R 版本。`figures/ppi/` 保存 PDF 矢量图与 300 dpi PNG：两类网络分别绘制、各自有边节点中前 25 个节点的 degree 图（图注给出保留在完整网络的孤立点数）及最多 20 项 FDR<0.05 富集图。

只使用 R 绘图。Nature 常用 NPG 色值：红 `#E64B35`、青 `#4DBBD5`、绿 `#00A087`、紫 `#8491B4`、蓝 `#3C5488`。网络太大时只显示最强的 1,500 条边并在图内标明，完整边表仍全部保留；超过 60 个节点时仅标注 degree 最高的 25 个节点。节点大小表示该输入网络中的 degree。布局不表示空间距离、调控方向或生物学效应。

若安装了 `igraph`，计算无向、无权、标准化 betweenness，布局使用固定随机种子；置信度不当作最短路径距离。没有 `igraph` 时用 base R 精确计算 degree、绘制圆形布局，betweenness 留 `NA`，不以其他量冒充。

## 解释边界

- STRING 功能关联包括共同功能、共表达、文献、实验和数据库等证据，不等同于直接蛋白结合。
- 物理网络比功能关联更接近物理相互作用，但证据可包含蛋白复合体共成员，仍不能把每条边解释成直接接触。
- `escore` 为实验通道分数，`dscore` 为数据库通道，`tscore` 为文本挖掘通道；某通道为正不等于某一确定实验已经证明直接结合。不能从功能网络中仅筛 `escore>0` 后命名为“直接物理结合网络”。
- degree 与 betweenness 受既有研究密度、数据库覆盖、输入基因集合和阈值影响。中心节点只是候选优先级，不能据此宣称 DOR—失眠共病的因果驱动基因或临床靶点。
- 基因表达变化不等于蛋白丰度或蛋白活化；共享炎症通路富集不能建立卵巢—脑因果方向。

本脚本的格式、阈值过滤、重复边处理、外部节点排除、孤立节点保留及 PDF/PNG 导出已用单独工作目录中的小型测试输入运行验证。测试图不是生物学结果，也不位于交付图目录。

## 严格共享集合为空时的探索模式

只有明确调用 `Rscript R/05_ppi.R ROOT 0.7 --exploratory` 才切换到 `tables/exploratory_ranked_candidates.tsv`，并读取 `data/ppi_exploratory/` 下同名 STRING 文件，另写入 `tables/ppi_exploratory/` 与 `figures/ppi_exploratory/`。所有图标题与运行记录均标记 Exploratory。严格的 `shared_genes.tsv` 保持原状，不会自动回退到候选集，也不会被覆盖。排序候选不一定满足任一疾病的显著性阈值，PPI 关联不能补足其在 DOR 中缺失的差异表达证据。

PDF 和 PNG 之外，系统支持 cairo 时另导出 SVG。脚本会读取同目录 `style.R` 的 DOR/NOR 分组颜色，保持交付材料中的红/青配色一致。

## 颗粒细胞 DOR 与失眠跨队列关联模式

调用 `Rscript R/05_ppi.R ROOT 0.7 --gc-cross-disease`，只读 `tables/shared_GC_insomnia.tsv`，读取 `data/ppi_gc/` 内 STRING 文件，独立保存 `tables/ppi_gc/` 与 `figures/ppi_gc/`。输入集合的双队列差异、方向一致性、conjunction FDR 等统计由其上游分析提供，本脚本不会放宽或重新筛选上游定义的共享集合。

图标题明确写作 `Granulosa DOR-insomnia cross-cohort association`。颗粒细胞 DOR 与 PBMC 失眠来自不同组织及独立人群，该关联不代表同时确诊两病的患者；失眠队列的研究来源混杂持续存在。不能通过这个新增卵巢细胞模型覆盖外周血 DOR 主分析的零共享结果，也不能将 STRING 关联解释为病因。

富集主图只显示 GO Process/Function/Component、KEGG、Reactome（RCTM）、WikiPathways 和 Hallmark 类别，并在标签标明类别；完整返回仍保留其他注释类别。PubMed 文章标题不混入主通路图。

本次GC最终富集已使用11,265个共同可测试基因中成功映射的11,170个唯一STRING蛋白作为背景，来源见 `evidence/string_gc_background_manifest.json`。默认蛋白组背景响应单独保留，不用于最终主图。实际结果与限制见 `tables/ppi_gc/PPI_interpretation_zh.md`。
