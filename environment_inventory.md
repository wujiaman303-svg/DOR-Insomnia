# 本机 R 环境与已有数据盘点

盘点日期：2026-12-07（仅只读检查源目录；未安装软件或修改原稿）。

## R 可用条件

- `/usr/local/bin/Rscript`：R 4.6.1 (2026-06-24)，x86_64。
- 当前 `.libPaths()` 仅包含系统 R library；已装 base/recommended、Matrix 1.7-5、survival 3.8-6 等。未见 Seurat、ggplot2、hdf5r、SingleCellExperiment、edgeR、limma、CellChat、SCENIC、RCTD。
- 可直接用 base R 读取 CSV、汇总 donor/section 结果、进行非参数检验、绘制 PDF/PNG；从 HDF5 原矩阵重新完成单细胞/空间全流程，需要额外 R 包。
- 系统 Python 3.9.6 未装 numpy/scipy/pandas/h5py/scanpy/anndata；可另用应用附带运行时，需主流程确认。
- 任务所在磁盘约 656 GiB 可用。硬件 RAM 查询受 sandbox 限制，未报告未经核实的内存容量。
- R X11 功能不可用（缺少 /opt/X11/lib/libSM.6.dylib）；PDF 与 Quartz PNG 应优先使用，具体导出须实际验证。

## 本地已有数据

源目录：`/Users/mac/Documents/wujiaman's Research/论文/SCI文章原稿/2026初稿/POI-失眠共病/`

|目录|文件数|总大小（十进制 GB）|内容|
|---|---:|---:|---|
|GEO_data|18|0.082|GSE288033 PBMC RNA-seq counts/FPKM；GSE208668 series matrix；预计算差异与特征表|
|snRNA_data|18|0.422|GSE267932 RAW tar；9 个 filtered_feature_bc_matrix.h5；旧 Python 脚本|
|spatial_data|38|0.253|GSE268523 RAW tar；6 个真实 filtered HDF5、组织坐标、缩放因子、HE hires 图像；旧空间结果|
|deep_analysis|36|1.218|76,615 核元信息；20,000 点可视化坐标；NPY/NPZ/h5ad；预计算 marker/DE/score|
|scRNA_data|6|0.014|barcode/UMI 及早期单细胞图表|

逐文件大小和完整来源路径见 `local_data_inventory.csv`。已有原矩阵可缓存复用，仍需线上核对 GEO accession、样本表型、供者对应关系和完整性。

## 样本与可复用结果

- GSE288033 series metadata：POI 32、control 30，PBMC；不是 DOR 临床队列。
- GSE208668 series metadata：insomnia 17、control 25，PBMC；60–80 岁男女混合，需年龄/性别调整及女性敏感性分析。不能直接代表育龄 DOR 女性。
- 原 snRNA 9 HDF5：G1–G5、C3–C6。已有 76,615 核分析只用了 G1–G5、C3、C4、C6；C5 排除依据未在检查的文件中见到。需明确 QC 后的供者纳入标准。
- `deep_analysis/snF_annot.csv`：76,615 行；cell/sample/group/leiden/sig_raw/celltype。
- `deep_analysis/snF_umap_vis.csv`：20,000 行；已有 summary 说明实际为 t-SNE，可视化列却叫 UMAP1/UMAP2；不得据列名标注成 UMAP。
- `spatial_data/spatial_spots.csv` 与 `st_spot_celltype.csv`：13,805 行。`spatial_persample.csv`：6 行、3 POI/3 control；它与 deep_analysis/paper_numbers.json 记录的分切片分数存在版本差异，不能混用。

## 方法一致性检查

- `snRNA_data/run_sn.py` 与 `sn2.py` 的早期代码有 CAP=1500/700 的每样本下采样，不能把它们当作全量 76,615 核分析的可重复代码。
- `spatial_data/st_celltype.py` 用 marker z-score 的 argmax 直接给每个 spot 赋单一类型，不是 NNLS 解卷积。
- `GEO_data/COMORBIDITY_genes_real.csv` 有 415 行，与稿件报告 316 个共享基因不一致，需重新计算阈值和基因映射。
- 细胞数、spot 数不是疾病比较的独立样本数。主要疾病统计使用供者/切片；同供者的核、spot 只作为嵌套观察。
- 原图、原表只作为待核对缓存，不能直接改名后当作新的 DOR 结果。

## 无效下载占位文件

以下 .h5 只有 990 bytes，文件头不是 HDF5，须排除：
- `GSM8292463_CG3.h5`
- `GSM8292464_CG4.h5`
- `GSM8292465_CG5.h5`
