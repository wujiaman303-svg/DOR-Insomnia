# 颗粒细胞 DOR—失眠跨队列蛋白关联：实际结果

本分析对应26个方向一致且同时满足上游双队列 FDR、效应阈值和 conjunction FDR 条件的基因。它是在血液 DOR 分析未得到显著共享基因后开展的探索性组织分析，不能代表同一患者同时发生 DOR 与失眠。

## 网络

使用 STRING 12.5 人类数据库，最低综合置信度0.7，不添加额外邻居。

| 网络 | 输入蛋白 | 保留边 | 孤立蛋白 |
|---|---:|---:|---:|
| 功能关联 | 26 | 5 | 20 |
| 物理网络关联 | 26 | 1 | 24 |

功能网络的一个小连通组包含 HMGCR、INSIG1、FDPS 和 FDFT1，另有 THY1—SNCG 关联。物理网络保留的一条关联为 HMGCR—INSIG1，STRING score=0.999。其余蛋白保留在完整网络与节点表中，不因没有数据库边而删除。

该网络整体稀疏，不能描述为大规模增强的共病互作网络。HMGCR在这个特定输入集合中的相对中心性可用于形成候选假说，不能证明其为疾病驱动节点。

## 基于共同可检测背景的富集

背景为颗粒细胞 DOR 和失眠两队列共同可测试的11,265个当前 HGNC Approved 基因，其中11,170个唯一 STRING 蛋白ID成功映射。富集使用该实际映射背景，保留 STRING 服务端返回的FDR，不对仅返回的显著条目重新计算BH。来源见 `evidence/string_gc_background_manifest.json`。默认整个人类蛋白组背景的旧响应另存，未用于最终主图。

最终响应中有19个GO/通路/Hallmark条目满足FDR<0.05，代表性结果为：

| 条目 | 来源 | STRING FDR |
|---|---|---:|
| SREBP signaling | WikiPathways | 0.00025 |
| Cholesterol homeostasis | Hallmark | 0.00080 |
| Cholesterol biosynthesis pathway | WikiPathways | 0.00099 |
| Mevalonate arm of cholesterol biosynthesis pathway | WikiPathways | 0.00099 |
| MTORC1 signaling | Hallmark | 0.00130 |
| Ferroptosis | WikiPathways | 0.00150 |
| Cholesterol biosynthetic process | GO Biological Process | 0.00330 |

多个条目共享同一小组脂代谢相关基因，不能视为19条独立机制的证据。主图限制在GO、KEGG、Reactome、WikiPathways和Hallmark等功能注释类别；PubMed文章标题没有混入主通路图，完整API返回仍保留。

## 可用于结果段落的审慎表述

“在颗粒细胞DOR与PBMC失眠独立队列间识别的26个严格同向关联基因中，STRING高置信功能网络包含5条关联，形成以HMGCR、INSIG1、FDPS和FDFT1为成员的脂代谢相关小模块。物理网络仅保留HMGCR—INSIG1一条关联。以两队列共同可测试且可映射的蛋白作为背景，功能富集主要涉及SREBP信号、胆固醇稳态与生物合成。该结果支持进一步评估脂代谢相关假说，但不能确证实际DOR—失眠共病患者的特异机制。”

## 解释与验证范围

STRING功能关联不等于直接结合；物理网络也可能包含复合体共成员证据，实验通道分数不自动等于直接结合验证。基因表达不等于蛋白丰度或活化。失眠组与研究来源完全混杂，且人群年龄、组织及处理方式与DOR队列不同，该限制不会因PPI或富集分析而消失。

本次结果不能照搬原稿的PROK2炎症主轴、细胞通讯增强或卵巢—脑因果结论。若要检验真实结合、共病特异性或因果方向，需要独立蛋白证据、双表型临床队列或适当实验验证。

所有图使用R绘制并导出PDF、SVG和300dpi PNG。网络和富集图已经目视检查；10项实际数据QA检查通过，详情见 `PPI_QA.tsv`。Degree图只展示有边节点，图注说明所有孤立蛋白仍保留在完整网络和节点表中。
