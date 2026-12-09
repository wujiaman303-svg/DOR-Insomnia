# DOR–失眠数据库检索与适配报告

检索日期：2026-12-07。调用本机 `nature-academic-search` 的多来源检索流程；该 skill 的 MCP 服务未挂载，采用其公开 API 降级路线，并直接查询 NCBI GEO、PubMed、Europe PMC。原始响应存于 `evidence/`，逐条用途与限制见 `dataset_registry.tsv`；样本级信息见 `sample_manifest.tsv`；补充文件 URL 见 `supplementary_manifest.tsv`。这些文件是数据审计记录，不能替代新分析结果。

## 推荐构成

| 层次 | 数据集 | 经 GEO 元数据核实的设计 | 本文可承担的用途 |
|---|---|---|---|
| DOR 主发现 | [GSE315266](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315266) | 20 名 <40 岁不孕女性的外周血 RNA-seq；10 DOR / 10 NOR | DOR 血液差异表达与失眠基因程序的比较；GEO 写 blood，不能擅自改称 PBMC |
| 临床失眠比较 | [GSE208668](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208668) | PBMC；17 失眠 / 25 无失眠；60–80 岁，男女混合 | 独立疾病间转录程序比较；年龄、性别与来源研究混杂需明确 |
| DOR 组织验证 | [GSE286918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286918) | 颗粒细胞 RNA-seq；116 GSM，62 DOR / 54 NOR；<35 与 ≥35 岁 | 可用计数矩阵在年龄分层/调整后验证组织方向；GSM 数不自动等于已核实独立受试者数 |
| DOR 组织验证 | [GSE274832](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274832) | 年轻女性颗粒细胞；3 DOR / 3 NOR RNA-seq | 小样本独立组织验证；临床总人数72/75不能写成RNA-seq样本量 |
| DOR 组织验证 | [GSE193136](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193136) | 6 DOR / 6 NOR 颗粒细胞；mRNA/lncRNA，处理后 FPKM；有年龄信息 | 调整年龄后验证；FPKM 不用于 DESeq2/edgeR 原始计数模型 |
| DOR 组织验证 | [GSE232306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232306) | 高龄女性颗粒细胞；6 DOR / 6 NOR；FPKM XLSX | 高龄 DOR 亚组验证；不能视为与年轻 DOR 同质的训练队列 |
| 成年卵巢细胞参考 | [GSE260685](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260685) | 3 健康卵巢供体；10x scRNA-seq | 细胞定位与通讯背景；没有 DOR、失眠或共病患者，不做 DOR vs NOR 显著性检验 |
| 成年卵巢空间参考 | [GSE267315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267315) | 年龄12/32/34/42岁各1套 snRNA 与 scStereo-seq；空间 GEF 含坐标 | 采用32/34岁切片做成年卵巢定位；年龄不是 DOR 标签；不能生成 DOR vs NOR 空间差异 |

以上构成研究“DOR 与失眠的共享转录组特征及卵巢定位”，并不是同一组 DOR 合并失眠患者的直接共病数据库。严格证明共病特异性需另设同一人群中的 NOR、DOR、失眠、DOR+失眠四组及相应临床评估。

## 影响原稿复用的发现

1. **GSE208668 是 PBMC，不是 whole blood。** 失眠病例来自 Behavioral Treatment of Insomnia in Aging，比较组来自 SHARE。病例状态与来源研究重合；常规年龄/性别协变量无法解决完全混杂。GEO 明确说明原始芯片数据遗失，只有处理后表达数据可用。全样本与女性子集分析只能作为敏感性评估，不能消除该设计问题。
2. **GSE267932 / GSE268523 来自青春期前经典半乳糖血症（CG）卵巢。** CG 为 GALT 遗传病，研究背景是 CG 相关 POI，而非一般成年 DOR。单核 GEO 共9个文库（5 CG、4对照），原稿保留8个需要逐样本说明 QC；空间共6张切片（3/3）。两组学来自同一源研究且供体有重叠，不能称为两个独立外部患者队列。
3. **GSE289809 标题含“失眠”，但实际样本为11 CAA /11对照血液。** 不能作为失眠病例数据库。
4. **GSE213496 和 GSE137665 为小鼠实验性睡眠剥夺。** 前者是血液白细胞，后者是脑干/皮层/下丘脑；不能写成人类失眠单细胞验证。如使用，只能注明跨物种睡眠剥夺机制参考。
5. **GSE98582 是总睡眠剥夺的重复采血 SuperSeries。** 应在受试者内处理重复测量，不应把555个芯片记录写成555个独立慢性失眠患者；与其子系列 GSE98564/65/66 不可重复计数。
6. **GSE40562 为致死性家族性失眠的朊病毒病脑组织。** 不适合普通临床失眠与 DOR 的主要共享转录组分析。

## 其他参考资源

- **GSE255690**：成年卵巢衰老 scRNA+空间参考。年龄组18–28、36–39、47–49岁。GEO 中24条样本记录为9 sc、15空间；overall design另称28份空间组织，需核对原文与入库范围。GEO样本补充文件只有MTX/TSV，元数据没有位置坐标、缩放因子或组织图像 URL，因此仅凭这批文件不能仿造 H&E 空间叠图。对应原文 PMID38594460，DOI10.1038/s43587-024-00607-1，PMC11031396。
- **GSE260686**：2名健康供体的 GeoMx 空间参考，259条 AOI GSM 记录。AOI并非独立患者；技术为GeoMx，不应当作10x Visium直接读取。
- **GSE238177、GSE111771、GSE111773**：DOR miRNA层参考，不能与mRNA表达矩阵直接拼接；GSE111774为后两者的SuperSeries。
- **GSE181106**：DOR颗粒细胞m6A相关数据，须先区分IP/input及受试者，不能当作普通12人bulk RNA-seq。
- **GSE293010**：不孕/低卵巢储备相关DNA甲基化数据，属于另一个分子层次；需核对临床表型与分析样本。
- **GSE288033**：POI PBMC 32/30，可用于明确标注的POI扩展比较，不能改标签成为DOR发现队列。

## 检索边界与可复核性

- GEO精确短语 `("diminished ovarian reserve"[All Fields] OR "decreased ovarian reserve"[All Fields])` 返回105条GDS记录，完整取回；其中含GSM、GSE及动物或非mRNA记录，不能把105写成105个临床队列。
- 同上短语结合 `single cell / single-cell / single nucleus / single-nucleus` 返回0条；结合 `spatial / Visium` 返回0条。本次受限检索尚未识别可核实的人类临床DOR单细胞/空间病例对照队列，**这不证明全球不存在此类数据**，未覆盖所有库、别名、未公开队列或受控访问库。
- `(DOR OR POI) AND (insomnia OR sleep)` 的 GEO 查询返回0条；同样只是本检索式下的结果，不能推断不存在临床共病研究。
- 人类insomnia查询返回45条GDS记录，完整取回。人类ovary+spatial查询返回351条、取回最新150条，用于候选参考图谱发现，未构成系统综述级穷尽检索。
- 初始“poor ovarian response”短语未被GEO识别并被拆词，产生较多卵巢癌噪声；已用精确DOR短语补充完整检索。原始响应保留了NCBI的querytranslation与警告。
- PubMed与EuropePMC用于题名、PMID、DOI及数据可用性线索交叉检查；文章作者声称的“失眠/单细胞”标签仍须回到GEO实际样本与物种核实。

## 相关临床与方法背景

- DOR合并失眠的前瞻随机试验**方案**：PMID41256759，DOI10.2147/IJWH.S553524。这是临床共病研究线索，不能当作已完成的公开转录组四组验证。
- DOR颗粒细胞lncRNA/mRNA原文：PMID36309699（GSE193136）。
- 卵巢衰老scRNA/空间原文：PMID38594460（GSE255690）。
- CG相关POI单核/空间原文：PMID39440457（GSE267932/GSE268523）。
- 成年卵巢scStereo参考：PMC12740089，GSE267315；原始人类序列为GSA-Human HRA010703，不能把受控原始序列的元数据访问当作下载权限。

补充：GSE193136与GSE232306的处理后文件同时提供FPKM与count列。本轮组织复现采用log2(FPKM+1)+limma-trend；count列可供后续预先计划的计数模型敏感性分析。本轮GSE286918采用实际整数计数、TMM+voom。
