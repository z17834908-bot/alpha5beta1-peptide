# BindingDB 人 α5β1 短肽记录复核

**采购结论。** 本次靶名查询中，按旧项目口径找到的 3 条近长度记录全部与已披露的 ChEMBL 细胞实验重复。BindingDB 为这三条提供了交叉索引，新增独立的纯化人受体采购标签为 0。这个数字只描述本次查询和筛选口径。

## 查了什么

2026-12-03 抓取靶名 `Integrin alpha-5/beta-1` 的公开结果页，要求单页返回最多 1,000 条。网页声明 716 条，实际解析了 716 个不同的 reactant_set_id 和 503 个不同配体编号。其中 646 条靶名与查询完全相同，另 70 条标有 T112H。646 条中 596 条给出 PubMed 链接，50 条给出美国专利链接。靶名栏重复显示同一机构和策展信息，逐条溯源应使用结果详情与 PMID。靶名标有人源也无法证明具体实验使用了纯化人源受体。[BindingDB 靶标检索](https://www.bindingdb.org/rwd/jsp/dbsearch/PrimarySearch_ki.jsp?target=Integrin+alpha-5%2Fbeta-1&tag=tg&kiunit=nM&icunit=nM&submit=Search&energyterm=kJ%2Fmole&column=ki&startPg=0&Increment=1000) · [抓取与计数](capture.json) · [逐条记录](target_rows.tsv)

对全部 503 个配体使用 RDKit 2025.03.6 匹配 `[N]-[C;X4]-[C;X3](=[O;X1])`。全部 SMILES 均成功读取。用 12–18 个匹配片段作近 15 肽的宽松代理，逐一比对旧清单的标准 InChIKey、测定描述、结果及单位。该片段数受侧链和非标准骨架影响，并不能确定实物序列、线性或还原状态。[全部配体结构筛查](structure_screen.tsv) · [逐对核对表](crosscheck.tsv) · [先前 3 条 ChEMBL 记录](../../ChEMBL近15肽候查记录.csv)

| BindingDB 配体 | 匹配片段数 | 同结构 ChEMBL 分子 | 原实验 | 两库 IC50 |
|---|---:|---|---|---:|
| BDBM50131108 | 12 | CHEMBL402695 | 小鼠 B16-F10 细胞黏附至纤连蛋白 | 1,000,000 nM |
| BDBM50131112 | 18 | CHEMBL410280 | 同上 | 290,000 nM |
| BDBM50589353 | 13 | CHEMBL5203975 | 人脂肪组织来源干细胞表面受体测定 | 154 nM |

第三条的结果列表没有 ChEMBL 分子链接，但标准 InChIKey、实验描述和数值三者均匹配。两种细胞测定都不能给出可溶肽与纯化人 α5β1 的直接结合强度。[前两条的原论文](https://pubmed.ncbi.nlm.nih.gov/12852971/) · [第三条的原论文](https://pubmed.ncbi.nlm.nih.gov/35839966/)

## 短肽与数据库覆盖边界

放宽长度后可查到不含 RGD 的游离端 9 肽 RTDLDSLRT（BDBM50429461）。一篇先前用于 RGD 对照开发的研究还在同一 α5β1 竞争实验中收录了该肽与 Ac-PHSCN-NH₂。后者仅 5 肽、双端封闭，且该文整张表已有标签暴露风险。它们可用于检查方法在不同长度与末端化学下的竞争方向，不能估计本项目 15 肽采购命中率。另一个原文的 12 肽 RTDLDSLRTYTL 在纯化受体中报告的强抑制读数对应 αvβ6；不能移作 α5β1 标签。[9 肽数据库所引原文](https://pubmed.ncbi.nlm.nih.gov/39908297/) · [旧研究表 1](https://www.nature.com/articles/srep39805#Tab1) · [12 肽原文](https://www.jbc.org/article/S002192581988136X/fulltext)

另查 α5 亚基 P08648 的 REST API。原始响应 972 条，其中 query 字段为 Integrin alpha-5 的 853 条，另有 α8、β1、β8 及 PDGFRβ 等标记。未将这批记录合并到异二聚体计数。按靶名检索可能漏掉别名、未设靶名的测定以及只在论文图表中报告的数据。IC50 还受竞争配体、离子条件、受体构建及呈递方式影响。[API 文档](https://bindingdb.org/rwd/bind/BindingDBRESTfulAPI.jsp) · [该次 REST 响应](alpha5_rest.json)

## 复算

在工作区根目录按下列 PowerShell 命令使用随附原始快照。第一步检查网页声明总数及结果编号唯一性并解析 TSV；第二步计算每个配体的结构代理和 3 × 3 跨库核对。第一个解释器需要 beautifulsoup4，第二个需要 RDKit。若要另行复制工作目录获取新版本网页，可在第一步脚本参数加 `--fetch`；这会替换副本内的缓存，结果数量可能随库更新。[复算脚本](../../../code/round2/bindingdb/audit_bindingdb.py) · [归档网页（归档目录）](../../../manifest)

```powershell
$audit = 'peptide_runs/a5b1-bindcraft-validation-20261203/round2/bindingdb/audit_bindingdb.py'
python $audit --parse
& './peptide_envs/core-py311/python/python.exe' $audit --scan
```
