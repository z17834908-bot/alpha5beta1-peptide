# 7NXD受体化学复核与可复用文件包

日期：2026-11-19。已完成全蛋白独立侧链检查、糖酰胺检查、二硫键对照和定点修正，导出用于对接方法小规模测试的受体文件包。
此次复核发现：前一轮的位移超限混合了有益的糖/二硫键修复，以及由精氨酸对称原子命名不兼容引发的真实侧链变形。仅以位移或总能量决定保留模型不够。旧档案与旧失败门槛均保留。

## 关键修正

对全部1362个可评估侧链使用独立CCTBX 2025.11 rotalyze和官方Top8000参考数据；其余ALA/GLY等不进入该侧链统计。原结构15个异常，初次修整后35个，其中24个为新增、4个原异常改善。R541由Favored变为OUTLIER，不能只归因于正常调整。
恢复24个新增异常侧链时，CNS improper能量仍为45854.5。追查本机力场发现：ARG的CD–NE–CZ–NH1 improper目标为0°，原结构16个ARG使用约180°的等价末端氮命名。NH1/NH2及各自氢具有相同类型和电荷；若不先处理对称对应，最小化会用坐标变形去满足命名约定。
最终恢复31个侧链：24个新增异常位点，加上尚未包含的7个命名不兼容ARG。16个ARG交换NH1/NH2及其附属氢的对应关系，物理重原子位置保留原结构；映射逐原子保存。PSF和参数不改。其余糖、二硫键和受约束修整保留；只再优化氢，全部重原子固定。
修正后improper能量降至1453.48；这是命名兼容性的辅助诊断，不是亲和力或实验结构真实性评分。首次恢复但未处理命名的中间结果保存在correction，最终版本在correction_naming。

| 指标 | 原结构 | 初次局部修整 | 本轮复核版本 |
|---|---:|---:|---:|
| 侧链异常 / 1362 | 15 | 35 | 11 |
| Favored侧链 / 1362 | 1236 | 1218 | 1235 |
| Ramachandran异常 / 1583 | 1 | 1 | 1 |
| 重原子重叠对数 | 2893 | 2419 | 2454 |

最终没有新增侧链异常；残余11个均已存在于原结构。Favored总数没有超过原结构，不能称所有侧链都得到改善。重叠对数采用Bondi半径重叠>0.4 Å，排除共价及1–3对与金属，并非MolProbity clashscore；不同指标存在取舍。

## 保留的糖和二硫键修复

30个NAG的C2–N2–C7–C8相对CCD理想反式角度偏差，中位数从71.20°降到2.03°；最大最终偏差7.41°。全部11462条残基内重原子键匹配CCD，无缺失或额外键。12个NAG原子虽移动超过旧1.5 Å门槛，但该变化具有化学依据；这并不证明其局部构象已得到密度支持。
β1 C401–C415的S–S距离由2.303 Å变为2.048 Å；7NWL为2.031 Å，9P6S为2.027 Å，力场目标2.030 Å。7NWL与7NXD来自同一研究，不能当作完全独立重复；9P6S提供额外结构参照。全部37条二硫键、40条糖共价连接和41条金属配位都从初次修整版本完整保留。

## 完整性检查与剩余适用范围

21项本轮检查全部通过；1933份冻结文件哈希未变。保留17485个拓扑原子，其中12805个原有重原子；1589条肽键几何通过，1796个手性中心未翻转。固定重原子及金属的位移为0；所有非恢复残基的重原子与前一版本一致。导出PDB的坐标、原子次序及与PSF的一致性也重新读取检查。9项相关算法测试通过，其中3项为本轮新增。
边界排除区仍为89个残基，加上残余几何异常位点后，共100个残基不用于新的对接约束端点。选择位点时还要检查邻近几何。没有补造缺失环、膜或糖链延伸，也未重建完整MD封端。
该文件包可进入带对照的小规模对接方法测试。后续应固定受体版本与位点，先检验阳性参照、无关/打乱序列对照及重复运行，再用同一流程评价候选。本轮没有运行新对接，没有更新9条候选排序，也没有新增结合或Gal-3功能结论。

## 文件使用

- `E:/生物信息学/peptide_runs/a5b1-7nxd-chemistry-recheck-20261119/bundle/receptor_7NXD_reviewed_cns.pdb`：含氢、CNS编号，与同目录PSF配套。
- `receptor_7NXD_reviewed_heavy.pdb`：六段蛋白及异源原子的可视化/比对副本，保留原分段和原子命名；不要直接与CNS编号PSF混用。
- `residue_mapping.json`与`observed_atom_aliases.json`：标准编号、分段编号、CNS编号及16个ARG对称原子映射。
- `site_exclusions.json`、`quality_annotations.json`、`use_policy.json`：位点排除、残余异常和使用范围。
- `independent_validation`：原始、初次修整、中间修正、最终四份独立验证及参考数据哈希；`final_verification.json`记录脚本与产物校验。

31个恢复侧链（标准UniProt编号）：α5 ARG261, α5 ARG312, α5 ASP352, α5 THR420, α5 ARG488, α5 ARG511, α5 VAL520, α5 VAL536, α5 ARG581, α5 PHE597, α5 ARG634, α5 ILE635, α5 LEU693, α5 GLN857, α5 LEU919, β1 ARG26, β1 ARG84, β1 ARG98, β1 ARG124, β1 GLN129, β1 LEU165, β1 VAL192, β1 THR198, β1 ARG268, β1 ARG495, β1 ARG498, β1 ARG517, β1 ARG539, β1 ARG541, β1 ASN653, β1 VAL717。

## 来源与复现

实验坐标、CCD、原wwPDB验证和本机力场均沿用此前归档；独立验证用新隔离环境，不修改HADDOCK环境。参考数据下载时的URL、SHA256与日期见reference_data_receipts.json。
[RCSB NAG CCD](https://www.rcsb.org/ligand/NAG)、[7NWL](https://www.rcsb.org/structure/7NWL)、[9P6S](https://www.rcsb.org/structure/9P6S)、[CCTBX validation](https://cctbx.github.io/mmtbx/mmtbx.validation.html)、[Top8000官方参考数据](https://github.com/rlabduke/reference_data)、[CCP4 monomer库](https://github.com/MonomerLibrary/monomers)。
脚本顺序：setup_a5b1_validation_data.py download/cache；a5b1_7nxd_chemistry_recheck.py export/chemistry；a5b1_cctbx_validate.py分别验证before与after；compare、repair、中间验证、normalize_repair、最终验证；verify_a5b1_7nxd_chemistry_recheck.py。修改坐标的操作拒绝覆盖已有目录。
分支：codex/a5b1-7nxd-chemistry-recheck-20261119。本轮只提交相关代码、测试及报告，未合并、未推送。
