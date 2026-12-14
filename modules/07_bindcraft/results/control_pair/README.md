# 冻结外部对照肽的 4 Å 接触检查

**48 个代表姿态全部达到 4 个接触肽残基。** 两条肽都能满足 BindCraft 的这项几何要求。用它单独过滤项目已有姿态，无法在这对外部对照中排除任何一方。

使用 11 月 25 日已归档的 7NXD、4WK2 对接终点，每套受体各 72 个。沿用原协议对 7NXD 的 64 个和 4WK2 的 72 个合格终点，按肽、种子、骨架，在三个搜索区域中取原始评分最低的合格姿态。全部 48 个最优姿态唯一，已回核归档的各骨架最低分、测量文件哈希及坐标文件哈希。冻结协议用游离端、还原线性肽建模。此处复用这些坐标，沿用当时建模中的构象和化学假设。[原协议](../../../08_benchmarks/results/a5b1-external-pair-20261125/protocol.json) · [原计算记录](../../../08_benchmarks/results/a5b1-external-pair-20261125/predictions.json) · [外部实验原文](https://doi.org/10.1074/jbc.M512311200)

直接调用 BindCraft 提交 `7713aa0` 的 `hotspot_residues`。在第一个模型中，该函数计算肽链 B 和受体链 A 所有原子间距离，把 4 Å 内存在接触的标准肽残基按编号去重。归档文件已将受体整理为链 A，保留了氢及金属；此函数没有按元素、是否属于蛋白、是否为指定目标位点筛选受体原子。轨迹阶段少于 3 个接触肽残基即终止；标准短肽终筛配置对界面残基数的平均值和前两个验证模型均设最低值 4。这里在单个历史姿态上检查上述数值，其他置信度、复预测及能量要求均未计算。[上游接触函数](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/biopython_utils.py#L138-L173) · [轨迹判定](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/colabdesign_utils.py#L197-L215) · [终筛计数](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/pyrosetta_utils.py#L45-L60) · [阈值](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/settings_filters/peptide_filters.json#L442-L453)

| 受体 | 肽 | 全原子接触残基数中位数 | 去氢后中位数 | 达到 4 个接触残基的姿态（全原子／去氢） |
|---|---|---|---|---|
| 7NXD | A，8 肽 | 7／5.5／6 | 6.5／5／5.5 | 12/12／12/12 |
| 7NXD | B，9 肽 | 7／8／7.5 | 6／7／7 | 12/12／12/12 |
| 4WK2 | A，8 肽 | 5／7／7 | 5／7／6 | 12/12／12/12 |
| 4WK2 | B，9 肽 | 7.5／8／7.5 | 7／6.5／6 | 12/12／12/12 |

各列依次为种子 3719、7021 和 9817，每个数是四个骨架代表姿态的中位数。去氢时保留金属等其余原子。全原子口径下，较长的 B 肽在五组有更多接触残基，一组持平；去氢后这一方向仅在三组成立，两组反向，一组持平。接触指标仅表示靠近受体的肽段范围；两条肽长度不同，各种子共用结构和建模假设，且历史姿态已按包含接触要求的协议预选。由此无法验证新方法的亲和力排序能力。

从项目根目录运行 `peptide_envs/core-py311/python/python.exe peptide_runs/a5b1-bindcraft-assessment-20261202/control_pair/check_contacts.py`。[逐姿态坐标与计数](selected_poses.csv) · [逐种子统计](seed_summary.csv)
