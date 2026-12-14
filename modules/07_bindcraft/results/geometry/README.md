# 现有候选的界面几何复算

本目录的 `geometry.csv` 记录了 21 个预测结构和 3VI4 同一不对称单元中的两份实验复合物。数据按构建体和种子区分。实验结构只统计有坐标的肽残基。两份晶体学拷贝属于同一次结构测定。

复算使用 BindCraft 的原始 `hotspot_residues` 和 `calculate_clash_score`。仓库版本固定为 `7713aa0d0d351e4117a8befeb8541f3a8ebd3368`。`biopython_utils.py` 是作者发布的原文件，运行脚本先校验其 SHA-256，许可证保存在本目录。[官方源码](https://github.com/martinpacesa/BindCraft/blob/7713aa0d0d351e4117a8befeb8541f3a8ebd3368/functions/biopython_utils.py)

- `peptide_residues_at_4A` 统计距离所选受体蛋白重原子 ≤4.0 Å 的不同肽残基数。两亚基取肽残基并集。`by_receptor_chain` 给出每条原始受体链的详情。此接触量和 PyRosetta 界面残基统计使用不同定义。
- `interfacial_atom_pairs_at_2p4A` 统计距离 ≤2.4 Å 的肽和受体蛋白跨链重原子对。两亚基计数相加。预测模型均取归档的未弛豫坐标。实验参照仅比较蛋白和肽，金属、糖和水另有化学意义，均不计入该指标。
- 官方接触函数固定读取受体 A 链。脚本对实际配体和每一受体亚基分别创建临时双链视图，在内存中替换链标签，保持坐标和残基编号。这样可保留两亚基各自的贡献，避免受体亚基间碰撞进入肽界面计数。脚本另用完整跨链距离矩阵独立核对接触残基集合和碰撞总数。
- 很多紧密接触可由结构重叠造成。零碰撞也可能因为短肽远离受体。实验阳性在本轮预测中仅一个肽残基接触 α5；3VI4 两份实测坐标中 R、G、D 三个肽残基均进入 4 Å 范围，并共同接触两个亚基。该结果限制了对预测几何的解释，不能用于判断亲和力、激动作用或序列淘汰。

从工作区根目录在 WSL 下执行以下命令，可重建 CSV。运行环境为 Python 3.11、Biopython 1.85、NumPy 2.4.6、SciPy 1.17.1。每行保存所用坐标文件相对路径及 SHA-256。

```sh
peptide_envs/structure-py311/python/bin/python3.11 -B peptide_runs/a5b1-bindcraft-assessment-20261202/geometry/run_geometry.py
```
