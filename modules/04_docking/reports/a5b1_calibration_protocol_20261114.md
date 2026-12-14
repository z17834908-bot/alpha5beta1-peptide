# α5β1 筛选方法诊断：2026-11-14

本轮先检查计算方法，不扩大9条候选的筛选，也不把结构预测失败记作肽无活性。

用户已确认当前只做电脑筛选，不安排采购、合成或湿实验提交。

## 本轮要回答的问题

1. 原入口能否恢复已有实验结构中RGDNP的结合姿态？与省显存入口的差别有多大？
2. 上次完整体系的第二个种子，为什么在最后一轮突然从高置信度变成低置信度？保存每轮结构与肽界面数据，比较原入口和省显存入口，不只比较全局分数。
3. 若参考仍失败，有限检查计算精度与循环次数，避免无止境更换参数直到出现一个好看的结果。

输入沿用之前冻结的A3M，不重查MSA、不更换肽或静默截短受体。完整胞外输入为954＋708＋15 aa，参考为明确截短的623＋445＋5 aa。两种背景不能混称为同一个体系。

## 执行与判读规则

- 先执行原入口参考；新增诊断记录功能须先在通用小例验证最终PDB和scores与原入口逐字节相同。
- 完整体系分别保留原路径和省显存路径逐轮PDB、PAE、肽及各受体链pLDDT。模型1，种子20261113，最多3 recycles，MSA64:128，非融合权重，常规内核。GPU始终串行。
- 原入口参考若仍失败，最多增加两个明确的诊断条件：关闭BF16；或增加循环上限。循环提前停止、失败和超时均保留，不选取较好的中间轮次冒充最终成功。
- 局部受体拟合良好但肽明显错位，仍判为参考姿态未恢复。记录连续数值，不把探索性几何阈值宣称为亲和力或活性标准。
- 当前候选扩展门槛仍未通过；一张较好的中间结构不足以恢复批量筛选。
- 原入口与省显存入口接近，只能支持该输入和设置的比较，不能自动外推所有候选或模型。
- 3VI4只解析RGD或RGDN核心，不能把缺失末端补成实验坐标。参考存在Fab、离子和糖链环境差异。当前AF2/ColabFold序列共同预测不显式建模这些非蛋白成分；差异只能列为可能解释，不能当作已查明原因。
- 任何“候选有无结合、是否激活α5β1、是否复现Gal-3目标功能”的结论，仍需各自的实验依据。

机器可读的初始协议位于`E:/生物信息学/peptide_runs/a5b1-calibration-20261114/protocol.json`，新作业的输入、参数、代码及依赖哈希见各自`job.json`和回执。原始旧结果保持独立保存。

## 方法依据

- [ColabFold官方循环与BF16说明](https://github.com/sokrypton/ColabFold/wiki/Major-change-history)：BF16可能改变低置信度结构；支持保存每轮结果，Multimer默认循环上限高于本机前期诊断的3轮。增加循环不是保证成功的办法。
- [3VI4实验结构与论文入口](https://www.rcsb.org/structure/3VI4)：记录α5β1头部与RGD肽及抑制性Fab背景，不能作为受体激动或Gal-3功能阳性对照。

## 运行命令

```powershell
python scripts/run_a5b1_memory_pilot.py --workspace 'E:\生物信息学' --root 'E:\生物信息学\peptide_runs\a5b1-calibration-20261114\NEW_UNIQUE_DIRECTORY' --allocator cuda_async --kind full --seed 20261113 --adapter 'E:\生物信息学\Script\scripts\run_colabfold_trace.py' --save-recycles --trace-backend original --timeout-minutes 35
```

`--trace-backend compact`在同一记录机制下启用已有省显存边界；`--float32`显式关闭BF16；`--recycles`更改最大循环数。每个条件使用全新目录，不覆盖历史结果。

参考原入口在第3轮已满足默认提前停止条件。为实际检查更多循环，第二个后续条件预先固定为`--recycles 10 --recycle-early-stop-tolerance 0`，不只提高一个仍会提前停止的上限。关闭BF16只改变现有配置中的BF16选项，上游返回值仍转为float16，不能宣称全流程都使用32位计算。

保留金属离子及已解析糖残基的坐标参考另存于`peptide_runs/a5b1-calibration-20261114/native_context_reference_v2`。两份原生受体分别保留Mg/Ca、通过原始CIF共价连接记录找到的糖链，以及实际解析的RGD/RGDN肽核心；坐标未改动。PDB便于核查和查看，不是已经加氢、补残基或赋电荷的对接/MD输入。原始CIF和连接清单一并保留。

分析入口：

```powershell
wsl.exe -d Ubuntu --exec /mnt/e/生物信息学/peptide_envs/structure-py311/python/bin/python3.11 /mnt/e/生物信息学/Script/scripts/analyze_a5b1_calibration.py --workspace /mnt/e/生物信息学 --root /mnt/e/生物信息学/peptide_runs/a5b1-calibration-20261114
```

监督进程耗时、回执中模型入口耗时、模型日志中的推理耗时是不同口径。若出现主机停顿或启动等待，不得把长时间监督间隔当成GPU推理时长。
