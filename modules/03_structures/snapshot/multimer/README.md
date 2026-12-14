# α5β1 完整胞外三链本地验证代码与输入

本包保存此次验证的执行代码、冻结输入和实验结构参考。实际运行统计、结构审阅及失败原因以 `reports` 内的最终报告为准。原始运行目录为 `E:\生物信息学\peptide_runs\a5b1-memory-rerun-20261112`，其中保留完整 HLO、编译缓存、结构、分数和资源采样。

本轮已完成1条候选、模型1的双种子完整三链预测，以及1次针对性参考计算；科学验收未通过，未扩展正式54次筛选。`results` 保存3次完成计算的原始PDB和scores JSON，`receipts` 保存全部13次试算的回执、日志与适配器快照。`reports/final_acceptance.json` 记录完整性核查，`file_sha256.json` 列出归档文件哈希。

“完整”指 954 aa α5 胞外链、708 aa β1 胞外链和 15 aa 肽，不包含跨膜区及胞内尾部。针对性参考采用已有的 623＋445＋5 aa 头部构建体；两者的受体背景不同。预测中没有显式加入离子、糖基化、Fab 或膜环境。

- `scripts/run_colabfold_offline.py`：原有 GPU 入口，校验本地权重哈希，保留原数值路径。
- `scripts/run_colabfold_compact_outputs.py`：独立实验适配器，将上游原本在主机执行的 float16 输出转换移入 GPU 返回边界，并允许复用主机特征批次对应的设备输入缓冲区。只允许主机特征输入；模型参数不捐赠。编译融合可能引入小数值差异，需要通用参考和针对性参考检查。
- `scripts/run_a5b1_memory_pilot.py`：Windows 监督入口，串行执行一个 WSL 单例，固定模型1、MSA 64:128、最多3 recycles、BF16、非融合投影、常规内核、subbatch 1 和外积分块16。单次诊断上限为20分钟，采样整机显存与 Windows 可用内存。
- `scripts/analyze_a5b1_full_pilots.py`：验证完整链、分析肽界面及种子间一致性，并将 RGDNP 参考与 3VI4 中两份正确配对的受体／肽坐标比较。
- `scripts/summarize_a5b1_memory_pilots.py` 与 `scripts/compare_controls.py`：分别重建执行汇总和通用参考的逐残基／坐标比较。

执行入口依赖当前电脑的既有工作区布局及 WSL Ubuntu。主机 Python 只需标准库；预测和结构审阅使用既有 `/mnt/e/生物信息学/peptide_envs/structure-py311/python/bin/python3.11`。软件版本和本地权重哈希见各次回执。模型权重没有重复打包，输入 A3M 不会触发新的 MSA 请求。

以下为在原电脑创建新输出目录的复跑示例。先运行通用参考，检查通过后再运行完整单例；每次 `--root` 必须不存在，且 GPU 同时只运行一个预测进程。

```powershell
$pilotScript = 'E:\生物信息学\α5β1_完整三链验证_核心代码_20261113\scripts\run_a5b1_memory_pilot.py'
$adapterScript = 'E:\生物信息学\α5β1_完整三链验证_核心代码_20261113\scripts\run_colabfold_compact_outputs.py'
python $pilotScript --workspace 'E:\生物信息学' --root 'E:\生物信息学\peptide_runs\a5b1-new-control' --allocator cuda_async --kind control --dump-hlo --adapter $adapterScript
```

```powershell
python $pilotScript --workspace 'E:\生物信息学' --root 'E:\生物信息学\peptide_runs\a5b1-new-full' --allocator cuda_async --kind full --seed 20261112 --dump-hlo --adapter $adapterScript
```

第二种子使用 `--seed 20261113`；针对性参考使用 `--kind target`。退出码0以外，还必须检查 `supervision.json` 的 `validation.passed`、原始结构和分数。超时可能使原始回执停留在 `starting`，应以监督退出码和日志联合判断。

原电脑重建此次分析：

```powershell
wsl.exe -d Ubuntu --exec /mnt/e/生物信息学/peptide_envs/structure-py311/python/bin/python3.11 /mnt/e/生物信息学/α5β1_完整三链验证_核心代码_20261113/scripts/analyze_a5b1_full_pilots.py --workspace /mnt/e/生物信息学 --root /mnt/e/生物信息学/peptide_runs/a5b1-memory-rerun-20261112
python 'E:\生物信息学\α5β1_完整三链验证_核心代码_20261113\scripts\summarize_a5b1_memory_pilots.py' --root 'E:\生物信息学\peptide_runs\a5b1-memory-rerun-20261112'
```

编译器分配报告、5秒整机显存采样和 Windows 共享 GPU 内存是不同测量口径，不能相加后当作精确进程峰值。通用参考通过仅支持该参考输入的数值校准；完整计算完成、预测姿态可信和实验活性验证需要分别判断。
