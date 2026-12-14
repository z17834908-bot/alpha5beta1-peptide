# 在当前电脑验证完整 α5β1 三链预测的执行方案

_2026-11-12 · 适用目录 E:\生物信息学 · 状态：方案和命令已核对，完整预测尚未运行成功_

---

## 📋 目标与已知边界

本方案的“完整”指本项目冻结的胞外 α5 954 aa、胞外 β1 708 aa 和候选肽 15 aa，共 1677 aa；不包括跨膜区和胞内尾部。成功标准分为计算完成和科学审阅两层，不能把生成一个 PDB 当作结合验证。

当前设备为 RTX 5060 Laptop，8151 MiB 显存，约 31.3 GiB 系统内存。资源检测时可用系统内存为 7.89 GiB，E 盘可用约 90 GiB。资源快照：`E:\生物信息学\peptide_runs\a5b1-local-memory-plan-20261112-resources.json`。这些是瞬时读数，执行前需要重测。

| 内容 | 实测状态 | 对下一步的意义 |
| --- | --- | --- |
| 完整三链、模型1、种子20261112、最多3 recycles、MSA 64:128 | BFC 分配器、90%分配设置下显存不足 | 不能当作生物学阴性结果 |
| BF16、非融合投影、常规内核、subbatch 1、外积分块16 | 失败试算已使用 | 不是尚未尝试的新优化 |
| 单亚基＋肽 | 9条候选、18个模型已完成 | 不等同于完整异二聚体共同预测 |
| `cuda_async` 与 `platform` | 当前 JAX 0.10.2 下分别完成 2×2 数组求和，结果4.0 | 仅证明分配器可初始化，未证明完整预测能容纳 |
| CPU / 显式主机内存卸载 | 未实现、未试算 | 当前脚本固定 `JAX_PLATFORMS=cuda`，不是设置外部变量就能切换 |

本地证据：上一轮的 `full_size_calibrated/receipt.json`、`jobs/e77976f591114d14ac4fa6436b36aa93/stderr.log`、`execution_summary.json`；均位于 `E:\生物信息学\peptide_runs\a5b1-stage3-20261112`。

## 🔧 第一步：固定输入并释放资源

保留上述完整三链及已有 A3M，不重新生成肽，不改变受体序列。继续使用已通过通用参考测试的 MSA 64:128、BF16、非融合投影与常规内核。该通用参考不能代替 α5β1 短肽体系的针对性阳性验证。

接通电源，避免睡眠。正常退出闲置的高内存或 GPU 应用，保存其工作；只允许一个结构预测进程使用 GPU。不根据通用资源检测器建议的30个CPU工作进程启动多份预测。

在 PowerShell 检查：

```powershell
nvidia-smi --query-gpu=name,memory.total,memory.free,utilization.gpu --format=csv
Get-CimInstance Win32_OperatingSystem | Select-Object TotalVisibleMemorySize,FreePhysicalMemory
wsl.exe -d Ubuntu --exec free -m
```

确认 GPU 空闲、内存读数正常后再运行。保留桌面所需显存，不把分配比例直接改成大于1。

## 🧪 第二步：先校验新的分配器，再试完整单例

优先试 `cuda_async`，再单独试 `platform`。后者是 JAX 文档列出的按需分配、释放内存的调试选项，可能明显变慢；两者都不能保证解决真实容量不足。[^jax]

当前安装版 `jaxlib/xla_client.py` 的 `generate_pjrt_gpu_plugin_options()` 明确接受 `cuda_async`。采用此版本实际支持的 `XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`，不把网上其他版本的参数直接混用。

下面代码在 **PowerShell** 执行。先保持 `$pilotKind = 'control'`，运行已有通用参考；核对通过后再把它改成 `'full'`，复用同一分配器。不要一次批量启动两个分配器或全部候选。

```powershell
$allocator = 'cuda_async'  # 下一组独立试验可改成 platform
$pilotKind = 'control'    # 参考通过后，下一次改成 full
if ($allocator -notin @('cuda_async','platform')) { throw 'Unsupported allocator' }
if ($pilotKind -notin @('control','full')) { throw 'Unsupported pilot kind' }
$workspaceLinux = '/mnt/e/生物信息学'
$stageLinux = "$workspaceLinux/peptide_runs/a5b1-stage3-20261112"
$stamp = Get-Date -Format 'yyyyMMdd-HHmmss-fff'
$pilotRoot = "$workspaceLinux/peptide_runs/a5b1-memory-$allocator-$pilotKind-$stamp"
$pythonLinux = "$workspaceLinux/peptide_envs/structure-py311/python/bin/python3.11"
$pilotInput = "$stageLinux/quality_control/official_control.a3m"
if ($pilotKind -eq 'full') {
    $pilotInput = "$stageLinux/full_size_calibrated/a5_head_s2.a3m"
}
$cfArguments = @(
    "$workspaceLinux/Script/scripts/run_colabfold_offline.py",
    '--low-memory-chunks', '--unfused-weights',
    '--memory-fraction', '0.90',
    '--data-dir', "$workspaceLinux/小肽设计资源包/models/AlphaFold",
    '--cache-dir', "$workspaceLinux/peptide_envs/cache",
    '--receipt', "$pilotRoot/receipt.json", '--',
    $pilotInput, "$pilotRoot/output",
    '--model-type', 'alphafold2_multimer_v3',
    '--msa-mode', 'mmseqs2_uniref_env',
    '--num-models', '1', '--model-order', '1',
    '--num-seeds', '1', '--random-seed', '20261112',
    '--num-recycle', '3', '--max-msa', '64:128',
    '--no-use-fast-kernels', '--compile-mode', 'fast',
    '--recompile-padding', '0'
)
wsl.exe -d Ubuntu --exec env -u XLA_CLIENT_MEM_FRACTION -u TF_GPU_ALLOCATOR `
    "XLA_PYTHON_CLIENT_ALLOCATOR=$allocator" `
    timeout --signal=TERM --kill-after=30s 20m $pythonLinux @cfArguments
$pilotExitCode = $LASTEXITCODE
Write-Output "Exit code: $pilotExitCode"
Write-Output "Output: $pilotRoot"
```

这些命令使用本地权重和现有 A3M，由现有入口检查权重哈希，不请求新的 MSA。`20m` 是单次诊断的观察上限，不是预计运行时间；超时不能算模型失败或肽无活性。中断时回执可能停留在 starting，必须结合退出码和日志判断。

脚本设置的0.90不能被解释为所有分配器下都严格相同的硬上限；以实际显存监测为准。`platform` 的行为尤其不同于 BFC 固定内存池。保留该参数是为了明确现有入口的设置。

`--recompile-padding 0` 只是显式关闭额外填充。旧流程在单个输入时已将长度裁到该批次最大长度，不能把这一项宣传为此次必然省下显存的新办法。

另开一个 PowerShell 窗口监测整个设备：

```powershell
nvidia-smi --query-gpu=timestamp,memory.used,memory.free,utilization.gpu --format=csv -l 5
```

参考的历史结果为平均 pLDDT 93.9208、全局 ipTM 0.88。参考复测要求文件有效、数值有限、总体结果接近历史结果；若明显下降，应先调查差异，不进入候选批量运行。不能仅用平均分掩盖局部结构变化。

## 🔍 第三步：验收完整单例

按顺序核对以下条件：

1. 进程正常完成，存在 `.done.txt`、scores JSON 和非空 PDB；程序退出码0本身不足以证明预测成功。
2. PDB 包含3条预期链，序列与输入一致，长度分别为954、708、15；检查是否存在缺失、错序或编号映射错误。
3. pLDDT 与 PAE 维度对应1677个残基，所有必要分数和坐标为有限数值。
4. 记录用时、设备采样峰值、系统可用内存和异常日志。设备采样不是进程的精确峰值。
5. 审阅肽自身置信度、肽到受体的界面 PAE、接触残基、重叠与结合位置；全局 ipTM 高不能单独说明肽结合可靠。

若完整单例得到有效输出，接着测试第二个种子，再核对受体稳定性和肽结合位置的一致性。针对 α5β1 的参考肽还需在明确记录的受体背景下验证，涉及构建体、离子及糖基化的差异必须保留。对照无法恢复时，可以报告计算完成，不能报告方法已经适用于筛选活性肽。

## 🛠️ 第四步：两种分配器都不足时的处理

不要连续重跑同一配置。先从编译器内存分析或缓冲区分配记录定位最大的临时数组，再在独立适配器中测试更细的外积分块或算子实现。已有失败日志包含约4.78 GiB的大块分配请求；这不是总显存需求。修改数值路径后须复测通用参考。

旧日志中编译器的 rematerialization 已尝试将估算缓冲区从约8.82 GiB降至7.14 GiB，因此不能把“打开重计算”当作尚未尝试的通用解法。模型配置的 `use_remat` 与编译器自动重计算不是同一项；对无梯度推理是否有收益需要实测。

如果进一步 GPU 优化仍失败，再评估 CPU 或显式主机内存卸载。需要新增可切换 backend 的入口、验证当前编译选项在 CPU 可用、记录内存峰值与耗时，并保留现有 GPU 生产入口。该备选尚未实现，当前命令不提供假定可用的 CPU 模式。

WSL 当前总内存约15.3 GiB。只有在转入 CPU/主机内存方案且关闭闲置应用后，才考虑把 `.wslconfig` 的 WSL 上限设为例如22 GB，为 Windows 留出余量；已有配置应合并修改，不能直接覆盖。WSL 重启会影响该实例内其他任务，需先保存和正常停止它们。微软文档列出默认内存上限及配置方法。[^wsl]

增加 WSL 内存和磁盘 swap 并不增加物理显存。Windows/WSL 的 CUDA 完整托管内存能力有限，不能把统一内存超额分配当作可靠保证。[^nvidia]

## 📦 第五步：成功后扩为一轮并整理代码

先冻结通过参考检查的执行配置，再对9条优先候选逐个排队。正式多模型、多种子方案可先规划为3个模型×2个种子，即每条6个、共54个预测；这是拟定工作量，不代表已运行或经过功效论证。先以单例实测估算时间，保留更多 recycles 或模型的补充复核空间。

完成后统一保存输入与权重哈希、实际参数、软件版本、种子、资源记录、失败日志、原始结构与分数，以及可重跑的分析入口。将计算失败、结构姿态不确定和实验阴性分开记录。若尝试 CPU/卸载方案，在核心代码包中保留其与已验证 GPU 路径的区别。

```mermaid
flowchart TB
    accTitle: Local Full Complex Validation
    accDescr: 先通过参考和完整单例检查，再扩大筛选；内存不足进入分析与后备方案，不能视为生物学阴性。
    fixed_input[固定完整三链与MSA] --> reference[分配器参考复测]
    reference --> full_trial[完整单例试算]
    full_trial --> fits{文件和资源检查通过}
    fits -->|是| quality[第二种子和针对性对照审阅]
    quality --> batch[冻结配置后逐条运行]
    fits -->|否| profile[缓冲区分析和后备方案]
```

## 📚 来源与本次验证范围

本次仅完成资源检测、现有代码与参数核对，以及两种分配器的微型 CUDA 计算。没有启动上述完整预测命令，没有修改 WSL 配置，没有重新安装驱动或依赖，没有将任何候选改判为有效或无效。

文档中的3段 PowerShell 代码已通过语法解析，两个 A3M 路径存在，WSL 的 `timeout` 命令可用。完整 ColabFold 命令尚未执行，不能把这些静态检查写成整套流程已通过实测。

[^jax]: JAX 官方 GPU memory allocation：https://docs.jax.dev/en/latest/gpu_memory_allocation.html 。当前安装版支持的分配器另以本地 `jaxlib/xla_client.py` 和小矩阵实测为准。
[^wsl]: Microsoft WSL advanced settings：https://learn.microsoft.com/en-us/windows/wsl/wsl-config 。
[^nvidia]: NVIDIA CUDA on WSL user guide：https://docs.nvidia.com/cuda/wsl-user-guide/index.html 。
