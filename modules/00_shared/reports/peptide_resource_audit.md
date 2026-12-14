# T01 资源审计

审计时间：`2026-09-27T11:49:12+08:00`。资源根目录：`E:\生物信息学\小肽设计资源包`。本报告区分文件已就绪与运行已验证。

## 审计结果

- `build_asset_inventory.py --verify`：250个清单文件全部通过，`bad=[]`。
- generation wheelhouse：111个选定包，`metadata_complete`，缺失0、冲突0。
- structure wheelhouse：63个选定包，`metadata_complete`，缺失0、冲突0。
- AlphaFold-Multimer v3五个NPZ均由NumPy成功打开，每个含330个数组；这不是模型权重加载或推理。

## 后端文件状态

| 后端 | files_ready | inference_verified | 依据与限制 |
| --- | --- | --- | --- |
| PepMLM-650M | true | false | 权重、配置、tokenizer均通过清单核验；未安装、加载或推理。 |
| PepTune composite | true | false | 主模型、结合预测器、PeptideCLM、ESM2、4个性质分类器和tokenizer资源齐备；运行兼容与上游适配未验证。 |
| ColabFold + AF2-Multimer v3资源 | true | false | 固定提交源码、LICENSE、5个结构参数齐备；WSL/GPU/JAX组合和完整结构推理未验证。 |
| PepPrCLIP可选后端 | false | false | 源码齐备，官方权重需人工授权，尚未取得。 |
| 正式靶标输入 | false | false | 参考材料尚未由研究团队确认物种、构建体、链及设计区域。 |

逐项路径、大小和SHA256见同目录 `peptide_resource_audit.json`。

## 源码、许可与依赖观察

- 6份上游源码归档有固定revision并通过SHA256校验；提交与归档路径记录在JSON中。
- 展开目录找到AlphaFold、ColabFold、LocalColabFold和PepTune许可文件；PepMLM和PepPrCLIP未找到顶层LICENSE。分发前仍需检查许可条款。
- 静态wheelhouse检查只证明依赖元数据无缺项/冲突。PepTune原始Python/CUDA环境与本机候选路线不同；ColabFold、LocalColabFold与JAX组合及Windows/WSL GPU尚未实测。
- 现有资源探测记录本机约8 GiB显存；完整α5β1复合物预测能否本机完成仍未知。
- PepPrCLIP权重需要官方授权；完整本地MSA数据库和从头训练数据不属于当前选定路线必需项。

## 下一步

- T01：`passed`。T02可开始独立Python 3.11核心环境；T03需分开验证框架设备运算、权重加载和真实推理。
- 不要把 `files_ready` 当作 `inference_verified`。正式项目输入在研究团队确认前保持等待。

## 复现命令

```powershell
cd E:\生物信息学\小肽设计资源包
python tools/build_asset_inventory.py --verify
python tools/audit_wheelhouse.py generation
python tools/audit_wheelhouse.py structure
```
