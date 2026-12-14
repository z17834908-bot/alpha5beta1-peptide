# T03 生成与结构环境矩阵

2026-11-03 续验状态：`passed`（环境门槛通过；模型推理尚未验证）。

Windows生成环境复验通过：CPython 3.11.16、PyTorch 2.7.1+cu128、torchvision 0.22.1+cu128、Transformers 4.56.2等八项导入、pip check和1024×1024 CUDA矩阵运算通过。峰值分配28,442,624字节。检查器为`launchers/check_peptide_generation_environment.py`，原始结果位于`E:/生物信息学/peptide_envs/generation-py311/generation_environment_validation.json`。

WSL发行版为Ubuntu 26.04.1、WSL2、Linux 6.18.54.1；不是资源包中尚未安装的Ubuntu 24.04镜像。WSL可见32逻辑核、约15.27 GiB RAM、4 GiB swap；GPU为RTX 5060 Laptop，8151 MiB显存。检查时E盘剩余约98 GiB。主机约31.3 GiB内存不等于WSL可用内存。宿主资源记录位于`E:/生物信息学/peptide_envs/host_resources_20261103.json`；Windows PDH性能计数器不可用，宿主swap未测，不填假值。

## Linux结构环境

- 解释器：`/mnt/e/生物信息学/peptide_envs/structure-py311/python/bin/python3.11`（3.11.16）；全部依赖、缓存、临时目录位于E盘，系统Python未修改。
- 使用资源包离线wheel安装：ColabFold 1.6.3、AlphaFold-ColabFold 2.3.20、JAX/JAXLIB/CUDA12插件0.10.2。沿用T03选定的直接ColabFold组合，不混用LocalColabFold安装脚本的版本。
- numpy、scipy、pandas、jax、haiku、alphafold.model.data、colabfold.batch七项真实导入通过；pip check无冲突。
- JAX在`cuda:0`实际执行1024×1024 FP32矩阵乘法，输出有限且元素值为1024；首次含编译约18.36秒，框架记录峰值138,412,032字节。JAX内存分配器的bytes_limit不是物理显存，不能据它扩大完整受体输入。
- 五个`model_1..5_multimer_v3`参数均通过官方`get_model_haiku_params`读取；记录每组SHA256、参数组/数组数量、元素数及有限值检查。没有运行模型前向推理。
- 机器证据：`peptide_structure_environment.json`；锁文件：`../environments/peptide_structure_linux_lock.txt`。更大结构、完整α5β1、MSA服务及最大受体长度均未验证。

## 安装问题及解决

第一次pip安装在生成pyc时触发`assert os.path.exists(pyc_path)`，未将该次记为成功。改用`--no-compile`并将字节码缓存独立放在E盘后安装成功，随后重新执行全部检查。WSL提示localhost代理未镜像；本次安装和检查均离线，不需要改用户全局代理。

## 复现

在PowerShell运行：

```powershell
wsl -d Ubuntu -- bash /mnt/e/生物信息学/Script/launchers/install_peptide_structure_wsl.sh
wsl -d Ubuntu -- /mnt/e/生物信息学/peptide_envs/structure-py311/python/bin/python3.11 /mnt/e/生物信息学/Script/launchers/check_peptide_structure_environment.py --output /mnt/e/生物信息学/peptide_envs/structure-py311/structure_environment_validation.json --params-dir /mnt/e/生物信息学/小肽设计资源包/models/AlphaFold/params
```

## 后端边界

| 后端 | files_ready | environment_ready | weights_loadable | inference_verified |
| --- | --- | --- | --- | --- |
| PepMLM | true | true | true | true（T10公开方法小例） |
| PepTune composite | true | true（Windows候选栈） | false（未加载） | false |
| ColabFold/Multimer | true | true | true | false |
| PepPrCLIP | false（需授权） | false | false | false |

## 下一步

T03不再阻塞T09、T10及T13。T09实现本地/WSL计算适配；T10/T13–T15/T18分别完成真实模型接入。正式研究靶标、构建体、设计区域仍待确认，不影响方法开发。未将环境安装或参数加载冒充科研结果。

T10更新：PepMLM真实5条方法小例、同硬件重复与续跑通过；见peptide_pepmlm_validation.json。T03的“未推理”描述是该阶段历史边界，当前以本表和各模型证据为准。
