# T02 核心 Python 环境

状态：`passed`。记录时间：`2026-09-27T12:02:24+08:00`。

## 环境

- 使用资源包中SHA256已核验的CPython 3.11.16 standalone归档，在E盘`peptide_envs/core-py311/python`解压。未运行Miniforge安装器，也未改动系统Python 3.9或全局PATH。
- Python可执行文件：`E:\生物信息学\peptide_envs\core-py311\python\python.exe`。
- 41个Windows/Python 3.11 wheels来自E盘wheelhouse；pip以`--no-index`安装，未访问包源。
- 安装清单：`environments/peptide_core_requirements.txt`；完整锁定：`environments/peptide_core_lock.txt`。
- 环境检查器：`launchers/check_peptide_core_environment.py`，由目标Python绝对路径启动。
- pip缓存和临时文件放在`E:\生物信息学\peptide_envs\cache`；相关环境变量仅作用于安装进程。

## 版本和运行检查

| 组件 | 版本 |
| --- | --- |
| Python | 3.11.16 |
| NumPy / pandas / SciPy | 2.2.6 / 2.2.3 / 1.15.3 |
| RDKit / gemmi / Biopython | 2025.3.6 / 0.7.3 / 1.85 |
| openpyxl / pytest | 3.1.5 / 8.4.1 |
| matplotlib / scikit-learn / jsonschema / PyYAML / requests | 3.10.3 / 1.6.1 / 4.24.0 / 6.0.2 / 2.32.4 |

- 13个固定版本依赖的导入全部成功；`pip check`输出`No broken requirements found.`。
- CSV与XLSX写入/读回在含中文路径和含空格路径分别通过。
- Biopython与gemmi均读取公开参考`3VI3.cif`，各解析到2964个残基；这是文件解析，不代表正式靶标确认。
- RDKit从`ACDE`构建29原子分子，分子量436.443 Da。
- 详情：`docs/peptide_core_environment.json`；小例原始记录位于环境目录`core_environment_validation.json`。

## 复现

```powershell
$python = 'E:\生物信息学\peptide_envs\core-py311\python\python.exe'
$wheels = 'E:\生物信息学\小肽设计资源包\installers\wheels-core-win-py311'
$env:PIP_CACHE_DIR = 'E:\生物信息学\peptide_envs\cache\pip'
$env:TMP = 'E:\生物信息学\peptide_envs\cache\tmp'
$env:TEMP = $env:TMP
& $python -m pip install --no-index --find-links $wheels -r 'environments\peptide_core_requirements.txt'
& $python 'launchers\check_peptide_core_environment.py'
```

T02未验证PyTorch/JAX、CUDA设备运算或模型推理，由T03及其适配任务继续。
