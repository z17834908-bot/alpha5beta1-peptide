# 保存范围、恢复与维护

[项目首页](README.md) · [23 个数据包](https://github.com/z17834908-bot/alpha5beta1-peptide/releases/tag/archive-20261215) · [压缩包校验表](index/archives.csv) · [文件路径对照](index/files.csv)

## 先选需要的内容

| 目标 | 推荐方式 | 需要的额外材料 |
|---|---|---|
| 看流程、读代码和结果、复核核心数字 | 直接打开模块，或运行 `python tools/check_candidate.py` | 无 |
| 根据原文件名定位整理后的文件 | 在 `index/files.csv` 搜索 `source` 或 `repository`，批量产物查各模块 `manifest/*.csv` | 无 |
| 调整旧脚本并保留相互导入关系 | `python tools/archive.py work --dest work/current` | 仅生成 Git 中可见的工作副本，不含全部任务输出 |
| 取得候选 1 全部 7NXD 坐标 | 恢复模块 06，进入 `peptide_runs/a5b1-c01-7nxd-recurrence-20261121/jobs/` | 06 的两个数据包，约 29 MiB |
| 运行第二份报告末尾的完整坐标复算 | 恢复 00、01、03、06、07，按下文在恢复目录运行 | 这 5 个模块的包，压缩后合计约 365 MiB |
| 完整重建已归档的原始文件 | 全量恢复，默认不覆盖任何文件 | 23 个包共约 1.46 GiB，解包内容约 31.46 GiB，另计文件系统开销 |

## 文件如何组织

- `modules/00_shared` 保存共享库、环境清单和通用记录。其余模块按研究阶段组织。每个模块先读 `README.md`，再进入代码、结果或清单。
- `code/` 是分阶段整理的脚本。原脚本常通过同级导入、`__file__` 或旧绝对路径找文件，在模块目录直接执行可能找不到依赖。请在 `work` 或 `restore` 生成的原路径结构中使用。部分历史脚本直接写旧绝对路径，重跑前应检查读写位置和冻结参数。
- `snapshot/` 是早期阶段包的便览，完整内容及原始哈希见相应归档。快照与运行目录可能包含相同内容的不同副本，按来源分别保留。原三链归档只针对原 3 号。
- `results/` 和 `reports/` 收录便于日常查看的代表结构、表格、图片和说明。仓库阅读版 Markdown 调整了本地链接，旧报告中的阶段性采购意见和路径按当时状态理解。外部对照原图请从原文查看。
- `manifest/` 每行对应一份归档文件，列出原相对路径、字节数和 SHA-256。表较大时下载后在本地搜索。模块号指定的是资料范围，不会自动替你加入相关阶段。历史 `Script` 的完整项目相关脚本及两份 JSON 输入清单集中于 00 的 source 和 support 包。
- `archive/` 是每个模块本机存放压缩包的位置，Git 已忽略。新电脑可从公开 Release 按需下载。恢复工具按清单解包，不运行归档内的任何脚本。
- `index/files.csv` 记录从原工作区整理进 Git 的 1,221 份文件。这里的 `sha256` 对应库中副本，`source_sha256` 对应整理前的源文件。新增的模块导读、维护工具和索引本身由 Git 跟踪，未重复计入这 1,221 份。

## 在新电脑下载

本仓库及归档附件可公开读取。网页下载和 HTTPS 克隆无需邀请。选择工具的 `--fetch` 功能时需使用已登录的 GitHub CLI。不要将令牌写入脚本、配置文件或提交说明。

```shell
git clone https://github.com/z17834908-bot/alpha5beta1-peptide.git
cd alpha5beta1-peptide
python tools/archive.py check
python tools/check_candidate.py
python tools/archive.py list
```

上述检查只使用 Python 3.9 及以上标准库。`check` 检查仓库内可见的原资料及所有文件清单的哈希和数量，不要求本机拥有压缩包。候选核对脚本直接读取表格和置信度文件，姿态部分核对归档统计。对接与模型推理不会重新执行。

## 恢复及校验

在仓库根目录使用 Python 环境安装解压依赖。项目已有的模型环境无须改动，使用独立虚拟环境即可。

```shell
python -m pip install -r tools/requirements-archive.txt
```

**本机已有包**时，直接从模块的 `archive/` 查找。以下第一条校验所有包及其中每一个成员，第二条只还原 06。目标目录必须尚不存在，避免覆盖历史数据。

```shell
python tools/archive.py verify
python tools/archive.py restore --module 06 --dest restored/recurrence
```

**新电脑按需下载**时，添加 `--fetch`。工具调用已登录的 GitHub CLI，仅下载缺失的包。若手动从网页下载，将压缩包平铺放在一个文件夹，改用 `--from-dir "D:/Downloads/a5b1"` 指定该文件夹。无需解压后再运行。

```shell
python tools/archive.py restore --module 00 --module 01 --module 03 --module 06 --module 07 --dest restored/candidate --fetch
```

上例完成后，以 `restored/candidate` 为当前目录运行[第二份报告](docs/02_α5β1候选1_核心代码与结合模拟图表.md)末尾的只读 Python 代码。该代码用 72 份已对齐坐标重新计算 7NXD 内 693 对主链 RMSD，并读入跨受体比较记录。若还要重算两套受体的坐标变换，需要补齐 04、05 等阶段，建议直接全量恢复。

**全量恢复**时不要传入 `--module`。目标盘要容纳解压内容及额外文件系统开销。若已手动下载或使用本机的归档，省略 `--fetch`。

```shell
python tools/archive.py restore --dest restored/full --fetch
```

`restore` 按归档时的原相对路径写入。它会验证压缩包、清单及文件内容。若中途失败，保留现场并使用另一个空的新路径重试。工具不会将已存在的目录清空。

## 已核对的边界

本次纳入 `peptide_runs` 下 47 个 α5β1 运行目录、4 份资源记录、四个阶段核心包，以及相关源码、配置、测试、报告和整理脚本。2026 年 12 月 15 日的冻结记录共 **74,615 份文件**。数量是按原文件路径统计的，包含诊断、失败记录、重复快照和同一受体的相关姿态，不能当作实验样本数。

没有上传模型权重、虚拟环境、临床报告、综合仓库中无关的分析项目、编译缓存、第三方安装包、部分外部软件脚本与参考库、外部原图、网页响应、询价草稿和会话交接正文。保留脚本实际依赖的两个机器可读交接清单。归档之外仍需原机材料的情形包括以下几项。

- `audit_training_overlap.py` 需要另行提供原作者的训练表。已保存[历史重叠核查结果和训练表指纹](modules/08_benchmarks/results/round2/training_overlap.tsv)。
- 部分旧审计脚本核验当时的源码环境、外部依赖和历史交接正文。它们可能要求原始工作区。论文原图、数据源和模型请按各自许可获取。原始历史 Markdown 中保留的旧本地路径可能指向未归档资料，日常阅读优先使用本仓库的 `docs/`。
- GPU、WSL、HADDOCK/CNS、ColabFold 和 PepMLM 的依赖要单独准备。历史配置中含 Windows 与 WSL 的绝对路径。恢复文件并不保证换机后能重跑所有模型。历史时间、随机种子与硬件条件见原始回执。

## 如何区分两份工作流与冻结归档

[案例指南](docs/01_α5β1候选1_干实验设计与筛选流程.md)记录本批实际设置。此后新增的[通用工作流](docs/03_通用候选肽生成与筛选工作流.md)、`workflows/` 和复算工具直接由 Git 维护，不写入 2026-12-15 的旧归档。使用最新 `main` 阅读文档和模板。历史包按原始字节保留，因此早期记录中的权限、旧路径和采购状态可能与当前不同。

新项目复制 `workflows/template/` 到独立工作目录，勿直接覆盖模板。运行前核查[第三方来源](licenses/README.md)。仓库忽略的 `work/` 只是一处本地工作区，Git 不会自动为其备份。

## 以后如何增加一批结果

1. 以新分支编辑相应模块，新增批次用独立的日期目录。保留原候选 ID 和旧结果，样本身份发生变化时另立记录。
2. 小型结果连同参数、代码入口、来源和判据一起放在模块中。修改现有的受索引文件时，运行 `python tools/update_index.py 仓库内相对路径` 刷新工作副本哈希。该工具不改原始 SHA-256，不触及历史压缩包。新文件可用 `--source 原布局相对路径` 注册，便于 `work` 恢复。
3. 可公开的大批量输出另建 Release，用新标签、独立清单和 SHA-256。未公开的新数据保存在独立的私有空间。这里的 `archive-20261215` 固定对应本次归档。不要用新文件覆盖同名历史附件。更新模块 README 中的新旧批次入口。
4. 提交前运行两条快速检查，确认没有凭据、真实个人数据或无关工作目录。不要将整个软件环境、安装包或模型权重推到 Git 仓库。

```shell
python tools/archive.py check
python tools/check_candidate.py
git status --short
```
