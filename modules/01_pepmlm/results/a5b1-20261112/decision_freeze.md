# α5β1 PepMLM 计算输入冻结记录

- 冻结日期：2026-11-12（Asia/Shanghai）
- 研究对象：人源（Homo sapiens）HUVEC；HUVEC 是细胞类型，不是物种名称。
- 计算靶标：人源 α5β1（ITGA5/ITGB1）各单条亚基的指定区段。PepMLM 每次接收一条氨基酸序列，不把 α5 与 β1 人为拼成一条链。
- 探索范围：去信号肽全亚基、头部、完整胞外区、头部之外的胞外区、天然胞内尾部。前体全长不进入本轮：α5 前体超过当前适配器长度限制，且信号肽不是成熟细胞表面受体的一部分。
- 肽参数：15 aa，top-k=3；六个主输入各 10 次，四个边界/尾部输入各 5 次，共 80 次正式尝试。另跑 5 次公开方法例验证当前环境，不并入正式候选。
- 用户/导师意见来源：项目负责人在本次对话中转述，导师姓名与面谈日期未提供；已明确人源 HUVEC、完整 α5β1 受体方向以及全链/头部/尾部均可尝试。

## 序列核验

2026-11-12 从 UniProt REST 官方端点复核：P08648 canonical 为 1049 aa，SHA-256 `b07ed13d63c02ef0851215fefd766acb1f44da33e53f6c5e83b5887541f1368d`；P05556 canonical 为 798 aa，SHA-256 `70a11d4643510a5b76e5df796fa80c2512f0cc83fc8b4edf3dbe83e26b19dabc`。与本地 2026-11-06 输入目录一致。

## 受体产品在计算阶段的处理

本轮采用 KACTUS `ITG-HM451` 作为“可采购完整胞外 α5β1 异源二聚体”的计算参考构建体：α5 Phe42–Tyr995、β1 Gln21–Asp728，HEK293 共表达，公开规格 100 µg，官网公开价 USD 412.50。该产品页显示纯度 >95%，并给出纤连蛋白片段 SPR 验证。对照的 ACROBiosystems `IT1-H52W5` 受体本体范围相同，公开价更高，内毒素限值更低。

这里的选择只冻结计算参考范围，不等于已完成国内采购。2026-11-12 未取得两家同批次国内含税书面报价与库存承诺，因此“全中国范围内性价比最高”不能据公开网页确认。两款产品的受体本体序列范围相同，故这一采购不确定性不改变本轮胞外区 PepMLM 输入。

## 必须保留的解释边界

- 上述重组品是完整胞外双亚基，不含天然跨膜段和胞内尾部；工程化 acidic/basic tails 也不是天然胞内尾。
- 全亚基和胞内尾部探索是允许的计算分支，但不能宣称可由上述胞外重组品直接验证。
- 胞内尾部对外加游离肽通常不可达；保留此分支仅用于模型探索，后续若转向湿实验必须另行解决递送和验证体系。
- PepMLM 输出是“待验证候选肽”，低伪困惑度不是结合、激活或改善 HUVEC 功能的证据。

## 在线依据

- UniProt P08648: https://rest.uniprot.org/uniprotkb/P08648.fasta
- UniProt P05556: https://rest.uniprot.org/uniprotkb/P05556.fasta
- KACTUS ITG-HM451: https://kactusbio.com/products/human-integrin-alpha-5-beta-1-itga5-itgb1-heterodimer-protein-itg-hm451
- ACROBiosystems IT1-H52W5: https://www.acrobiosystems.com/products/protein/integrin-alpha-5-beta-1-it1-h52w5
- PepMLM official repository: https://github.com/programmablebio/pepmlm
- PepMLM paper: https://doi.org/10.1038/s41587-025-02761-2
