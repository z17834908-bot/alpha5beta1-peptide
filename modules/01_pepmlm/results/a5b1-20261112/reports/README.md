# α5β1 PepMLM 首轮生成摘要

- 正式尝试：80；合法输出：65；无效输出：15。
- 独立化学身份：65；跨分支完全重复组：0。
- 按等长逐位一致率 ≥0.8 标记的近重复对：1（仅作多样性审阅）。
- 所有合法输出都通过当前基础格式/化学身份筛选；这不代表结合、激活、溶解性、安全性或 HUVEC 功能有效。

## 各分支结果

| 分支 | 尝试 | 合法 | 无效 | PPL 中位数 | 峰值显存 MiB |
|---|---:|---:|---:|---:|---:|
| a5_cytotail | 5 | 5 | 0 | 15.9438 | 2562.8 |
| b1_cytotail | 5 | 5 | 0 | 21.7014 | 2565.0 |
| b1_nonhead_ecto | 5 | 4 | 1 | 26.6091 | 2590.6 |
| a5_nonhead_ecto | 5 | 5 | 0 | 14.6955 | 2597.5 |
| b1_head | 10 | 3 | 7 | 5.5001 | 2610.9 |
| a5_head | 10 | 8 | 2 | 21.7332 | 2630.5 |
| b1_ecto | 10 | 5 | 5 | 13.7355 | 2640.2 |
| b1_mature | 10 | 10 | 0 | 17.9703 | 2650.3 |
| a5_ecto | 10 | 10 | 0 | 13.7078 | 2669.1 |
| a5_mature | 10 | 10 | 0 | 14.1829 | 2675.0 |

## 每个分支 PPL 最低的 3 条（仅供下一步审阅）

| 分支 | 分支内名次 | 序列 | PPL |
|---|---:|---|---:|
| a5_cytotail | 1 | `TASEETLALLEAALA` | 7.0187 |
| a5_cytotail | 2 | `ARVSPYGATEYAAAL` | 13.8719 |
| a5_cytotail | 3 | `ARTPEYLSELLAAAY` | 15.9438 |
| b1_cytotail | 1 | `TRTDDYKKLKLILLK` | 12.1030 |
| b1_cytotail | 2 | `IETDEKKKLLLIIKL` | 19.0022 |
| b1_cytotail | 3 | `TRVDKLLKLQLTIKK` | 21.7014 |
| b1_nonhead_ecto | 1 | `AGVGVYKRARHACAT` | 18.0083 |
| b1_nonhead_ecto | 2 | `AVTPEYKRRRQAHAC` | 20.7808 |
| b1_nonhead_ecto | 3 | `GVTPVYLAARHHCAC` | 32.4374 |
| a5_nonhead_ecto | 1 | `AQHGLYSALLLAGCD` | 10.9304 |
| a5_nonhead_ecto | 2 | `DDRKDYSAGLYAACK` | 12.3703 |
| a5_nonhead_ecto | 3 | `TQWGHLSLAKQSADT` | 14.6955 |
| b1_head | 1 | `QGKDDGRGGDGGGDC` | 4.6178 |
| b1_head | 2 | `GGTDDGGGGRGDDDD` | 5.5001 |
| b1_head | 3 | `QCGDDGRRLGDGDDD` | 8.1099 |
| a5_head | 1 | `GRRVSKLRERLAGDK` | 11.7343 |
| a5_head | 2 | `ARRPSKLLEGLACKK` | 17.5495 |
| a5_head | 3 | `ARRPDYYLRRLLGKK` | 18.5374 |
| b1_ecto | 1 | `GGRPGYRARGHHGPC` | 9.6017 |
| b1_ecto | 2 | `GGRPGRGGRGHGCCK` | 10.0698 |
| b1_ecto | 3 | `GGGGELLRRGHLCPC` | 13.7355 |
| b1_mature | 1 | `KTTDEYKLKGGGAID` | 8.4134 |
| b1_mature | 2 | `CRTDDLKGLGKQGIC` | 14.9705 |
| b1_mature | 3 | `TRTDDKKGKGGGGIK` | 15.1076 |
| a5_ecto | 1 | `RCRRDLKRGLQAACT` | 7.9641 |
| a5_ecto | 2 | `RCRDDLSAGLQAGCD` | 9.3286 |
| a5_ecto | 3 | `RRRGHLGRRLLGADD` | 11.1422 |
| a5_mature | 1 | `GSVPLLGAPSLAALK` | 9.3212 |
| a5_mature | 2 | `KSTPLGLAAKLLAGL` | 11.1506 |
| a5_mature | 3 | `GSTPLLLAAKLAAGL` | 12.3157 |

PPL 只能在同一靶序列分支内解释，不能把不同长度、不同 α5/β1 区段合成一个全局排名。胞内尾候选不具备默认的胞外可达性；全亚基候选也不等同于针对采购胞外异源二聚体的候选。
