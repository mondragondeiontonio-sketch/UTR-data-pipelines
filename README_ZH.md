# EXACT_UTR — 数据集目录

面向 **14 个非 CoM 实验家族：81 个既有任务句柄 + 6 个 Rabani 补充视图 = 87 个任务版本** 的研究目录与可复现处理集合。CoM 已排除。

快照 **2026-10-19** · 源候选 **Sample merge R3** · [CSV](metadata/dataset_catalog_87.csv) · [JSON](metadata/dataset_catalog_87.json) · [QC、标签与来源](docs/DATASET_QC_REPRODUCIBILITY.md) · [English](README.md) · [Pilot 可学习性](analysis/pilot_learnability/README.md)

技术重放已在各声明的数据层验证。这不等同于 raw-read 重建、科学准入决定或训练授权。

## 阅读目录

- `N_samples`：经任务特定 QC 与合并后的序列–标签行数。当前导出每个 canonical sequence 一行，因此 `N_unique_sequences = N_samples`。
- `Length`：模型输入序列的实际最短–最长长度（nt）。单一数值表示所有保留序列均为该长度。
- `CV / protected`：可进入十折交叉验证的行数 / 受保护留出行数；两者之和为 `N_samples`，受保护行永不进入 CV 或训练。
- `Public`（表中“公共”）：已验证存在公共序列/计数、归一化时序或作者 QC 表的重建证据；不表示 raw FASTQ 重放。
- `Bundled`（表中“随包”）：以随包提供的注释表或测量层为起点；不声称上游公共源重建。
- 当前目标均未做 z-score 或 rank 变换，即使历史 ID 中含 `z_log2`。
- 任务列使用简短描述（如 `HepG2 · 定义库 · Rep1`），不显示内部 `F...` 编号；完整任务 ID、版本、源哈希和折计数见 CSV/JSON。

覆盖：**70 个公共源对应 · 17 个 bundled-only 起点 · 共 87 个版本**。81 个既有句柄中 68 个有公共源对应、13 个为 bundled-only；6 个 Rabani 视图为 2 public / 4 bundled。

## 家族索引

[Castillo-Hair](#castillo) · [DaniO5P](#danio) · [David](#david) · [Geisberg](#geisberg) · [MapUTR](#maputr) · [Penta](#penta) · [Rabani](#rabani) · [Sabeti](#sabeti) · [Sample](#sample) · [Su](#su) · [Tria](#tria) · [Virus197](#virus197) · [Akirtava](#yeast_leaders) · [Cuperus](#yeast_random)

## 序列可压缩性与后续可学习性

各任务表新增的是 **pilot 参考层**统计，不是对每个当前发布版本重新测量：覆盖
**81 个非 CoM pilot 任务、243 个留出折**。`b₆ pilot` 为每个被编码核苷酸的 Huffman
码长，`R₆ pilot = b₆ / 2` 是相对固定 2 bit/nt 基线的比例，**越小表示在该协议下
越可压缩**。`N_pilot` 是被测 pilot 的 CV 队列行数，不是当前表格的全量 N。

**† 标记 18 项 pilot 与当前 CV 队列样本数不同的记录；数值只能作为历史 pilot
参考，不能当成当前发布队列的分数。** 其余 63 项仅样本数相同，也未据此宣称序列与
split 逐字节一致。原有发布版本 QC 说明使用不同的比较基线，本次不改写。6 个 Rabani
补充视图未测量，破折号不表示零值。

详见 [计算原理、范围和解释](docs/SEQUENCE_COMPRESSIBILITY_ZH.md)、
[完整 pilot 汇总](analysis/compressibility/results/pilot_summary.csv)、
[逐折结果](analysis/compressibility/results/pilot_folds.csv) 和
[版本/队列对照表](analysis/compressibility/results/catalog_characteristics.csv)。
[可移植计算脚本](analysis/compressibility/compute.py) 不使用数值标签拟合或评价码本。
引入该变量是为了描述固定协议下的序列统计冗余，**不是判定任务质量或可学习性**。
CoM 测量值和逐序列编码数组、序列、标签均不在同步范围内。

### Pilot 可学习性（102 任务 v2）

独立的 **102 任务 × 8 模型 pilot** 已把观测可学习性与留出可压缩性并列报告，
并附计算可行性 ETA 与完整公式推导：**[pilot README](analysis/pilot_learnability/README.md)**。
主分析覆盖 95 个合格数据集、测试折 {0, 3, 7}；总体 Spearman ρ = −0.225
（来源家族 cluster 95% 区间 [−0.746, 0.239]，跨 0），因此**不支持**
“越可压缩就越可学习”的一般结论。该 pilot 与 87 版本目录使用不同队列与协议，
只新增文档，不修改任何目录数值、标签或划分。

## 家族与任务

<a id="castillo"></a>
### [Castillo-Hair 2024](docs/DATASET_QC_REPRODUCIBILITY.md#castillo) · 5′UTR

**4 个任务 · 4/4 public** · H. sapiens（宿主）；合成/设计插入物 · HEK293T、HepG2、T_cell  
**标签** `AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)` · **单位** MRL

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HepG2 · 定义库 · Rep1 | 288,572 | 50 | 288,572 / 0 | 公共 | 1.990828 | 0.995414 | 288,572 |
| T_cell · 定义库 · Rep1 | 349,633 | 50 | 349,632 / 1 | 公共 | 1.989703 | 0.994851 | 349,632 |
| HEK293T · 随机 N25 | 113,199 | 25 | 113,199 / 0 | 公共 | 1.981254 | 0.990627 | 113,199 |
| HEK293T · 随机 N50 | 148,689 | 50 | 148,689 / 0 | 公共 | 1.977503 | 0.988751 | 148,689 |

<a id="danio"></a>
### [Reimão-Pinto / DaniO5P](docs/DATASET_QC_REPRODUCIBILITY.md#danio) · 5′UTR

**4 个任务 · 0/4 public** · D. rerio · 胚胎  
**标签** `log2(author MRL at task hpf)` · **单位** log2(MRL)

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 2 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 | 1.968486 | 0.984243 | 18,021 |
| 4 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 | 1.968486 | 0.984243 | 18,021 |
| 6 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 | 1.968486 | 0.984243 | 18,021 |
| 10 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 | 1.968486 | 0.984243 | 18,021 |

<a id="david"></a>
### [Siegel 2022 (David)](docs/DATASET_QC_REPRODUCIBILITY.md#david) · 3′UTR

**2 个任务 · 2/2 public** · H. sapiens（宿主）；人源/设计插入物 · Beas2B、Jurkat  
**标签** `q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)` · **单位** 保留指数 [0,1]

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| Beas2B | 7,613 | 150–170 | 7,613 / 0 | 公共 | 1.914704† | 0.957352† | 7,231† |
| Jurkat | 30,253 | 150–170 | 30,253 / 0 | 公共 | 1.908647† | 0.954324† | 28,739† |

<a id="geisberg"></a>
### [Geisberg 2014](docs/DATASET_QC_REPRODUCIBILITY.md#geisberg) · 3′UTR

**1 个任务 · 0/1 public** · S. cerevisiae · 酵母内源转录本  
**标签** `supplied native isoform half-life` · **单位** h（小时）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 同工型半衰期 | 21,244 | 1–400 | 21,244 / 0 | 随包 | 1.836992 | 0.918496 | 21,244 |

小时单位是研究者批准的注释约定，不是从 GEO 独立恢复的单位换算。

<a id="maputr"></a>
### [Fu 2024 / MapUTR](docs/DATASET_QC_REPRODUCIBILITY.md#maputr) · 3′UTR

**6 个任务 · 6/6 public** · H. sapiens 衍生等位基因 · HEK293、HeLa  
**标签** `AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]` · **单位** ln RNA/DNA 活性

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HeLa · COSMIC · ALT | 11,929 | 164 | 11,929 / 0 | 公共 | 1.955886† | 0.977943† | 8,805† |
| HeLa · COSMIC · REF | 8,828 | 164 | 8,828 / 0 | 公共 | 1.956330† | 0.978165† | 8,805† |
| HEK293 · gnomAD · ALT | 14,470 | 164 | 14,470 / 0 | 公共 | 1.948301† | 0.974151† | 13,769† |
| HEK293 · gnomAD · REF | 13,699 | 164 | 13,699 / 0 | 公共 | 1.949130† | 0.974565† | 13,696† |
| HeLa · gnomAD · ALT | 14,474 | 164 | 14,474 / 0 | 公共 | 1.948562† | 0.974281† | 13,774† |
| HeLa · gnomAD · REF | 13,702 | 164 | 13,702 / 0 | 公共 | 1.949123† | 0.974562† | 13,700† |

<a id="penta"></a>
### [Therna / ARC Penta](docs/DATASET_QC_REPRODUCIBILITY.md#penta) · 5′UTR

**16 个任务 · 16/16 public** · H. sapiens（细胞系宿主）；设计文库 · 16 个细胞系  
**标签** `ln(1 + E_24h)` · **单位** ln1p 归一化表达

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| BT-474 · 24 h | 24,144 | 50 | 19,305 / 4,839 | 公共 | 1.869598 | 0.934799 | 19,305 |
| HCT15 · 24 h | 24,959 | 50 | 19,966 / 4,993 | 公共 | 1.873921 | 0.936961 | 19,966 |
| HEC-1-A · 24 h | 26,377 | 50 | 21,083 / 5,294 | 公共 | 1.881334 | 0.940667 | 21,083 |
| HT-29 · 24 h | 22,230 | 50 | 17,793 / 4,437 | 公共 | 1.863776 | 0.931888 | 17,793 |
| KATO_III · 24 h | 25,476 | 50 | 20,381 / 5,095 | 公共 | 1.875865 | 0.937932 | 20,381 |
| LS_180 · 24 h | 26,326 | 50 | 21,047 / 5,279 | 公共 | 1.880124 | 0.940062 | 21,047 |
| LoVo · 24 h | 24,457 | 50 | 19,525 / 4,932 | 公共 | 1.870878 | 0.935439 | 19,525 |
| NCI-H1573 · 24 h | 23,837 | 50 | 19,061 / 4,776 | 公共 | 1.869516 | 0.934758 | 19,061 |
| NCI-H2030 · 24 h | 24,786 | 50 | 19,826 / 4,960 | 公共 | 1.872778 | 0.936389 | 19,826 |
| NCI-H2122 · 24 h | 24,450 | 50 | 19,546 / 4,904 | 公共 | 1.871358 | 0.935679 | 19,546 |
| NCI-H23 · 24 h | 24,503 | 50 | 19,565 / 4,938 | 公共 | 1.871114 | 0.935557 | 19,565 |
| NCI-H460 · 24 h | 25,865 | 50 | 20,675 / 5,190 | 公共 | 1.878438 | 0.939219 | 20,675 |
| PANC-1 · 24 h | 22,281 | 50 | 17,820 / 4,461 | 公共 | 1.863365 | 0.931682 | 17,820 |
| SW1417 · 24 h | 24,348 | 50 | 19,475 / 4,873 | 公共 | 1.871711 | 0.935856 | 19,475 |
| SW480 · 24 h | 27,012 | 50 | 21,617 / 5,395 | 公共 | 1.884783 | 0.942391 | 21,617 |
| SW48 · 24 h | 25,696 | 50 | 20,559 / 5,137 | 公共 | 1.876986 | 0.938493 | 20,559 |

<a id="rabani"></a>
### [Rabani 2017](docs/DATASET_QC_REPRODUCIBILITY.md#rabani) · 3′UTR

**2 个任务 + 6 个视图 · 4/8 public** · D. rerio（宿主）；内源/设计插入物 · 胚胎、卵母细胞  
**标签** AM 视图：`AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta：`ln((ln(2)/median_files(beta)) / 1 h)` · **单位** ln 半衰期（1 h）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 胚胎 · A− · 平均 log 半衰期 | 79,759 | 110 | 79,759 / 0 | 公共 | 1.941747† | 0.970874† | 89,044† |
| 卵母细胞 · A− · 平均 log 半衰期 | 66,430 | 110 | 66,430 / 0 | 公共 | 1.960126† | 0.980063† | 43,591† |
| 胚胎 · A+ · 平均 log 半衰期 [extra] | 89,044 | 110 | 89,044 / 0 | 公共 | — | — | 未计算 |
| 卵母细胞 · A+ · 平均 log 半衰期 [extra] | 43,591 | 110 | 43,591 / 0 | 公共 | — | — | 未计算 |
| 胚胎 · A− · median beta [extra] | 79,759 | 110 | 79,759 / 0 | 随包 | — | — | 未计算 |
| 胚胎 · A+ · median beta [extra] | 89,044 | 110 | 89,044 / 0 | 随包 | — | — | 未计算 |
| 卵母细胞 · A− · median beta [extra] | 66,430 | 110 | 66,430 / 0 | 随包 | — | — | 未计算 |
| 卵母细胞 · A+ · median beta [extra] | 43,591 | 110 | 43,591 / 0 | 随包 | — | — | 未计算 |

`[extra]` 表示备选条件/聚合视图，不是独立实验。A+/A− 表示多聚腺苷化状态，不是修饰核苷酸。

<a id="sabeti"></a>
### [Griesemer 2021 / Sabeti](docs/DATASET_QC_REPRODUCIBILITY.md#sabeti) · 3′UTR

**6 个任务 · 6/6 public** · H. sapiens 衍生等位基因 · 6 个细胞系  
**标签** `AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)` · **单位** log2 RNA/DNA 活性

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| GM12878 | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941691† | 0.970845† | 29,816† |
| HEK293FT | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941652† | 0.970826† | 29,812† |
| HEPG2 | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941691† | 0.970845† | 29,816† |
| HMEC | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941691† | 0.970845† | 29,816† |
| K562 | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941691† | 0.970845† | 29,816† |
| SKNSH | 30,058 | 16–101 | 30,058 / 0 | 公共 | 1.941691† | 0.970845† | 29,816† |

<a id="sample"></a>
### [Sample 2019](docs/DATASET_QC_REPRODUCIBILITY.md#sample) · 5′UTR

**4 个任务 · 0/4 public** · H. sapiens（宿主）；合成/人源插入物 · HEK293T  
**标签** `AM_available_reps[AM_same-sequence-within-rep(author MRL)]` · **单位** MRL

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 设计库 | 100,017 | 50 | 99,301 / 716 | 随包 | 1.949777 | 0.974889 | 99,301 |
| 未修饰 eGFP | 308,882 | 50 | 308,882 / 0 | 随包 | 1.990346 | 0.995173 | 308,882 |
| mCherry | 210,641 | 50 | 210,641 / 0 | 随包 | 1.999908 | 0.999954 | 210,641 |
| 变长 25–100 nt | 106,530 | 25–100 | 106,522 / 8 | 随包 | 1.996697 | 0.998348 | 106,522 |

varying-length 任务合并了原五个子集；`subset` 保留为行级字段。历史子集任务保留在当前 87 版本目录之外。四个任务都从审计后的 bundled 测量层出发；不声称 raw-read 重建。

<a id="su"></a>
### [Su 2025](docs/DATASET_QC_REPRODUCIBILITY.md#su) · 3′UTR

**2 个任务 · 1/2 public** · H. sapiens（宿主）；人源/设计插入物 · HEK293T、SHSY5Y  
**标签** `ln(author half_life_min / 1 min)` · **单位** ln 半衰期（1 min）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HEK293T | 2,280 | 121–143 | 2,280 / 0 | 随包 | 1.866946 | 0.933473 | 2,280 |
| SHSY5Y | 3,198 | 121–150 | 3,198 / 0 | 公共 | 1.866793 | 0.933396 | 3,198 |

SHSY5Y 任务已验证公共源对应；其便捷路线仍从 bundled 注释开始。

<a id="tria"></a>
### [Therna / ARC Tria](docs/DATASET_QC_REPRODUCIBILITY.md#tria) · 3′UTR

**30 个任务 · 30/30 public** · H. sapiens（细胞系宿主）；设计文库 · 30 个细胞系  
**标签** `-ln(1 + k / (1 h^-1))` · **单位** 负 ln1p 衰减率

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| A-172 | 23,840 | 240 | 23,840 / 0 | 公共 | 1.937490 | 0.968745 | 23,840 |
| A-427 | 20,311 | 240 | 20,311 / 0 | 公共 | 1.938836 | 0.969418 | 20,311 |
| A498 | 23,138 | 240 | 23,138 / 0 | 公共 | 1.937514 | 0.968757 | 23,138 |
| A549 | 24,400 | 240 | 24,400 / 0 | 公共 | 1.937440 | 0.968720 | 24,400 |
| AsPC-1 | 23,008 | 240 | 23,008 / 0 | 公共 | 1.937686 | 0.968843 | 23,008 |
| BT-474 | 22,480 | 240 | 22,480 / 0 | 公共 | 1.938354 | 0.969177 | 22,480 |
| C-33A | 21,197 | 240 | 21,197 / 0 | 公共 | 1.938245 | 0.969122 | 21,197 |
| C32 | 24,482 | 240 | 24,482 / 0 | 公共 | 1.937258 | 0.968629 | 24,482 |
| H4 | 23,103 | 240 | 23,103 / 0 | 公共 | 1.937820 | 0.968910 | 23,103 |
| HOP62 | 24,311 | 240 | 24,311 / 0 | 公共 | 1.937374 | 0.968687 | 24,311 |
| HT-29 | 21,666 | 240 | 21,666 / 0 | 公共 | 1.936938 | 0.968469 | 21,666 |
| Hs_766T | 23,221 | 240 | 23,221 / 0 | 公共 | 1.937776 | 0.968888 | 23,221 |
| J82 | 23,994 | 240 | 23,994 / 0 | 公共 | 1.937511 | 0.968756 | 23,994 |
| KATO_III | 19,738 | 240 | 19,738 / 0 | 公共 | 1.938328 | 0.969164 | 19,738 |
| LOX-IMVI | 23,708 | 240 | 23,708 / 0 | 公共 | 1.937637 | 0.968819 | 23,708 |
| LS_180 | 22,960 | 240 | 22,960 / 0 | 公共 | 1.937903 | 0.968951 | 22,960 |
| LoVo | 23,280 | 240 | 23,280 / 0 | 公共 | 1.938037 | 0.969018 | 23,280 |
| MIA_PaCa-2 | 21,488 | 240 | 21,488 / 0 | 公共 | 1.938061 | 0.969031 | 21,488 |
| NCI-H1792 | 23,476 | 240 | 23,476 / 0 | 公共 | 1.937863 | 0.968931 | 23,476 |
| NCI-H2030 | 24,503 | 240 | 24,503 / 0 | 公共 | 1.937579 | 0.968789 | 24,503 |
| NCI-H2122 | 23,221 | 240 | 23,221 / 0 | 公共 | 1.937910 | 0.968955 | 23,221 |
| NCI-H23 | 24,150 | 240 | 24,150 / 0 | 公共 | 1.937598 | 0.968799 | 24,150 |
| NCI-H460 | 24,737 | 240 | 24,737 / 0 | 公共 | 1.937096 | 0.968548 | 24,737 |
| PANC-1 | 19,046 | 240 | 19,046 / 0 | 公共 | 1.935369 | 0.967685 | 19,046 |
| RPMI-7951 | 19,740 | 240 | 19,740 / 0 | 公共 | 1.938569 | 0.969284 | 19,740 |
| SW48 | 23,078 | 240 | 23,078 / 0 | 公共 | 1.937942 | 0.968971 | 23,078 |
| SW480 | 23,177 | 240 | 23,177 / 0 | 公共 | 1.937627 | 0.968814 | 23,177 |
| SW_1271 | 24,306 | 240 | 24,306 / 0 | 公共 | 1.937532 | 0.968766 | 24,306 |
| SW_900 | 23,552 | 240 | 23,552 / 0 | 公共 | 1.937831 | 0.968915 | 23,552 |
| hTERT-HPNE | 24,199 | 240 | 24,199 / 0 | 公共 | 1.937444 | 0.968722 | 24,199 |

<a id="virus197"></a>
### [Virus197](docs/DATASET_QC_REPRODUCIBILITY.md#virus197) · 3′UTR

**2 个任务 · 0/2 public** · 病毒插入物；人源检测宿主 · HEK293T  
**标签** `log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))` · **单位** log2 CPM 保留

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 突变 UMI | 4,655 | 224–230 | 4,655 / 0 | 随包 | 1.352319 | 0.676159 | 4,655 |
| secondary baseMean>10 | 4,505 | 197 | 4,505 / 0 | 随包 | 1.995696† | 0.997848† | 3,059† |

宿主与 RNA 修饰来源仍为限定状态；技术封装不解除科学 HOLD。

<a id="yeast_leaders"></a>
### [Akirtava 2025](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_leaders) · 5′UTR

**1 个任务 · 0/1 public** · S. cerevisiae · 酵母  
**标签** `mean(Rep1YFP, Rep2YFP, Rep3YFP)` · **单位** 归一化 YFP

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 天然 mean YFP | 11,027 | 6–184 | 11,027 / 0 | 随包 | 1.805731† | 0.902866† | 9,382† |

<a id="yeast_random"></a>
### [Cuperus 2017](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_random) · 5′UTR

**1 个任务 · 1/1 public** · S. cerevisiae（宿主）；随机插入物 · BY4741  
**标签** `author growth/enrichment score` · **单位** 生长分数

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 生长率 | 489,348 | 50 | 489,348 / 0 | 公共 | 1.997438 | 0.998719 | 489,348 |

## QC 与独立复现

阅读 [独立 QC 与复现指南](docs/DATASET_QC_REPRODUCIBILITY.md)，其中列出原始论文引用、数据起点、当前配置、公式、重复策略、门槛与限制。本页表格由 [tools/render_dataset_catalog.py](tools/render_dataset_catalog.py) 从 CSV 生成；使用 `--check` 可确认仓库中的 README 已同步。

安装 [核心依赖](requirements.lock) 与 [公共源整合依赖](integrations/requirements-public-source.lock)（两个独立环境）。然后选择一个家族路线：

```bash
export PYTHON_CORE_BIN=/path/to/core/environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source/environment/bin/python
bash current/castillo/run.sh /path/to/new/castillo_output
```

14 个家族均有 `current/<family>/run.sh`；Rabani median-beta 使用 `current/rabani_median/run.sh`。请使用全新输出目录。历史 `experiments/` README 仅作溯源保留，可能描述旧状态；当前候选以 current 路线和 catalog 为准。

另见 [Virus197 原始处理脚本整理与计数重放](integrations/virus197_raw_v3/README_ZH.md)，
包含 CPU 合成演示；不宣称 FASTQ 全链路通过，也不改变 benchmark 数据集。

## 评估与发布状态

Random 10-fold IID 将相同 canonical sequence 保持在同一折；Group-OOD 结果是独立协议。87 个版本均通过精确跨折重复检查（0 失败）。受保护成员（Penta lockbox 与 Sample varying-length 的 8 条）保持不变。源/QC 验证与训练资格分开；未进行模型训练或自动科学准入。17 个既有任务版本与历史队列/标签不同，均有显式版本记录。原始注册表与正式历史 split 未改变。

原有重建回归套件包含 75 项检查，其中 4 项为合并专用检查；新增 13 项可压缩性/导出边界及 12 项 Virus 计数重放检查，本次验证共 100 项通过。Sample 合并不构成新的 raw-data 重建。数据表在独立数据候选中分发；catalog 中的 `data_bundle_relative_path` 解析到该数据包，而不是本代码仓库。本 README 不声称数据包已作为 Release 托管或已有 GitHub 下载 URL。

## 引用与许可

使用任何家族时请引用原始论文；DOI 链接见 [家族方法与来源](docs/DATASET_QC_REPRODUCIBILITY.md)。原始代码遵循 [LICENSE](LICENSE)。作者数据保留来源特定条款；代码 MIT 不授予对上游数据集的整体再分发权。
