# EXACT_UTR — 数据集目录

面向 **14 个非 CoM 实验家族：81 个既有任务句柄 + 6 个 Rabani 补充视图 = 87 个任务版本** 的研究目录与可复现处理集合。CoM 已排除。

快照 **2026-10-19** · 源候选 **Sample merge R3** · [CSV](metadata/dataset_catalog_87.csv) · [JSON](metadata/dataset_catalog_87.json) · [QC、标签与来源](docs/DATASET_QC_REPRODUCIBILITY.md) · [English](README.md)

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

## 家族与任务

<a id="castillo"></a>
### [Castillo-Hair 2024](docs/DATASET_QC_REPRODUCIBILITY.md#castillo) · 5′UTR

**4 个任务 · 4/4 public** · H. sapiens（宿主）；合成/设计插入物 · HEK293T、HepG2、T_cell  
**标签** `AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)` · **单位** MRL

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| HepG2 · 定义库 · Rep1 | 288,572 | 50 | 288,572 / 0 | 公共 |
| T_cell · 定义库 · Rep1 | 349,633 | 50 | 349,632 / 1 | 公共 |
| HEK293T · 随机 N25 | 113,199 | 25 | 113,199 / 0 | 公共 |
| HEK293T · 随机 N50 | 148,689 | 50 | 148,689 / 0 | 公共 |

<a id="danio"></a>
### [Reimão-Pinto / DaniO5P](docs/DATASET_QC_REPRODUCIBILITY.md#danio) · 5′UTR

**4 个任务 · 0/4 public** · D. rerio · 胚胎  
**标签** `log2(author MRL at task hpf)` · **单位** log2(MRL)

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 2 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 |
| 4 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 |
| 6 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 |
| 10 hpf | 18,021 | 15–238 | 18,021 / 0 | 随包 |

<a id="david"></a>
### [Siegel 2022 (David)](docs/DATASET_QC_REPRODUCIBILITY.md#david) · 3′UTR

**2 个任务 · 2/2 public** · H. sapiens（宿主）；人源/设计插入物 · Beas2B、Jurkat  
**标签** `q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)` · **单位** 保留指数 [0,1]

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| Beas2B | 7,613 | 150–170 | 7,613 / 0 | 公共 |
| Jurkat | 30,253 | 150–170 | 30,253 / 0 | 公共 |

<a id="geisberg"></a>
### [Geisberg 2014](docs/DATASET_QC_REPRODUCIBILITY.md#geisberg) · 3′UTR

**1 个任务 · 0/1 public** · S. cerevisiae · 酵母内源转录本  
**标签** `supplied native isoform half-life` · **单位** h（小时）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 同工型半衰期 | 21,244 | 1–400 | 21,244 / 0 | 随包 |

小时单位是研究者批准的注释约定，不是从 GEO 独立恢复的单位换算。

<a id="maputr"></a>
### [Fu 2024 / MapUTR](docs/DATASET_QC_REPRODUCIBILITY.md#maputr) · 3′UTR

**6 个任务 · 6/6 public** · H. sapiens 衍生等位基因 · HEK293、HeLa  
**标签** `AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]` · **单位** ln RNA/DNA 活性

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| HeLa · COSMIC · ALT | 11,929 | 164 | 11,929 / 0 | 公共 |
| HeLa · COSMIC · REF | 8,828 | 164 | 8,828 / 0 | 公共 |
| HEK293 · gnomAD · ALT | 14,470 | 164 | 14,470 / 0 | 公共 |
| HEK293 · gnomAD · REF | 13,699 | 164 | 13,699 / 0 | 公共 |
| HeLa · gnomAD · ALT | 14,474 | 164 | 14,474 / 0 | 公共 |
| HeLa · gnomAD · REF | 13,702 | 164 | 13,702 / 0 | 公共 |

<a id="penta"></a>
### [Therna / ARC Penta](docs/DATASET_QC_REPRODUCIBILITY.md#penta) · 5′UTR

**16 个任务 · 16/16 public** · H. sapiens（细胞系宿主）；设计文库 · 16 个细胞系  
**标签** `ln(1 + E_24h)` · **单位** ln1p 归一化表达

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| BT-474 · 24 h | 24,144 | 50 | 19,305 / 4,839 | 公共 |
| HCT15 · 24 h | 24,959 | 50 | 19,966 / 4,993 | 公共 |
| HEC-1-A · 24 h | 26,377 | 50 | 21,083 / 5,294 | 公共 |
| HT-29 · 24 h | 22,230 | 50 | 17,793 / 4,437 | 公共 |
| KATO_III · 24 h | 25,476 | 50 | 20,381 / 5,095 | 公共 |
| LS_180 · 24 h | 26,326 | 50 | 21,047 / 5,279 | 公共 |
| LoVo · 24 h | 24,457 | 50 | 19,525 / 4,932 | 公共 |
| NCI-H1573 · 24 h | 23,837 | 50 | 19,061 / 4,776 | 公共 |
| NCI-H2030 · 24 h | 24,786 | 50 | 19,826 / 4,960 | 公共 |
| NCI-H2122 · 24 h | 24,450 | 50 | 19,546 / 4,904 | 公共 |
| NCI-H23 · 24 h | 24,503 | 50 | 19,565 / 4,938 | 公共 |
| NCI-H460 · 24 h | 25,865 | 50 | 20,675 / 5,190 | 公共 |
| PANC-1 · 24 h | 22,281 | 50 | 17,820 / 4,461 | 公共 |
| SW1417 · 24 h | 24,348 | 50 | 19,475 / 4,873 | 公共 |
| SW480 · 24 h | 27,012 | 50 | 21,617 / 5,395 | 公共 |
| SW48 · 24 h | 25,696 | 50 | 20,559 / 5,137 | 公共 |

<a id="rabani"></a>
### [Rabani 2017](docs/DATASET_QC_REPRODUCIBILITY.md#rabani) · 3′UTR

**2 个任务 + 6 个视图 · 4/8 public** · D. rerio（宿主）；内源/设计插入物 · 胚胎、卵母细胞  
**标签** AM 视图：`AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta：`ln((ln(2)/median_files(beta)) / 1 h)` · **单位** ln 半衰期（1 h）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 胚胎 · A− · 平均 log 半衰期 | 79,759 | 110 | 79,759 / 0 | 公共 |
| 卵母细胞 · A− · 平均 log 半衰期 | 66,430 | 110 | 66,430 / 0 | 公共 |
| 胚胎 · A+ · 平均 log 半衰期 [extra] | 89,044 | 110 | 89,044 / 0 | 公共 |
| 卵母细胞 · A+ · 平均 log 半衰期 [extra] | 43,591 | 110 | 43,591 / 0 | 公共 |
| 胚胎 · A− · median beta [extra] | 79,759 | 110 | 79,759 / 0 | 随包 |
| 胚胎 · A+ · median beta [extra] | 89,044 | 110 | 89,044 / 0 | 随包 |
| 卵母细胞 · A− · median beta [extra] | 66,430 | 110 | 66,430 / 0 | 随包 |
| 卵母细胞 · A+ · median beta [extra] | 43,591 | 110 | 43,591 / 0 | 随包 |

`[extra]` 表示备选条件/聚合视图，不是独立实验。A+/A− 表示多聚腺苷化状态，不是修饰核苷酸。

<a id="sabeti"></a>
### [Griesemer 2021 / Sabeti](docs/DATASET_QC_REPRODUCIBILITY.md#sabeti) · 3′UTR

**6 个任务 · 6/6 public** · H. sapiens 衍生等位基因 · 6 个细胞系  
**标签** `AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)` · **单位** log2 RNA/DNA 活性

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| GM12878 | 30,058 | 16–101 | 30,058 / 0 | 公共 |
| HEK293FT | 30,058 | 16–101 | 30,058 / 0 | 公共 |
| HEPG2 | 30,058 | 16–101 | 30,058 / 0 | 公共 |
| HMEC | 30,058 | 16–101 | 30,058 / 0 | 公共 |
| K562 | 30,058 | 16–101 | 30,058 / 0 | 公共 |
| SKNSH | 30,058 | 16–101 | 30,058 / 0 | 公共 |

<a id="sample"></a>
### [Sample 2019](docs/DATASET_QC_REPRODUCIBILITY.md#sample) · 5′UTR

**4 个任务 · 0/4 public** · H. sapiens（宿主）；合成/人源插入物 · HEK293T  
**标签** `AM_available_reps[AM_same-sequence-within-rep(author MRL)]` · **单位** MRL

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 设计库 | 100,017 | 50 | 99,301 / 716 | 随包 |
| 未修饰 eGFP | 308,882 | 50 | 308,882 / 0 | 随包 |
| mCherry | 210,641 | 50 | 210,641 / 0 | 随包 |
| 变长 25–100 nt | 106,530 | 25–100 | 106,522 / 8 | 随包 |

varying-length 任务合并了原五个子集；`subset` 保留为行级字段。历史子集任务保留在当前 87 版本目录之外。四个任务都从审计后的 bundled 测量层出发；不声称 raw-read 重建。

<a id="su"></a>
### [Su 2025](docs/DATASET_QC_REPRODUCIBILITY.md#su) · 3′UTR

**2 个任务 · 1/2 public** · H. sapiens（宿主）；人源/设计插入物 · HEK293T、SHSY5Y  
**标签** `ln(author half_life_min / 1 min)` · **单位** ln 半衰期（1 min）

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| HEK293T | 2,280 | 121–143 | 2,280 / 0 | 随包 |
| SHSY5Y | 3,198 | 121–150 | 3,198 / 0 | 公共 |

SHSY5Y 任务已验证公共源对应；其便捷路线仍从 bundled 注释开始。

<a id="tria"></a>
### [Therna / ARC Tria](docs/DATASET_QC_REPRODUCIBILITY.md#tria) · 3′UTR

**30 个任务 · 30/30 public** · H. sapiens（细胞系宿主）；设计文库 · 30 个细胞系  
**标签** `-ln(1 + k / (1 h^-1))` · **单位** 负 ln1p 衰减率

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| A-172 | 23,840 | 240 | 23,840 / 0 | 公共 |
| A-427 | 20,311 | 240 | 20,311 / 0 | 公共 |
| A498 | 23,138 | 240 | 23,138 / 0 | 公共 |
| A549 | 24,400 | 240 | 24,400 / 0 | 公共 |
| AsPC-1 | 23,008 | 240 | 23,008 / 0 | 公共 |
| BT-474 | 22,480 | 240 | 22,480 / 0 | 公共 |
| C-33A | 21,197 | 240 | 21,197 / 0 | 公共 |
| C32 | 24,482 | 240 | 24,482 / 0 | 公共 |
| H4 | 23,103 | 240 | 23,103 / 0 | 公共 |
| HOP62 | 24,311 | 240 | 24,311 / 0 | 公共 |
| HT-29 | 21,666 | 240 | 21,666 / 0 | 公共 |
| Hs_766T | 23,221 | 240 | 23,221 / 0 | 公共 |
| J82 | 23,994 | 240 | 23,994 / 0 | 公共 |
| KATO_III | 19,738 | 240 | 19,738 / 0 | 公共 |
| LOX-IMVI | 23,708 | 240 | 23,708 / 0 | 公共 |
| LS_180 | 22,960 | 240 | 22,960 / 0 | 公共 |
| LoVo | 23,280 | 240 | 23,280 / 0 | 公共 |
| MIA_PaCa-2 | 21,488 | 240 | 21,488 / 0 | 公共 |
| NCI-H1792 | 23,476 | 240 | 23,476 / 0 | 公共 |
| NCI-H2030 | 24,503 | 240 | 24,503 / 0 | 公共 |
| NCI-H2122 | 23,221 | 240 | 23,221 / 0 | 公共 |
| NCI-H23 | 24,150 | 240 | 24,150 / 0 | 公共 |
| NCI-H460 | 24,737 | 240 | 24,737 / 0 | 公共 |
| PANC-1 | 19,046 | 240 | 19,046 / 0 | 公共 |
| RPMI-7951 | 19,740 | 240 | 19,740 / 0 | 公共 |
| SW48 | 23,078 | 240 | 23,078 / 0 | 公共 |
| SW480 | 23,177 | 240 | 23,177 / 0 | 公共 |
| SW_1271 | 24,306 | 240 | 24,306 / 0 | 公共 |
| SW_900 | 23,552 | 240 | 23,552 / 0 | 公共 |
| hTERT-HPNE | 24,199 | 240 | 24,199 / 0 | 公共 |

<a id="virus197"></a>
### [Virus197](docs/DATASET_QC_REPRODUCIBILITY.md#virus197) · 3′UTR

**2 个任务 · 0/2 public** · 病毒插入物；人源检测宿主 · HEK293T  
**标签** `log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))` · **单位** log2 CPM 保留

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 突变 UMI | 4,655 | 224–230 | 4,655 / 0 | 随包 |
| secondary baseMean>10 | 4,505 | 197 | 4,505 / 0 | 随包 |

宿主与 RNA 修饰来源仍为限定状态；技术封装不解除科学 HOLD。

<a id="yeast_leaders"></a>
### [Akirtava 2025](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_leaders) · 5′UTR

**1 个任务 · 0/1 public** · S. cerevisiae · 酵母  
**标签** `mean(Rep1YFP, Rep2YFP, Rep3YFP)` · **单位** 归一化 YFP

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 天然 mean YFP | 11,027 | 6–184 | 11,027 / 0 | 随包 |

<a id="yeast_random"></a>
### [Cuperus 2017](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_random) · 5′UTR

**1 个任务 · 1/1 public** · S. cerevisiae（宿主）；随机插入物 · BY4741  
**标签** `author growth/enrichment score` · **单位** 生长分数

| 任务 | N_samples | 长度 (nt) | CV / protected | 复现 |
|---|---:|---:|---:|---|
| 生长率 | 489,348 | 50 | 489,348 / 0 | 公共 |

## QC 与独立复现

阅读 [独立 QC 与复现指南](docs/DATASET_QC_REPRODUCIBILITY.md)，其中列出原始论文引用、数据起点、当前配置、公式、重复策略、门槛与限制。本页表格由 [tools/render_dataset_catalog.py](tools/render_dataset_catalog.py) 从 CSV 生成；使用 `--check` 可确认仓库中的 README 已同步。

安装 [核心依赖](requirements.lock) 与 [公共源整合依赖](integrations/requirements-public-source.lock)（两个独立环境）。然后选择一个家族路线：

```bash
export PYTHON_CORE_BIN=/path/to/core/environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source/environment/bin/python
bash current/castillo/run.sh /path/to/new/castillo_output
```

14 个家族均有 `current/<family>/run.sh`；Rabani median-beta 使用 `current/rabani_median/run.sh`。请使用全新输出目录。历史 `experiments/` README 仅作溯源保留，可能描述旧状态；当前候选以 current 路线和 catalog 为准。

## 评估与发布状态

Random 10-fold IID 将相同 canonical sequence 保持在同一折；Group-OOD 结果是独立协议。87 个版本均通过精确跨折重复检查（0 失败）。受保护成员（Penta lockbox 与 Sample varying-length 的 8 条）保持不变。源/QC 验证与训练资格分开；未进行模型训练或自动科学准入。17 个既有任务版本与历史队列/标签不同，均有显式版本记录。原始注册表与正式历史 split 未改变。

当前回归套件 75 项测试通过，其中 4 项为合并专用检查。Sample 合并不构成新的 raw-data 重建。数据表在独立数据候选中分发；catalog 中的 `data_bundle_relative_path` 解析到该数据包，而不是本代码仓库。本 README 不声称数据包已作为 Release 托管或已有 GitHub 下载 URL。

## 引用与许可

使用任何家族时请引用原始论文；DOI 链接见 [家族方法与来源](docs/DATASET_QC_REPRODUCIBILITY.md)。原始代码遵循 [LICENSE](LICENSE)。作者数据保留来源特定条款；代码 MIT 不授予对上游数据集的整体再分发权。
