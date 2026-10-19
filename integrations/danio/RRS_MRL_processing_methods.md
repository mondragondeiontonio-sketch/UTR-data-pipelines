# 引用
https://www.sciencedirect.com/science/article/pii/S1534580724007779?via%3Dihub=#sec8
# 实验流程：
不同 5′UTR reporter 混在同一个 mRNA 文库里（5UTR-cds-3UTR,cds-3UTR固定，'5UTR来源于天然斑马鱼5UTR的占library的74%,基于天然UTR突变来的占比约13%',）
        ↓
注射到斑马鱼胚胎
        ↓
取样并做 polysome profiling
        ↓
把 total RNA、80S、LMW、HMW 等组分分开
        ↓
提取 RNA，IVT / 建库
        ↓
用 NGS 读出每个 fraction 里每条 5′UTR reporter 的 reads 数
        ↓
得到每条 5′UTR 在不同 fraction 中的 TPM
# RRS / MRL 数据处理方法说明

  ┌─────────────────────────────┬──────────────────────────────────────────────┐
  │            指标             │                      值                      │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ TPM 输入 insert 数          │ 18,154                                       │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ 注释表 insert 数            │ 18,021                                       │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ 合并后 insert 数            │ 18,021                                       │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ 重复 insert_id / insert_seq │ 0 / 0                                        │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ TPM 仅存在 (未合并)           │ 133 (已输出到 qc/insert_ids_only_in_tpm.tsv) │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ log2_RRS 标签               │ 12 (80S/LMW/HMW × 2/4/6/10 hpf)              │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ log2_MRL 标签               │ 4 (2/4/6/10 hpf)                             │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ All labels non-missing      │ 是                                           │
  ├─────────────────────────────┼──────────────────────────────────────────────┤
  │ Split (chr-based)           │ train 14,313 / valid 1,808 / test 1,900      │
  └─────────────────────────────┴──────────────────────────────────────────────┘
## 1. 实验思路简要概括

本实验构建了一个 5′UTR reporter mRNA 文库，其中 5′UTR 是唯一的可变序列，reporter CDS 和 3′UTR 固定不变。
通过体外转录（IVT）合成外源 mRNA 文库，注射到斑马鱼早期胚胎中。
在 2、4、6、10 hpf（hours post-fertilization，体外受精后X h）四个发育时间点收集胚胎样本，进行 polysome profiling，
将 reporter mRNA 按核糖体负载状态分为四个组分：

- **total/input**：总 RNA / 上样 input
- **80S**：80S 单核糖体组分（原命名 frac1）
- **LMW**：低分子量多聚核糖体组分（原命名 frac2）
- **HMW**：高分子量多聚核糖体组分（原命名 frac3）

随后通过 NGS（next-generation sequencing）定量每条 insert 在不同组分中的 TPM（transcripts per million），
进一步计算 RRS（Ribosome Recruitment Score）和 MRL（Mean Ribosome Load），
用于衡量不同 5′UTR 对核糖体招募和翻译负载的影响。

## 2. 列名含义对照表

| 原始列名模式 | 处理后含义 | 是否用于主分析 |
|---|---|---|
| `nd_TPM_mapped_*` | 未去重 TPM（non-deduplicated） | 否，仅可作 QC |
| `TPM_mapped_input_*` | total RNA / input TPM | 是 |
| `TPM_mapped_frac1_*` | 80S monosome TPM | 是 |
| `TPM_mapped_frac2_*` | LMW polysome TPM | 是 |
| `TPM_mapped_frac3_*` | HMW polysome TPM | 是 |

**命名对应关系：**

```
frac1 → 80S
frac2 → LMW
frac3 → HMW
input → total
```

## 3. Geometric Mean 计算公式

对每个 `insert_id × time_hpf × fraction` 组合，将三个重复（repA / repB / repC）的 TPM 合并为 geometric mean：

先 log2(TPM)，再对 repA/B/C 求 mean

## 4. log2_TPM 计算公式

```
log2_TPM_{fraction, t} = log2(GM_TPM_{fraction, t} + ε)
```

## 5. RRS（Ribosome Recruitment Score）计算公式

RRS 是组分特异性的核糖体招募得分，表示某条 5′UTR reporter mRNA 在某个核糖体相关组分中相对于 total RNA 的富集程度。

```
log2_RRS_{fraction, t} = log2_TPM_{fraction, t} - log2_TPM_{total, t}
```

其中 `fraction ∈ {80S, LMW, HMW}`，t ∈ {2, 4, 6, 10} hpf。

## 6. MRL（Mean Ribosome Load）计算公式

MRL 是平均核糖体负载指标，将 80S、LMW、HMW 三个组分按估计的核糖体数量加权合并。

**权重：**

| 组分 | 核糖体权重 |
|---|---|
| 80S | 1 |
| LMW | 3.5 |
| HMW | 8 |

**计算公式（由 GM_TPM 出发）：**

```
ratio_fraction_t = (GM_TPM_fraction_t + ε) / (GM_TPM_total_t + ε)

MRL_t = ratio_80S_t × 1 + ratio_LMW_t × 3.5 + ratio_HMW_t × 8
```

**等价形式（由 log2_RRS 出发）：**

```
MRL_t = 2^(log2_RRS_80S_t) × 1 + 2^(log2_RRS_LMW_t) × 3.5 + 2^(log2_RRS_HMW_t) × 8
```

**log2 转换：**

```
log2_MRL_t = log2(MRL_t + ε)
```

## 7. RRS 与 MRL 的区别

| 维度 | RRS | MRL |
|---|---|---|
| 定义 | 组分特异性核糖体招募得分 | 综合平均核糖体负载 |
| 计算方法 | log2(组分 TPM) − log2(total TPM) | 加权合并 80S / LMW / HMW RRS |
| 产出形式 | 每组分 × 每时间点各一个值（3 × 4 = 12 个） | 每时间点一个值（4 个） |
| 生物学含义 | 特定 polysome 组分中相对于 input 的富集 | 整体翻译效率 / 核糖体负载量 |
| 对 fine-tune 的用途 | 可作为多任务学习标签 | 可作为统一的主标签 |

- RRS 更接近实验观测到的组分特异性 readout，直接反映 5′UTR 对特定核糖体状态的招募能力。
- MRL 是从 RRS / TPM 派生的综合翻译负载指标，反映了 5′UTR 的整体翻译效率。
- 对 5UTR-FM fine-tune 来说，log2_RRS 可作为多任务标签（12 个），log2_MRL 可作为统一主标签（4 个时间点）。

## 8. z-score 标准化说明

**重要原则：不要直接对 TPM 做 z-score。**

TPM 是样本内相对丰度，不能直接作为最终功能标签。必须先计算 log2_RRS 和 log2_MRL，
然后仅在训练集上计算均值和标准差，再对训练集、验证集、测试集使用同一组训练集参数进行标准化。

**z-score 计算公式：**

```
z_label = (label − mean_train) / std_train
```

- `mean_train` 和 `std_train` 仅在训练集上计算。
- 验证集和测试集不能单独计算 z-score，否则会产生数据泄漏。
- 标准化的标签可用于 5UTR-FM 的 fine-tune 训练。

## 9. 数据划分策略

优先按染色体（chr）分组划分，避免同一染色体来源的 insert 在训练集和测试集之间产生过强泄漏。
划分比例为 train : valid : test = 80 : 10 : 10。

## 10. 输出文件列表

- **processed/Zb_5UTR_MPRA_labels_merged.tsv.gz** — 标签表与注释合并后的完整数据
- **processed/zscore/Zb_5UTR_MPRA_labels_trainset_zscore.tsv.gz** — 训练集 z-score 标准化后的标签
- **processed/zscore/zscore_stats_train_only.tsv** — 训练集各标签的 mean/std 统计
- **processed/zscore/split_assignment.tsv** — train / valid / test 划分记录
- **qc/column_summary.tsv** — 列处理统计
- **qc/missing_expected_tpm_columns.tsv** — 缺失的期望 TPM 列
- **qc/tpm_nonzero_replicate_summary.tsv** — 各组合非零重复数统计
- **qc/label_missingness_summary.tsv** — 标签缺失情况与基本统计
- **qc/duplicate_insert_seq.tsv** — 重复 insert_seq 汇总
- **qc/duplicate_insert_seq_expanded.tsv** — 重复 insert_seq 展开明细
- **qc/insert_ids_only_in_tpm.tsv** — 仅存在于 TPM 表中的 insert_id
- **qc/insert_ids_only_in_annotation.tsv** — 仅存在于注释表中的 insert_id
- **qc/basic_summary.tsv** — 核心统计汇总
