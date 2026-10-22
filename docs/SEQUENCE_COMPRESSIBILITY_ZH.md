# 序列可压缩性：计算原理、范围与解释

[English](SEQUENCE_COMPRESSIBILITY.md)

## 为什么引入这个变量

不同数据集不仅有样本量、细胞、实验终点、标签噪声与划分方式的差异，其输入序列的
统计分布也不同。随机文库、受约束设计、重复 backbone 文库可能有不同的局部冗余。
固定编码协议的码长可以提供一个**不使用数值标签的输入层描述量**，近似考察所选
编码器能够利用的 `P(X)` 结构，而不是仅按数据集大小比较任务。

可学习性则涉及 `P(Y|X)`，还受模型集合、训练样本量、测量噪声与评估协议影响。
重复序列的标签仍可能很难预测；接近均匀的随机序列也可能有可预测的 motif–标签关系。
**更可压缩不等于更易学习、更高预测性能、更高数据质量，也不构成科学准入依据。**
本次只增加描述变量，不用它自动剔除任务或宣称因果关系。

后续可把“可压缩性”和“实测可学习性”作为两条轴，同时报告队列、划分、标签定义、
模型覆盖与协议身份。不能把当前发布数据上的学习分数和不匹配的历史序列队列强行
相关。本次不导入尚未完成的 `L_pilot` 或模型扫表结果。

## 这不是文件压缩率

本指标不是 gzip/ZIP 文件大小、RNA 热力学稳定性或完整序列熵，也不宣称精确复现其他
benchmark 的实现。以 [冻结协议](../analysis/compressibility/protocol.json) 和
[计算契约](../analysis/compressibility/contract.json) 为准：

1. 序列大写，T→U，字母表 A/C/G/U；保留原观察行与外层身份，不使用数值标签或标签统计量。
2. 只评估原十折中的 **0、3、7** 三个 test 身份，每次用其余九折拟合码本；不是新建三等分 CV。
3. 训练码本前按**完整 canonical sequence 去重**，不是按截去尾部后的 token 串去重。
   测试行按原输入保留；这不改变原科学 QC 或注册表。
4. 从每条序列 5′ 端开始切非重叠 6-mer，stride=6，丢弃末尾 0–5 nt。
   frame=0 只是切块起点，不表示 UTR 有翻译阅读框。
5. 使用完整 `4^6=4096` token 字母表，对每个 token 加 1，包括训练未见 token。
   **每个数据集、每个折单独训练 Huffman 码本**。相同权重依次按最小叶节点数值 ID、
   节点插入 ID 打破平局；token ID 按 A/C/G/U 的四进制顺序。
6. 同一 inherited pilot category 使用共同训练 token 预算：取该类所有声明任务、
   三个所选折的“唯一训练序列可用 token 数”的最小值，再封顶 1,000,000。
   共享的是预算，不是跨数据集共用一个码本；不得有放回补采样。
7. 随机种子为 `20261021 + 原折号`。先排列唯一训练序列，依次累计 token；只有最后
   一条序列部分取用时，才从其 token 位置无放回抽样，精确达到预算。

对留出序列 `s`，令 `m_s=floor(length(s)/6)`，`ell_k(w)` 为第 k 折码字长度：

```text
B_s        = sum ell_k(w_sj)                    编码 token 的总 bit 数
b_s        = B_s / (6 m_s)                      bit / 被编码 nt
R_s        = B_s / (12 m_s) = b_s / 2           相对 2 bit/nt 基线的占比
b_k        = 有效 test 行的 b_s 算术平均
b_dataset  = (b_0 + b_3 + b_7) / 3
R_dataset  = b_dataset / 2
SD_dataset = 三个 b_k 的样本标准差，ddof=1
```

长度不足 6 的序列不参与该度量，并单独计数；未定义的折指标为空，不是 0。
逐折还保留 token 加权码长，但它不是主指标，不能与“先每行平均、再平均三折”混用。
三个训练池高度重叠，因此 SD 只是描述性波动，不是独立生物学重复的置信区间。

**R 越小表示在该码本协议下越可压缩；R=1 对应 2 bit/被编码 nt；测试 R>1 也合法，
不得截成 1。** 指标不计码本/文件头成本，也不计已丢弃尾部，所以不是原始全序列的
完整无损存储率。加一平滑、整数码长、有限预算、长度分布和样本构成都影响它。
不同类别的预算不一定相同，跨类别比较须谨慎；增加类别成员还可能改变共同预算，
不能默默混用新旧范围或配置。

来源中的 category 字符串只保留为冻结计算分组键，不是生物学重新注释。
尤其 `3UTR::viral_genome_proxy` 不构成本次对 Virus197 输入是完整病毒基因组的新判断。
生物学含义仍应以当前实验与来源说明为准。

## 本次同步了什么，哪些不能混同

本地新源结果为 **102 个任务、306 折完成**。目标仓库原有“不含 CoM”边界保持：
公开到该私有代码仓库的聚合结果为 **81 个非 CoM pilot 任务、243 折**。
不复制 CoM 测量值、序列、标签、row map、逐序列码长、数组、码本或权重。

[版本/队列对照表](../analysis/compressibility/results/catalog_characteristics.csv)
覆盖当前全部 87 项：

- 81 个既有句柄用稳定 `task_uid → registry task_id → catalog legacy_task_id` 精确对接，
  包括后来重命名的 yeast_leaders 发布句柄，不按相似名称或行号硬拼。
- 63 项 pilot 与当前 catalog 的 CV 行数相同，但**行数相等不证明序列、观察行或 split
  逐字节相同**。
- 18 项 CV 行数不同，README 的 **†** 明确表示只可作为历史 pilot 参考，不能当成当前
  发布队列的测量值；`N_pilot` 与保留的当前 CV/protected 数字共同显示范围。
- 6 个 Rabani 补充视图没有该视图/划分的已核实结果，保持“未计算”，不借用父任务或
  仅仅样本数相近的分数。

所有数值列均明确为 **pilot 参考层**；没有把样本数相同升级成当前版本精确复现。
这 18 个标记与原有“发布版本 QC 差异”使用不同的比较基线，不应混成同一个统计。
本次不改原 catalog、标签、科学准入或十折；稳定 task handle 也不等于数据内容永不变化。

冻结快照的类别汇总已覆盖 102 项，包含 CoM，不适合直接用于此次较窄的导出范围。上传的类别汇总
由当前导出的 81/243 记录重新生成，明确采用 dataset-macro 平均及各项 N。任务均值、
比值和样本标准差均已与源逐折记录核对；CSV 保留全精度，README 只为展示四舍五入。

## 独立计算与文档更新

本功能只需要 NumPy，不依赖 DL/FM，也不会启动模型训练。数值验证参考环境为
CPython 3.10.20 / NumPy 1.26.4，单独使用分析环境，不替换原流水线核心依赖锁。
仓库根目录执行：

```bash
python -m pip install -r analysis/compressibility/requirements.txt
python -m analysis.compressibility.compute prepare \
  --fold-dir /authorized/task_tenfold_export \
  --output /tmp/new_compression_input.csv.gz
```

也可自行提供 `sequence,outer_fold` CSV，但必须保留全部十个既有外层身份及原行顺序。
**单个 `fold_k.csv.gz` 的 `fold=k` 是文件评估折号，不能直接当作逐行 assignment。**
`prepare` 只拼接已提供的 test 身份，不重新随机划分；评分忽略额外数值标签列。

```bash
python -m analysis.compressibility.compute score \
  --input /tmp/new_compression_input.csv.gz \
  --dataset-uid 'SOURCE_DATASET_UID' --category 'SOURCE_PILOT_CATEGORY' \
  --budgets analysis/compressibility/category_budgets.json \
  --output /tmp/new_compression_score
```

UID 与 category 请从 [pilot 身份表](../analysis/compressibility/results/pilot_tasks.csv)
中对应选择。输出只有聚合 `summary.json/folds.csv`，已有输出不覆盖。新集合预算可用
`compute plan --inputs 外部JSON --output 新预算JSON` 计算；输入 JSON 为
`{dataset_uid, category, input}` 记录列表，改变集合或预算须单独标识结果版本。
本仓库不附带真实输入表或含私有路径的输入清单。

不重算分数、只更新目录映射和中英文 README：

```bash
python -m analysis.compressibility.catalog --write
python tools/render_dataset_catalog.py
python tools/render_dataset_catalog.py --lang zh
python -m analysis.compressibility.catalog
python tools/render_dataset_catalog.py --check
python tools/render_dataset_catalog.py --lang zh --check
```

生成器会核对 catalog/registry SHA256；基础目录变化必须显式重建对照，不能静默贴旧分数。
可学习性将独立接入，当前值为空、状态为 `NOT_PUBLISHED`，不填零、不发布未完成模型扫表。

## 方法背景

- [Huffman 1952：最小冗余前缀编码](https://doi.org/10.1109/JRPROC.1952.273898)。
- [Shannon 1948：信源编码与信息](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x)。
- [mRNABench 2026：序列建模 Benchmark 背景](https://doi.org/10.1038/s41467-026-69267-2)。

这些是引入输入编码描述量的背景，不表示本协议与其他实现相同，也不证明可压缩性会
单调决定可学习性。
