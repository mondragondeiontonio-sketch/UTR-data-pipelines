# UTR Benchmark v2：计算可行性、可压缩性与指标公式


> **结果快照（UTC）**：2026-10-22T17:28:25+00:00
> **协议**：`utr-pilot-v2.1-20261021`
> **协议 SHA256**：`0b135d31a6f365e96e9757ca95a01fe031219427b3708c160968d9efc19dba56`
> **范围**：102 个 UTR 数据集 × 8 个冻结主模型 × 外层测试折 {0, 3, 7}
> **随机种子**：20261021

本文档把本轮的三部分工作合并到一处：

1. **计算可行性**：6 张 V100 上 Pilot 的执行状态、吞吐与剩余时间估计。
2. **可压缩性**：与标签无关的 held-out 6-mer Huffman 编码指标及其结果。
3. **指标公式与推导**：可学习性 L 与可压缩性 C 的完整定义、LaTeX 推导与代入核验。

逐数据集结果（102 项）见[第 4 节](#4-逐数据集结果102-项)。所有数字均为**模型集条件下的观测值**，证据边界见[第 7 节](#7-证据边界与声明)。

---


## 1. 计算可行性

### 1.1 资源与调度

| 项目 | 当前状态 |
|---|---|
| 物理 GPU | 6 张 V100，位于 `vgpu001` / `vgpu002` / `vgpu003` |
| 并发策略 | 每张 GPU 一个训练 worker；实测双进程共享比串行慢（双 DL / 双 MLP / DL+MLP 吞吐约为串行基线的 0.88 / 0.83 / 0.86），因此不做切分 |
| 显存策略 | PyTorch 单进程上限 80%，保留至少 24 GiB 空闲后才接新任务 |
| 跨节点互斥 | 原子目录 lease；共享文件系统的 `flock` 实测不可靠，不能作为唯一保障 |
| 断点续训 | 每 epoch 保存 model、optimizer、CPU/CUDA RNG、选择 epoch 与 scaler；中断恢复要求 raw predictions 逐值相同 |
| 成功判定 | 必须同时具备 `COMPLETE.json` 与全部 artifact hash；目录存在不等于成功 |
| embedding 缓存 | 绑定 checkpoint、tokenizer、sequence registry、pooling、长度契约与代码 hash；复用前做逐行 sequence digest 与实际数值 gate |

历史上四个旧训练任务及其 dispatcher 经用户授权以 SIGSTOP 可逆暂停，原有 allocation 与已完成结果均保留；本轮没有申请新 SLURM 作业，也没有启动正式 10-fold。四种双模型并发方案实测均不及串行，因此坚持每卡单 worker。

### 1.2 完成度

快照时刻（2026-10-22T17:28:25Z）：

| 轨道 | 完成情况 |
|---|---|
| Compression | 102 / 102 数据集，306 / 306 folds，失败 0 |
| FM 主轨道（本地 4 个 FM + MLP） | 306 / 306 |
| FM Ridge（辅助探针） | 306 / 306 |
| 两个 Lite DL（CNN / Transformer） | 快照时 295 / 289 folds 已完成，剩余 28 folds、11 个任务组 |
| 八模型齐全的数据集 | 97 / 102；另 5 个为暂定下界 `PROVISIONAL_n_OF_8` |
| 主分析合格队列 | 95 个（排除 2 个注册表代理任务） |

两个 Lite 是唯一仍在本地 GPU 上训练的部分；6 个 FM 全部为冻结 encoder + MLP 探针。外部 RiNALMo-Giga / Orthrus 的审核统计已迁入并通过身份注册。

### 1.3 剩余时间估计（计算可行性核心）

估计只使用**已完成任务的逐 epoch 耗时、训练样本量、序列长度、早停 epoch 与 heartbeat**；不使用 outer-test Spearman，也不因结果好坏调整模型。

| 场景 | 剩余 GPU-hours | 6 卡 wall-time | 预计完成（UTC） | 是否超出 4 卡 allocation 截止 |
|---|---:|---:|---|---|
| 乐观（low） | 9.14 | 2.15 h | 2026-10-22T18:30:40 | 否 |
| 中位（central） | 13.27 | 3.51 h | 2026-10-22T19:52:22 | 否 |
| 保守（high） | 29.07 | 7.87 h | 2026-10-23T00:13:56 | **是** |

- `vgpu001` / `vgpu002` 的 allocation 于 **2026-10-22T23:09:20Z** 到期；`vgpu003` 到 **2026-10-24T15:21:08Z**。
- 每 fold 实测耗时：CNN_BiLSTM_Lite 33.74 GPU-h / 295 folds；Transformer_Lite 34.42 GPU-h / 289 folds。
- 拟合残差（median absolute relative error）：CNN 9.1%，Transformer 7.3%。
- 保守场景下 4 卡到期前无法保证完成，届时只能由 `vgpu003` 的 2 张 GPU 继续。

**可行性结论**：中位场景可在 4 卡 allocation 到期前完成剩余 28 folds；保守场景存在延期风险，但不影响已完成的 306 个 compression folds 与 97 个八模型齐全数据集。大任务最多约 489,348 行，超出已完成任务的最大样本量，属于样本规模外推，因此不承诺完成时间。

### 1.4 模型与身份

| 模型 | 参数量 | 身份 / 状态 |
|---|---:|---|
| CNN_BiLSTM_Lite | 2,492,225 | 2 层 CNN + 单层 packed BiLSTM；本轮新增，非历史大模型 |
| Transformer_Lite | 3,012,929 | 4 层、192 hidden、6 heads、FF 1536、pre-LN，非因果全局 attention |
| FM_RNABERT | 478,440 | legacy `bertrna_full/bert_mul_2.pth`，非 BEACON 转换 |
| FM_ERNIE_RNA | 85,671,292 | 本地 manifest 指定的 safetensors |
| FM_3UTRBERT_6 | 98,063,119 | 仅 6-mer 版本 |
| FM_UTR_LM | 1,191,168（encoder） | 原生 `UTR-MLM.pkl`，10-token，strict 加载 99 tensors |
| FM_RINALMO_GIGA | — | 外部服务器计算，身份 manifest 已注册 |
| FM_ORTHRUS | — | 外部服务器计算，身份 manifest 已注册 |

训练协议：固定 seed 20261021；batch 64；AdamW，LR 3e-4，WD 1e-4；MSE loss，按 inner-val MSE 选 epoch；max 50 / min 5 / patience 6 / clip 1.0。FM 全程冻结 encoder，MLP head 为 LayerNorm → H→256→64→1，GELU / dropout 0.1。无 HPO、LoRA、full fine-tuning、zero-shot 或模型替换。Ridge 为独立辅助探针，不进入主最大值。

### 1.5 数据切分与可复现性

- 外层测试折固定为 0、3、7；原始十折逐文件 hash 已核验，只复用 `set=test` 的外层身份。
- `fold_k.csv.gz` 中的 `fold=k` 是文件评估折号，不是逐行 fold assignment。
- 相同序列不跨 outer/inner partition。
- 旧流程的额外 inner-split 改为直接复用导出的 `train/val`：inner scaler 只 fit `train`，refit scaler 只 fit `train+val`；`zscore_label` 不覆盖，训练从原始 float64 `raw_label` 生成临时标准目标，预测反变换回 raw scale 后保存。

---


## 2. 指标定义与公式

以下定义与两份 LaTeX/PDF 推导同源，是项目协议的**操作性定义**，不是普适理论定理。

### 可学习性指标：公式定义与推导

#### 先说明“可学习性”指什么

本项目的可学习性是固定数据划分、训练规则与八模型集合下观察到的测试表现代理，不是关于任意算法的理论可学习性定理，也不是数据的固有上限。下面先由秩相关推导单折分数，再按冻结协议定义数据集分数。

记数据集为 d，模型为 m，外层测试折 k 属于 K={0,3,7}。测试集中第 i 个真实标签为 y_i，预测为 ŷ_i；两者在相同测试行上一一对应。模型仅用该折的 outer-train 拟合，inner validation 选择 epoch；外层测试集不参与调参。

#### 步骤一：将标签和预测转换为秩

$$
R_i=\operatorname{rank}(y_i),\quad Z_i=\operatorname{rank}(\widehat{y}_i),\quad i=1,\ldots,n
$$

公式 L1。

并列值使用平均秩（average ranks）。Spearman 相关就是两个秩向量的 Pearson 相关，因此可直接由中心化内积得到：

$$
\rho_{d,m,k}=\frac{\sum_i(R_i-\overline{R})(Z_i-\overline{Z})}{\sqrt{\sum_i(R_i-\overline{R})^2\sum_i(Z_i-\overline{Z})^2}}
$$

公式 L2。

相关范围为 −1 到 1。若标签或预测为常数、秩方差为零，或测试样本不足 2 个，该分数未定义；项目将其记为缺失/未定义，而不是 0。图中使用 0–1 色标只因为本次展示值非负，不代表定义将负相关截断为零。

#### 无并列秩时的常见简式如何得到

无并列时两个秩向量都只是 1 到 n 的排列。令 δ_i=R_i−Z_i，两组秩的均值均为 (n+1)/2，中心平方和均为 A=n(n²−1)/12。展开秩差平方有 Σδ_i²=2A−2Σ(R_i−R̄)(Z_i−Z̄)，代入式 L2 得：

$$
\rho=1-\frac{6\sum_i\delta_i^2}{n(n^2-1)}\quad\mathrm{(no\ ties)}
$$

公式 L3。

存在并列值时不要直接套用 L3；本项目使用 SciPy 的 spearmanr，按平均秩相关计算 L2。

#### 步骤二：每个模型先得到三折均值

$$
S_{d,m}=\frac{1}{3}\sum_{k\in\{0,3,7\}}\rho_{d,m,k}
$$

公式 L4。

三个成功且有限的 Spearman 值必须齐全才计算 S。这里每折权重均为 1/3，不按测试样本量加权，也不先拼接三折预测再重新计算 Spearman；这三种汇总一般不等价。

#### 步骤三：冻结模型集合内的最佳平均表现

$$
L_d=\max_{m\in\mathcal{M}}S_{d,m},\qquad m_d^*\in\operatorname{argmax}_{m\in\mathcal{M}}S_{d,m}
$$

公式 L5。

M 包含两个从头训练 DL：CNN_BiLSTM_Lite、Transformer_Lite；以及六个冻结 FM + MLP：RNABERT、ERNIE-RNA、UTR-LM、3UTRBERT-6、RiNALMo-Giga、Orthrus。Ridge 是辅助探针，不进入 L 的主最大值。若均值完全相同，按冻结模型顺序决定获胜者；L 不变，但 SD 的来源模型由该规则确定。

#### 为什么不是“每折取最大，再求平均”

$$
\max_m\frac{1}{3}\sum_k\rho_{d,m,k}\ \leq\ \frac{1}{3}\sum_k\max_m\rho_{d,m,k}
$$

公式 L6。

证明：令 m* 为左侧获胜模型。每个折都有 ρ(d,m*,k) ≤ max_m ρ(d,m,k)，逐折相加并除以 3 即得 L6。右侧允许不同测试折挑不同模型，是另一个更乐观的指标，不是本项目定义。

 | 模型（教学例子） | fold 0 | fold 3 | fold 7 | 三折均值 | 
|---|---|---|---|---|
 | A | 0.9 | 0.1 | 0.5 | 0.5 | 
 | B | 0.1 | 0.9 | 0.5 | 0.5 | 

$$
L=\max(0.5,0.5)=0.5,\qquad L_{\mathrm{fold\ oracle}}=\frac{0.9+0.9+0.5}{3}=0.7667
$$

公式 L7。

这个例子只用于说明运算顺序，不是生物学实验结果。若所有模型的 Spearman 均为负，L 也可为负；不对其平方、不转成准确率，也不做零截断。

#### 未完成结果只能给出当前可用下界

令 M_obs(d) 为该数据集中已经完成全部三个成功折的主模型集合。未完成模型不会因为已有一两个好结果就提前进入平均；缺失也不填成零。定义：

$$
L_{d,\mathrm{avail}}=\max_{m\in\mathcal{M}_{\mathrm{obs}}(d)}S_{d,m}
$$

公式 L8。

$$
\mathcal{M}_{\mathrm{obs}}(d)\subseteq\mathcal{M}\quad\Longrightarrow\quad L_{d,\mathrm{avail}}\leq L_d
$$

公式 L9。

L9 的前提是固定协议、既有结果不变，并且剩余模型最终得到有效分数；它不是对未知“真实可学习上限”的置信下界。八个模型都齐全时才填写 L_complete；否则保留 L_available，并标注 ≥/暂定。若没有任何完整模型，可用最大值也留空。

为避免覆盖差异，可单独定义 FM-only 分数为六个 FM 的最大三折均值，DL-only 为两个 DL 的最大三折均值；各自也要求本组模型齐全。二者模型集合不同，不能无说明地替代八模型 L。

#### 森林图中的横线来自获胜模型的折间 SD

$$
s_d=\sqrt{\frac{1}{3-1}\sum_{k\in\mathcal{K}}\left(\rho_{d,m_d^*,k}-S_{d,m_d^*}\right)^2}
$$

公式 L10。

$$
\mathrm{whisker}_d=[L_d-s_d,\ L_d+s_d]
$$

公式 L11。

这是样本 SD（ddof=1），不是模型之间的 SD，更不是 95% 置信区间。三个折的训练集重叠、只有一个固定训练 seed；不能直接把三折视为三个独立实验。暂定点的横线只描述当前可用获胜模型，不代表最终八模型最大值的不确定区间。

#### 测试表现取最大存在选择乐观性

$$
\mathbb{E}\!\left[\max_m\widehat{S}_m\right]\ \geq\ \max_m\mathbb{E}[\widehat{S}_m]
$$

公式 L12。

对每个 m，总有 max_j Ŝ_j ≥ Ŝ_m；取期望后再对 m 取最大即得 L12。该不等式不需要假定估计无偏。若各模型估计围绕相近表现波动，取最大更容易选中噪声偏高的结果。因此 L 是选优后的观测分数，不能当作无偏泛化上限；若要无选优泄漏地评价选模策略，需要额外独立测试或外层嵌套评价。

#### 代入一个实际数据集

示例为 3UTR/001_com_SW480_Set3，样本数 7,358。下表均为已固定结果；显示数值四舍五入，计算使用全精度。训练规则、划分与模型均未重新调整。

 | 主模型 | 三折平均 Spearman | 
|---|---|
 | CNN_BiLSTM_Lite | 0.457805 | 
 | Transformer_Lite | 0.143446 | 
 | FM_RNABERT | 0.045350 | 
 | FM_ERNIE_RNA | 0.414180 | 
 | FM_UTR_LM | 0.402454 | 
 | FM_3UTRBERT_6 | 0.472478 | 
 | FM_RINALMO_GIGA | 0.436518 | 
 | FM_ORTHRUS | 0.430577 | 

获胜模型为 FM_3UTRBERT_6，其三个测试折分别是 0.525380268、0.446695818、0.445358290。

$$
L_d=\frac{0.525380+0.446696+0.445358}{3}=0.472478
$$

公式 L13。

$$
s_d=0.045819
$$

公式 L14。

字段映射：旧聚合表中的 L_pilot 是当前可用模型最大值；新分析表将 L_available 与完整八模型的 L_complete 分开。best_available_model 记录获胜模型，winner_fold_sd 记录式 L10。资格标记与指标数值分开存储，代理任务不会因有分数就自动进入主分析。

#### 可复核的实现与参考依据

项目依据：pilot/training.py 的 metrics；pilot/results.py 的 aggregate；冻结配置 configs/pilot_protocol.json。数值核对源为本次分析快照中的逐模型三折结果表。

软件依据：SciPy 1.14.1 文档 scipy.stats.spearmanr 与 scipy.stats.rankdata；并列秩按 average 处理。协议为 utr-pilot-v2.1-20261021。上述 L4–L5 是本项目的操作性指标定义，并不冒称其可由某个“固有可学习性理论”唯一推导。

### 可压缩性指标：公式定义与推导

#### 压缩指标测量的对象

本项目统计的是固定协议下、由 outer-train 学得的 Huffman 码本对 outer-test 序列的编码长度。它只使用序列、不使用监督标签；是 held-out 6-mer 编码分数，而不是 ZIP 文件大小、模型记忆能力或标签可预测性的直接度量。

#### 步骤一：非重叠 6-mer 分词

$$
\mathcal{A}=\{A,C,G,U\},\qquad\mathcal{V}=\mathcal{A}^6,\qquad|\mathcal{V}|=4^6=4096
$$

公式 C1。

$$
M_i=\left\lfloor\frac{n_i}{6}\right\rfloor,\qquad (t_{i1},\ldots,t_{iM_i})\in\mathcal{V}^{M_i}
$$

公式 C2。

先按项目规范把 T 转为 U；从第一个碱基开始、步长为 6，不跨序列拼接窗口。长度 n_i 末端不足 6 nt 的部分舍弃；M_i=0 的序列没有可评价 token，压缩指标记为未定义并从有效序列均值中排除。

#### 步骤二：在类别内冻结共同训练预算

$$
T_{d,k}=\sum_{i\in\mathcal{U}_{d,k}}M_i
$$

公式 C3。

$$
B_c=\min\!\left(10^6,\ \min_{d:\,c(d)=c}\ \min_{k\in\mathcal{K}}T_{d,k}\right)
$$

公式 C4。

U(d,k) 是 outer-train 的去重序列集合，c 是包含 UTR 区域与端点类型的 category。码本只用 B_c 个训练 token，不重复补采样。代码随机排列训练序列并依次取 token；若最后一条只需部分 token，则在该序列内无放回抽取，seed 为 20261021+k。它不等同于在所有 token 上一次全局均匀抽样。

#### 步骤三：完整字母表上的 add-one 平滑

$$
\sum_{v\in\mathcal{V}}n_{d,k}(v)=B_c,\qquad P_{d,k}(v)=\frac{n_{d,k}(v)+1}{B_c+4096}
$$

公式 C5。

因此每个 6-mer 的权重均为正，未在抽样训练 token 中出现的词仍有合法编码。预算只在同一类别内一致，不同类别不同；跨类别比较可能同时反映预算和序列分布的差异。

#### 目标：最小化训练分布下的平均前缀码长度

$$
\ell^*=\operatorname{argmin}_{\ell}\sum_{v\in\mathcal{V}}P(v)\ell(v)
$$

公式 C6。

$$
\ell(v)\in\{1,2,\ldots\},\qquad\sum_{v\in\mathcal{V}}2^{-\ell(v)}\leq1
$$

公式 C7。

式 C7 是二元前缀码可实现性的 Kraft 条件。目标中的 P 可替换为未归一化的 n(v)+1，因为乘同一正常数不改变最优解。项目以全部 4096 个正权重词为叶子，反复合并两个最小权重，最后叶子的深度就是码长 ℓ(v)。

#### 贪心最优性的交换—归纳论证

在最优满二叉前缀树中，可以把两个最小权重符号安排为最大深度的一对兄弟叶子：若较小权重处在更浅位置，交换到更深位置不会增大加权路径长度。把这对兄弟合并成权重之和的父结点，问题便少一个符号；若缩小后的树不最优，就能改进原树，矛盾。对缩小问题递归应用，得到 Huffman 的反复最小权合并。

$$
L_{\mathrm{tree}}=L_{\mathrm{merged\ tree}}+w_a+w_b
$$

公式 C8。

合并增加的总代价仅为两个孩子的权重之和，与剩余树如何编码无关，这正是递归最优化成立的关键。对相等权重，项目按“权重、最小数值叶 ID、插入 ID”确定次序；这是复现规则，不是使用测试集挑选码本。

#### 满二叉树与概率归一化

$$
\sum_{v\in\mathcal{V}}2^{-\ell(v)}=1,\qquad R_{\ell}(v)=2^{-\ell(v)}
$$

公式 C9。

证明：根结点总质量为 1，每次二叉分裂把质量各分一半；深度 ℓ 的叶子质量为 2^(−ℓ)。完整树所有叶子质量相加仍为 1。因此 R_ℓ 是由码长隐式决定的概率分布；它通常不与平滑训练频率 P 完全相同。

#### 步骤四：只在 held-out 序列上计分

$$
B_{i,d,k}=\sum_{j=1}^{M_i}\ell_{d,k}(t_{ij}),\qquad b_{i,d,k}=\frac{B_{i,d,k}}{6M_i}
$$

公式 C10。

B_i 是保留下来的 M_i 个词的总比特数；b_i 的单位是 bit/nt。分母是实际编码的 6M_i 个核苷酸，不是包含被舍弃尾部的原始长度 n_i。码本不在测试集重新拟合。

#### 为什么压缩比分母为 12M_i，而不是 48M_i

$$
\log_2 4=2\ \mathrm{bit/nt},\qquad 6\log_2 4=12\ \mathrm{bit/token}
$$

公式 C11。

$$
\mathrm{CR}_{i,d,k}=\frac{B_{i,d,k}}{12M_i}=\frac{b_{i,d,k}}{2}
$$

公式 C12。

参考的是 ACGU 四字母的固定长度二进制编码，每个碱基 2 bit；不是 FASTA/CSV 中每字符 8 bit 的文本存储。这里只计 token 负载，不计文件头、码本传输成本或末端残基，因此不是完整文件压缩率。

#### 步骤五：先序列等权，再三折等权

$$
\overline{b}_{d,k}=\frac{1}{N^{\mathrm{valid}}_{d,k}}\sum_{i\in\mathcal{I}^{\mathrm{valid}}_{d,k}}b_{i,d,k},\qquad\overline{b}_d=\frac{1}{3}\sum_{k\in\mathcal{K}}\overline{b}_{d,k}
$$

公式 C13。

$$
\mathrm{CR}_d=\frac{\overline{b}_d}{2},\qquad C_d=1-\mathrm{CR}_d=1-\frac{\overline{b}_d}{2}
$$

公式 C14。

C 越大表示按该定义越容易压缩；CR 与 bit/nt 越小则越容易压缩。三折齐全才给出数据集压缩值。每条有效测试序列等权，即使它们长度不同；每折也等权，即使有效序列数不同。

$$
\widetilde b_{d,k}=\frac{\sum_i B_{i,d,k}}{6\sum_i M_i}\quad\mathrm{(token\ weighted;\ auxiliary)}
$$

公式 C15。

式 C15 是辅助的 token 加权分数，一般不等于式 C13 的序列等权分数；项目主表使用 C13。不能把两者混用后仍宣称是同一指标。

#### 先定义符合“序列等权”的测试 token 分布

$$
Q_{d,k}(v)=\frac{1}{N^{\mathrm{valid}}_{d,k}}\sum_i\frac{\#\{j:t_{ij}=v\}}{M_i}
$$

公式 C16。

每条有效序列先归一化词频，再对序列等权平均。因此 Σ_v Q(v)=1，式 C13 可改写为 6b̄(d,k)=Σ_v Q(v)ℓ(v)。这不同于把所有序列 token 合并后的池化分布，除非各序列长度等情况使两者恰好相等。

$$
H_2(Q)=-\sum_vQ(v)\log_2Q(v),\quad D_{\mathrm{KL}}(Q\Vert R)=\sum_vQ(v)\log_2\frac{Q(v)}{R(v)}
$$

公式 C17。

$$
6\overline{b}_{d,k}=H_2(Q_{d,k})+D_{\mathrm{KL}}(Q_{d,k}\Vert R_{\ell_{d,k}})
$$

公式 C18。

推导：把 R_ℓ(v)=2^(−ℓ(v)) 代入 KL 定义，再与 H(Q) 相加，Q 的对数项抵消，只剩 ΣQ(v)ℓ(v)。这是本项目每折、序列等权指标的精确恒等式。0 log 0 取 0；R_ℓ 对所有词为正，故 KL 有限。

#### 训练分布下，整数编码冗余小于 1 bit/token

$$
H_2(P)\leq\sum_vP(v)\ell^*(v)<H_2(P)+1
$$

公式 C19。

下界由 C18 与 KL 非负得到。上界可构造 Shannon 码长 ceil(−log₂P(v))：它满足 Kraft 条件，且每个码长小于 −log₂P(v)+1；Huffman 最优平均长度不大于该可行码的平均长度，因此小于 H(P)+1。

$$
\frac{H_2(P)}{6}\leq b_{P}<\frac{H_2(P)+1}{6}
$$

公式 C20。

C19–C20 仅指按同一个平滑训练分布 P 计分；不能把 P 换成 held-out Q 后仍沿用训练码本、却未经说明声称上界同样成立。测试分布变化、预算、add-one 平滑和整数码长冗余都会影响实测分数。当前测试编码代价应使用精确式 C18，而不是简单等同于 H(Q)/6。

#### 真实数据集的代入核验

与可学习性文档使用同一任务 3UTR/001_com_SW480_Set3。三个 outer-test 折的序列等权 bit/nt 分别是 1.959007020、1.956148098、1.958939085。

$$
\overline{b}_d=1.958031401,\quad\mathrm{CR}_d=\frac{1.958031401}{2}=0.979015700
$$

公式 C21。

$$
C_d=1-0.979015700=0.020984300\ \simeq\ 2.0984\%
$$

公式 C22。

这个百分数表示相对 2 bit/nt 固定编码参考的 token 负载节省，不是测得的 ZIP 文件节省比例。若所有码长均为 12，则 b=2、CR=1、C=0。若测试 token 更集中在长码词上，CR 可以大于 1，C 可以为负；不可预先把 C 截断到 [0,1]。

#### 与可学习性相关分析时，先统一指标方向

$$
\operatorname{Spearman}(L,C)=-\operatorname{Spearman}(L,\overline{b})
$$

公式 C23。

C=1−b̄/2 是严格递减仿射变换。同一批有效数据集内，即使存在并列值，平均秩也满足 rank(C)=N+1−rank(b̄)，所以两个秩相关只相差一个负号；常数导致的未定义情况除外。比较时必须使用相同队列，不能混入覆盖不同的暂定最大值。

#### 不能从无标签压缩性唯一推出监督可学习性

同一个序列分布 P(X) 可以配上可由 X 确定的标签，也可以配上与 X 独立的噪声标签。前者可能有高测试可预测性，后者没有总体预测信号，但序列压缩性完全相同。有限样本和模型取最大仍可能让无信号任务得到偏正的观测分数。因此 L 与 C 的关系应由实测关联分析检验，不能声称 L=g(C) 是普遍定理。

#### 代码与理论依据

实现：pilot/compression.py 中 tokenize、unique_train、fit_counts、huffman_lengths、compress_one；协议 huffman6-heldout-v1-20261021。Huffman, D. A. (1952), A Method for the Construction of Minimum-Redundancy Codes, Proceedings of the IRE 40(9), 1098–1101。C18 的等式已在文中直接代数推导；add-one、预算和汇总顺序为本项目工程定义，不冒称与其他 benchmark 完全相同。

## 3. 主要结果：可学习性与可压缩性的关系

以下为**数据集层面**的探索性结果。主分析队列为 95 个八模型齐全且注册表主榜合格的数据集（59 个 3′UTR、36 个 5′UTR，13 个来源家族）。

### 3.1 总体及敏感性分析

| scope | n_datasets | n_families | ρ | family cluster 95% CI |
|---|---:|---:|---:|---|
| primary_complete_eligible | 95 | 13 | **−0.2246** | [−0.7461, 0.2395] |
| all_complete_including_flagged | 97 | 14 | −0.1743 | [−0.6827, 0.2705] |
| primary_3UTR | 59 | 8 | −0.3115 | [−0.6151, 0.4897] |
| primary_5UTR | 36 | 6 | −0.6917 | [−0.9477, 0.4685] |
| context_clean_complete | 94 | 12 | −0.2156 | [−0.7433, 0.2719] |
| FM_only_all_eligible | 100 | 14 | −0.2267 | [−0.6604, 0.1899] |
| FM_only_same_primary_cohort | 95 | 13 | −0.1660 | [−0.6902, 0.3007] |
| DL_only_same_primary_cohort | 95 | 13 | −0.2324 | [−0.7460, 0.2121] |
| model_median_same_primary_cohort | 95 | 13 | −0.1281 | [−0.6504, 0.3103] |
| known_exact_library_median | 88 | 13 | −0.0902 | [−0.7008, 0.3364] |

主分析 Spearman **ρ = −0.225**，来源家族 cluster-bootstrap 95% 区间 [−0.746, 0.239]，**区间跨 0**。不同任务类别方向并不一致，**不能概括为“越可压缩就越可学习”**，更不能作因果解释。

### 3.2 类别内关系

每个类别至少 4 个数据集且压缩性不为常数时才检验；p 为置换检验名义值，q 为类别内 BH 校正值。

| scope | n | n_unique_C | ρ | p_perm | q_BH |
|---|---:|---:|---:|---:|---:|
| 3UTR::RNA_decay_rate | 30 | 30 | 0.3664 | 0.0449 | 0.1197 |
| 3UTR::RNA_half_life | 5 | 5 | −0.6000 | 0.3500 | 0.3500 |
| 3UTR::RNA_retention_ratio_4h_0h | 2 | 2 | −1.0000 | NA | NA |
| 3UTR::reporter_protein_output_CoM | 10 | 10 | 0.6121 | 0.0672 | 0.1344 |
| 3UTR::single_allele_ln_RNA_DNA_activity | 6 | 6 | −0.6000 | 0.2417 | 0.3286 |
| 3UTR::single_allele_log2_RNA_DNA_activity | 6 | 2 | −0.6547 | 0.3333 | 0.3500 |
| 5UTR::MRL | 8 | 5 | 0.4693 | 0.2464 | 0.3286 |
| 5UTR::normalized_YFP_reporter_expression | 1 | 1 | NA | NA | NA |
| 5UTR::reporter_RNA_expression_24h | 16 | 16 | −0.9265 | 0.0001 | 0.0008 |
| 5UTR::reporter_protein_output_CoM | 11 | 11 | −0.7545 | 0.0110 | 0.0440 |

`reporter_RNA_expression_24h` 与 `reporter_protein_output_CoM` 在类别内显著为负，而 `RNA_decay_rate` 与 `reporter_protein_output_CoM`（3′UTR）为正——方向随端点类型翻转，说明总体负相关主要由类别构成驱动。

### 3.3 调整混杂与来源依赖

| scope | n | partial rank r | family cluster 95% CI |
|---|---:|---:|---|
| primary_category_adjusted | 95 | −0.2714 | [−0.8409, 0.3104] |
| primary_category_size_length_adjusted | 95 | **−0.2336** | [−0.7080, 0.1871] |
| context_clean_category_size_length_adjusted | 94 | −0.1886 | [−0.6950, 0.2043] |
| FM_all_eligible_category_size_length_adjusted | 100 | −0.2486 | [−0.6703, 0.1932] |

秩残差法：对 C 与 L 分别取秩，在包含 category 固定效应、log10(样本量) 的秩与 log10(中位序列长度) 的秩的设计矩阵上做最小二乘残差化，最后计算两组残差的 Pearson r。这是**部分秩相关**，不是再次对残差做 Spearman。category 已包含 UTR 区域，因此不再加入共线的区域哑变量。

来源依赖：以 `dataset_family` 为近似来源簇整簇重采样 2,000 次，报告 percentile 95% 区间；留一来源家族的原始相关范围为 [−0.433, −0.119]，调整后为 [−0.408, −0.101]。

### 3.4 逐模型关系（同一 95 项队列）

| 模型 | ρ | partial rank r | q_BH |
|---|---:|---:|---:|
| CNN_BiLSTM_Lite | −0.2324 | −0.2373 | 0.2120 |
| Transformer_Lite | −0.0520 | −0.0551 | 0.7066 |
| FM_RNABERT | −0.0051 | −0.1073 | 0.9633 |
| FM_ERNIE_RNA | −0.1119 | −0.2560 | 0.4510 |
| FM_UTR_LM | −0.0785 | −0.3041 | 0.6047 |
| FM_3UTRBERT_6 | −0.1903 | −0.2850 | 0.2872 |
| FM_RINALMO_GIGA | −0.1365 | −0.3306 | 0.4068 |
| FM_ORTHRUS | −0.1336 | −0.2316 | 0.4068 |

所有模型在同一队列比较，避免因完成度改变分母；没有任何单一模型的关联达到校正后显著。

### 3.5 可学习性排名

**最高的 10 项**

| dataset_uid | L | 获胜模型 | C |
|---|---|---:|---:|
| 5UTR/080_danio_embryo | 0.9130 | CNN_BiLSTM_Lite | 0.01576 |
| 5UTR/078_danio_embryo | 0.8812 | CNN_BiLSTM_Lite | 0.01576 |
| 5UTR/063_castillo_HEK293T | 0.8784 | CNN_BiLSTM_Lite | 0.01125 |
| 5UTR/079_danio_embryo | 0.8734 | CNN_BiLSTM_Lite | 0.01576 |
| 5UTR/098_sample_HEK293T | 0.8524 | CNN_BiLSTM_Lite | 0.02511 |
| 5UTR/077_danio_embryo | 0.8390 | CNN_BiLSTM_Lite | 0.01576 |
| 5UTR/101_yeast_leaders_yeast | 0.8296 | CNN_BiLSTM_Lite | 0.09713 |
| 5UTR/099_sample_HEK293T_FULL_LIBRARY | 0.7944 | CNN_BiLSTM_Lite | 0.001652 |
| 5UTR/074_com_SW480_Set1 | 0.7713 | CNN_BiLSTM_Lite | 0.05989 |
| 3UTR/008_com_HepG2_Set1 | 0.7487 | CNN_BiLSTM_Lite | 0.02994 |

**最低的 10 项**

| dataset_uid | L | 获胜模型 | C |
|---|---|---:|---:|
| 3UTR/028_su_HEK293T | 0.1345 | FM_ERNIE_RNA | 0.06653 |
| 5UTR/067_com_PA1_Set2 | 0.1365 | FM_RINALMO_GIGA | 0.09675 |
| 3UTR/044_tria_NCI-H23 | 0.1696 | CNN_BiLSTM_Lite | 0.03120 |
| 3UTR/055_tria_NCI-H1792 | 0.1914 | CNN_BiLSTM_Lite | 0.03107 |
| 3UTR/058_tria_SW_1271 | 0.1915 | CNN_BiLSTM_Lite | 0.03123 |
| 3UTR/036_tria_LoVo | 0.1964 | CNN_BiLSTM_Lite | 0.03098 |
| 3UTR/043_tria_MIA_PaCa-2 | 0.2072 | FM_ORTHRUS | 0.03097 |
| 3UTR/016_maputr_HEK293 | 0.2083 | CNN_BiLSTM_Lite | 0.02544 |
| 3UTR/017_maputr_HEK293 | 0.2198 | CNN_BiLSTM_Lite | 0.02585 |
| 3UTR/014_maputr_HeLa | 0.2202 | FM_3UTRBERT_6 | 0.02544 |

### 3.6 模型获胜次数（95 项主队列）

| 模型 | n_wins |
|---|---:|
| CNN_BiLSTM_Lite | 74 |
| FM_ERNIE_RNA | 5 |
| FM_3UTRBERT_6 | 5 |
| FM_RINALMO_GIGA | 5 |
| FM_ORTHRUS | 5 |
| FM_UTR_LM | 1 |

从零训练的 CNN_BiLSTM_Lite 在 78% 的主队列任务上取得最高三折均值；预训练 FM + 线性/MLP 探针整体未能超过它。

### 3.7 尚未完成 DL 的数据集

| dataset_uid | n_sequences | 完成模型数 | L_available | L_FM | 缺失主模型 |
|---|---:|---:|---:|---:|---|
| 5UTR/062_castillo_HepG2 | 288,572 | 7 | 0.7580 | 0.6071 | Transformer_Lite |
| 5UTR/065_castillo_T_cell | 349,632 | 6 | 0.4288 | 0.4288 | CNN, Transformer |
| 5UTR/097_sample_HEK293T | 308,882 | 6 | 0.6562 | 0.6562 | CNN, Transformer |
| 5UTR/100_sample_HEK293T | 210,641 | 7 | 0.8220 | 0.5987 | Transformer_Lite |
| 5UTR/102_yeast_random_BY4741 | 489,348 | 6 | 0.5229 | 0.5229 | CNN, Transformer |

这些任务的 `L_complete` 留空，不能计为 0。它们规模较大，完整案例队列存在偏向小数据集的可能；FM-only 敏感性分析不能完全消除这种选择偏差。

### 3.8 相同序列库 ≠ 相同可学习性

| dataset_family | n_tasks | C | L_min | L_max |
|---|---:|---:|---:|---:|
| sabeti | 5 | 0.02915 | 0.5674 | 0.6999 |
| danio | 4 | 0.01576 | 0.8390 | 0.9130 |

序列及压缩性相同，但标签任务或生物学端点不同，观察到的可学习性仍有差别——仅凭无标签的序列可压缩性不足以唯一决定监督任务的难易程度。



## 4. 逐数据集结果（102 项）

数据快照：**2026-10-22T17:28:25+00:00**；共 102 个任务，97 个完成全部八模型，5 个仍为暂定下界。本表与图 2–5 固定使用同一快照，不伪称包含随后新完成的任务。完整八模型结果中另有 2 个注册表代理任务不进入主分析。

定义：每个主模型先取测试折 0、3、7 的 Spearman 均值，再在八个主模型中取最大值。Ridge 不计入主最大值。未完成任务的 `L_complete` 留空；`L_available` 仅为既有模型最大值下界。SD 是获胜模型的三折样本 SD，不是置信区间。主榜资格与上下文冲突标记独立保留。

### 5′UTR

#### MRL

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/080_danio_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.913027 | CNN_BiLSTM_Lite | 0.004517 | 合格 | 正常 |
| 5UTR/078_danio_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.881202 | CNN_BiLSTM_Lite | 0.006357 | 合格 | 正常 |
| 5UTR/063_castillo_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | 0.878367 | CNN_BiLSTM_Lite | 0.001616 | 合格 | 正常 |
| 5UTR/079_danio_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.873424 | CNN_BiLSTM_Lite | 0.010529 | 合格 | 正常 |
| 5UTR/098_sample_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | 0.852384 | CNN_BiLSTM_Lite | 0.003022 | 合格 | 正常 |
| 5UTR/077_danio_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.838972 | CNN_BiLSTM_Lite | 0.005879 | 合格 | 正常 |
| 5UTR/099_sample_HEK293T_FULL_LIBRARY_subset_column_retained | 0.794389 | CNN_BiLSTM_Lite | 0.064163 | 合格 | 正常 |
| 5UTR/064_castillo_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | 0.715776 | CNN_BiLSTM_Lite | 0.007044 | 合格 | 正常 |
| 5UTR/100_sample_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | ≥0.821952（暂定 7/8） | CNN_BiLSTM_Lite | 0.002808 | 合格 | 正常 |
| 5UTR/062_castillo_HepG2_NOT_APPLICABLE_OR_UNKNOWN | ≥0.757986（暂定 7/8） | CNN_BiLSTM_Lite | 0.007674 | 合格 | 正常 |
| 5UTR/097_sample_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | ≥0.656162（暂定 6/8） | FM_3UTRBERT_6 | 0.003114 | 合格 | 正常 |
| 5UTR/065_castillo_T_cell_NOT_APPLICABLE_OR_UNKNOWN | ≥0.428778（暂定 6/8） | FM_3UTRBERT_6 | 0.004700 | 合格 | 正常 |

#### growth_enrichment

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/102_yeast_random_BY4741_NOT_APPLICABLE_OR_UNKNOWN | ≥0.522945（暂定 6/8） | FM_3UTRBERT_6 | 0.001565 | 合格 | 正常 |

#### normalized_YFP_reporter_expression

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/101_yeast_leaders_yeast_NOT_APPLICABLE_OR_UNKNOWN | 0.829613 | CNN_BiLSTM_Lite | 0.012711 | 合格 | 正常 |

#### reporter_RNA_expression_24h

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/088_penta_SW480_NOT_APPLICABLE_OR_UNKNOWN | 0.690546 | CNN_BiLSTM_Lite | 0.005518 | 合格 | 正常 |
| 5UTR/083_penta_LS_180_NOT_APPLICABLE_OR_UNKNOWN | 0.645162 | CNN_BiLSTM_Lite | 0.009076 | 合格 | 正常 |
| 5UTR/084_penta_HEC-1-A_NOT_APPLICABLE_OR_UNKNOWN | 0.644501 | FM_ERNIE_RNA | 0.026336 | 合格 | 正常 |
| 5UTR/096_penta_KATO_III_NOT_APPLICABLE_OR_UNKNOWN | 0.548599 | CNN_BiLSTM_Lite | 0.014810 | 合格 | 正常 |
| 5UTR/091_penta_NCI-H460_NOT_APPLICABLE_OR_UNKNOWN | 0.522066 | CNN_BiLSTM_Lite | 0.016348 | 合格 | 正常 |
| 5UTR/082_penta_SW48_NOT_APPLICABLE_OR_UNKNOWN | 0.507208 | FM_RINALMO_GIGA | 0.010840 | 合格 | 正常 |
| 5UTR/093_penta_HCT15_NOT_APPLICABLE_OR_UNKNOWN | 0.477574 | FM_ERNIE_RNA | 0.014428 | 合格 | 正常 |
| 5UTR/085_penta_NCI-H2122_NOT_APPLICABLE_OR_UNKNOWN | 0.465917 | FM_RINALMO_GIGA | 0.030236 | 合格 | 正常 |
| 5UTR/087_penta_BT-474_NOT_APPLICABLE_OR_UNKNOWN | 0.456263 | FM_UTR_LM | 0.014364 | 合格 | 正常 |
| 5UTR/092_penta_NCI-H2030_NOT_APPLICABLE_OR_UNKNOWN | 0.439896 | FM_RINALMO_GIGA | 0.025698 | 合格 | 正常 |
| 5UTR/089_penta_LoVo_NOT_APPLICABLE_OR_UNKNOWN | 0.430914 | FM_ERNIE_RNA | 0.010029 | 合格 | 正常 |
| 5UTR/090_penta_NCI-H23_NOT_APPLICABLE_OR_UNKNOWN | 0.430506 | FM_RINALMO_GIGA | 0.014727 | 合格 | 正常 |
| 5UTR/095_penta_SW1417_NOT_APPLICABLE_OR_UNKNOWN | 0.423950 | FM_ERNIE_RNA | 0.001892 | 合格 | 正常 |
| 5UTR/094_penta_NCI-H1573_NOT_APPLICABLE_OR_UNKNOWN | 0.375298 | FM_ORTHRUS | 0.011769 | 合格 | 正常 |
| 5UTR/086_penta_HT-29_NOT_APPLICABLE_OR_UNKNOWN | 0.338937 | FM_ORTHRUS | 0.005297 | 合格 | 正常 |
| 5UTR/081_penta_PANC-1_NOT_APPLICABLE_OR_UNKNOWN | 0.335226 | FM_ORTHRUS | 0.006581 | 合格 | 正常 |

#### reporter_protein_output_CoM

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/074_com_SW480_Set1 | 0.771306 | CNN_BiLSTM_Lite | 0.005389 | 合格 | 正常 |
| 5UTR/066_com_MDAMB231_Set1 | 0.735174 | CNN_BiLSTM_Lite | 0.006990 | 合格 | 正常 |
| 5UTR/068_com_NALM6_Set1 | 0.691506 | CNN_BiLSTM_Lite | 0.015572 | 合格 | 正常 |
| 5UTR/075_com_NALM6_Set3 | 0.589832 | CNN_BiLSTM_Lite | 0.019813 | 合格 | 正常 |
| 5UTR/071_com_Jurkat_Set2 | 0.546625 | CNN_BiLSTM_Lite | 0.029700 | 合格 | 正常 |
| 5UTR/076_com_HepG2_Set1 | 0.538181 | CNN_BiLSTM_Lite | 0.025872 | 合格 | 正常 |
| 5UTR/073_com_Jurkat_Set1 | 0.531849 | CNN_BiLSTM_Lite | 0.003800 | 合格 | 正常 |
| 5UTR/072_com_HepG2_Set2 | 0.452442 | CNN_BiLSTM_Lite | 0.014286 | 合格 | 正常 |
| 5UTR/070_com_MDAMB231_Set3 | 0.342755 | CNN_BiLSTM_Lite | 0.036392 | 合格 | 正常 |
| 5UTR/069_com_SW480_Set3 | 0.336966 | CNN_BiLSTM_Lite | 0.021993 | 合格 | 正常 |
| 5UTR/067_com_PA1_Set2 | 0.136461 | FM_RINALMO_GIGA | 0.059458 | 合格 | 正常 |

### 3′UTR

#### RNA_decay_rate

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/038_tria_NCI-H460_NOT_APPLICABLE_OR_UNKNOWN | 0.512186 | CNN_BiLSTM_Lite | 0.002609 | 合格 | 正常 |
| 3UTR/039_tria_SW480_NOT_APPLICABLE_OR_UNKNOWN | 0.452976 | CNN_BiLSTM_Lite | 0.023979 | 合格 | 正常 |
| 3UTR/059_tria_C32_NOT_APPLICABLE_OR_UNKNOWN | 0.410513 | CNN_BiLSTM_Lite | 0.019400 | 合格 | 正常 |
| 3UTR/050_tria_NCI-H2030_NOT_APPLICABLE_OR_UNKNOWN | 0.405096 | CNN_BiLSTM_Lite | 0.011551 | 合格 | 正常 |
| 3UTR/031_tria_A549_NOT_APPLICABLE_OR_UNKNOWN | 0.388611 | CNN_BiLSTM_Lite | 0.006310 | 合格 | 正常 |
| 3UTR/045_tria_hTERT-HPNE_NOT_APPLICABLE_OR_UNKNOWN | 0.387785 | CNN_BiLSTM_Lite | 0.004432 | 合格 | 正常 |
| 3UTR/030_tria_AsPC-1_NOT_APPLICABLE_OR_UNKNOWN | 0.370724 | CNN_BiLSTM_Lite | 0.019749 | 合格 | 正常 |
| 3UTR/041_tria_SW_900_NOT_APPLICABLE_OR_UNKNOWN | 0.346137 | CNN_BiLSTM_Lite | 0.038730 | 合格 | 正常 |
| 3UTR/052_tria_HOP62_NOT_APPLICABLE_OR_UNKNOWN | 0.341754 | CNN_BiLSTM_Lite | 0.022003 | 合格 | 正常 |
| 3UTR/032_tria_A498_NOT_APPLICABLE_OR_UNKNOWN | 0.319061 | CNN_BiLSTM_Lite | 0.013347 | 合格 | 正常 |
| 3UTR/047_tria_A-172_NOT_APPLICABLE_OR_UNKNOWN | 0.316355 | CNN_BiLSTM_Lite | 0.007748 | 合格 | 正常 |
| 3UTR/056_tria_C-33A_NOT_APPLICABLE_OR_UNKNOWN | 0.314986 | CNN_BiLSTM_Lite | 0.004618 | 合格 | 正常 |
| 3UTR/051_tria_NCI-H2122_NOT_APPLICABLE_OR_UNKNOWN | 0.310691 | CNN_BiLSTM_Lite | 0.011729 | 合格 | 正常 |
| 3UTR/033_tria_LOX-IMVI_NOT_APPLICABLE_OR_UNKNOWN | 0.310530 | CNN_BiLSTM_Lite | 0.012649 | 合格 | 正常 |
| 3UTR/037_tria_KATO_III_NOT_APPLICABLE_OR_UNKNOWN | 0.304448 | CNN_BiLSTM_Lite | 0.015954 | 合格 | 正常 |
| 3UTR/042_tria_Hs_766T_NOT_APPLICABLE_OR_UNKNOWN | 0.304148 | CNN_BiLSTM_Lite | 0.008660 | 合格 | 正常 |
| 3UTR/046_tria_A-427_NOT_APPLICABLE_OR_UNKNOWN | 0.295488 | CNN_BiLSTM_Lite | 0.006983 | 合格 | 正常 |
| 3UTR/040_tria_H4_NOT_APPLICABLE_OR_UNKNOWN | 0.293656 | CNN_BiLSTM_Lite | 0.011095 | 合格 | 正常 |
| 3UTR/054_tria_J82_NOT_APPLICABLE_OR_UNKNOWN | 0.278374 | CNN_BiLSTM_Lite | 0.020671 | 合格 | 正常 |
| 3UTR/034_tria_RPMI-7951_NOT_APPLICABLE_OR_UNKNOWN | 0.260615 | CNN_BiLSTM_Lite | 0.022254 | 合格 | 正常 |
| 3UTR/049_tria_HT-29_NOT_APPLICABLE_OR_UNKNOWN | 0.259684 | CNN_BiLSTM_Lite | 0.015992 | 合格 | 正常 |
| 3UTR/035_tria_LS_180_NOT_APPLICABLE_OR_UNKNOWN | 0.249484 | CNN_BiLSTM_Lite | 0.004193 | 合格 | 正常 |
| 3UTR/057_tria_BT-474_NOT_APPLICABLE_OR_UNKNOWN | 0.241161 | CNN_BiLSTM_Lite | 0.027435 | 合格 | 正常 |
| 3UTR/048_tria_SW48_NOT_APPLICABLE_OR_UNKNOWN | 0.227683 | CNN_BiLSTM_Lite | 0.045487 | 合格 | 正常 |
| 3UTR/053_tria_PANC-1_NOT_APPLICABLE_OR_UNKNOWN | 0.225796 | CNN_BiLSTM_Lite | 0.044910 | 合格 | 正常 |
| 3UTR/043_tria_MIA_PaCa-2_NOT_APPLICABLE_OR_UNKNOWN | 0.207169 | FM_ORTHRUS | 0.006973 | 合格 | 正常 |
| 3UTR/036_tria_LoVo_NOT_APPLICABLE_OR_UNKNOWN | 0.196382 | CNN_BiLSTM_Lite | 0.024276 | 合格 | 正常 |
| 3UTR/058_tria_SW_1271_NOT_APPLICABLE_OR_UNKNOWN | 0.191541 | CNN_BiLSTM_Lite | 0.012542 | 合格 | 正常 |
| 3UTR/055_tria_NCI-H1792_NOT_APPLICABLE_OR_UNKNOWN | 0.191433 | CNN_BiLSTM_Lite | 0.020516 | 合格 | 正常 |
| 3UTR/044_tria_NCI-H23_NOT_APPLICABLE_OR_UNKNOWN | 0.169624 | CNN_BiLSTM_Lite | 0.004954 | 合格 | 正常 |

#### RNA_half_life

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/020_rabani_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.499448 | CNN_BiLSTM_Lite | 0.007177 | 合格 | 正常 |
| 3UTR/021_rabani_oocyte_NOT_APPLICABLE_OR_UNKNOWN | 0.486024 | CNN_BiLSTM_Lite | 0.004852 | 合格 | 正常 |
| 3UTR/029_su_SHSY5Y_NOT_APPLICABLE_OR_UNKNOWN | 0.417002 | CNN_BiLSTM_Lite | 0.069337 | 合格 | 正常 |
| 3UTR/013_geisberg_yeast_NOT_APPLICABLE_OR_UNKNOWN | 0.282541 | FM_ORTHRUS | 0.040304 | 合格 | 冲突待核实 |
| 3UTR/028_su_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | 0.134504 | FM_ERNIE_RNA | 0.069235 | 合格 | 正常 |

#### RNA_retention_ratio_4h_0h

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/011_david_Beas2B_NOT_APPLICABLE_OR_UNKNOWN | 0.607563 | FM_3UTRBERT_6 | 0.027186 | 合格 | 正常 |
| 3UTR/012_david_Jurkat_NOT_APPLICABLE_OR_UNKNOWN | 0.576434 | CNN_BiLSTM_Lite | 0.006601 | 合格 | 正常 |

#### reporter_protein_output_CoM

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/008_com_HepG2_Set1 | 0.748706 | CNN_BiLSTM_Lite | 0.009067 | 合格 | 正常 |
| 3UTR/006_com_SW480_Set1 | 0.746360 | CNN_BiLSTM_Lite | 0.009592 | 合格 | 正常 |
| 3UTR/002_com_NALM6_Set1 | 0.707558 | CNN_BiLSTM_Lite | 0.006712 | 合格 | 正常 |
| 3UTR/009_com_PA1_Set1 | 0.667962 | CNN_BiLSTM_Lite | 0.014088 | 合格 | 正常 |
| 3UTR/003_com_MDAMB231_Set3 | 0.645136 | CNN_BiLSTM_Lite | 0.047972 | 合格 | 正常 |
| 3UTR/004_com_Jurkat_Set1 | 0.634725 | CNN_BiLSTM_Lite | 0.018886 | 合格 | 正常 |
| 3UTR/007_com_HepG2_Set2 | 0.602436 | FM_3UTRBERT_6 | 0.041560 | 合格 | 正常 |
| 3UTR/010_com_Jurkat_Set2 | 0.596768 | CNN_BiLSTM_Lite | 0.040712 | 合格 | 正常 |
| 3UTR/005_com_NALM6_Set2 | 0.584910 | CNN_BiLSTM_Lite | 0.039379 | 合格 | 正常 |
| 3UTR/001_com_SW480_Set3 | 0.472478 | FM_3UTRBERT_6 | 0.045819 | 合格 | 正常 |

#### single_allele_ln_RNA_DNA_activity

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/019_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.410238 | CNN_BiLSTM_Lite | 0.031341 | 合格 | 正常 |
| 3UTR/015_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.377325 | CNN_BiLSTM_Lite | 0.038942 | 合格 | 正常 |
| 3UTR/018_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.231006 | FM_3UTRBERT_6 | 0.045026 | 合格 | 正常 |
| 3UTR/014_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.220205 | FM_3UTRBERT_6 | 0.069934 | 合格 | 正常 |
| 3UTR/017_maputr_HEK293_NOT_APPLICABLE_OR_UNKNOWN | 0.219791 | CNN_BiLSTM_Lite | 0.019802 | 合格 | 正常 |
| 3UTR/016_maputr_HEK293_NOT_APPLICABLE_OR_UNKNOWN | 0.208343 | CNN_BiLSTM_Lite | 0.008397 | 合格 | 正常 |

#### single_allele_log2_RNA_DNA_activity

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/022_sabeti_HMEC_NOT_APPLICABLE_OR_UNKNOWN | 0.699908 | CNN_BiLSTM_Lite | 0.017718 | 合格 | 正常 |
| 3UTR/027_sabeti_K562_NOT_APPLICABLE_OR_UNKNOWN | 0.653847 | CNN_BiLSTM_Lite | 0.003801 | 合格 | 正常 |
| 3UTR/026_sabeti_SKNSH_NOT_APPLICABLE_OR_UNKNOWN | 0.631770 | CNN_BiLSTM_Lite | 0.008378 | 合格 | 正常 |
| 3UTR/023_sabeti_GM12878_NOT_APPLICABLE_OR_UNKNOWN | 0.599855 | CNN_BiLSTM_Lite | 0.030460 | 合格 | 正常 |
| 3UTR/025_sabeti_HEPG2_NOT_APPLICABLE_OR_UNKNOWN | 0.567423 | CNN_BiLSTM_Lite | 0.069090 | 合格 | 正常 |
| 3UTR/024_sabeti_HEK293FT_NOT_APPLICABLE_OR_UNKNOWN | 0.562156 | CNN_BiLSTM_Lite | 0.014272 | 合格 | 正常 |

#### viral_genome_proxy

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/060_virus197_UNVERIFIED_NOT_APPLICABLE_OR_UNKNOWN | 0.675411 | CNN_BiLSTM_Lite | 0.058068 | 排除：代理任务 | 正常 |
| 3UTR/061_virus197_UNVERIFIED_NOT_APPLICABLE_OR_UNKNOWN | 0.257684 | FM_ORTHRUS | 0.099429 | 排除：代理任务 | 正常 |


## 5. 图

| 图 | 内容 | 文件 |
|---|---|---|
| 图 1 | 总体、调整后、类别内及逐模型关系（n = 95） | [PNG](figures/01_learnability_compressibility.png) · [PDF](figures/01_learnability_compressibility.pdf) · [SVG](figures/01_learnability_compressibility.svg) |
| 图 2 | 全部 102 个数据集的模型表现与缺失状态 | [PNG](figures/02_model_profiles.png) · [PDF](figures/02_model_profiles.pdf) · [SVG](figures/02_model_profiles.svg) |
| 图 3 | 按类别分面的原始关系 | [PNG](figures/03_category_scatter.png) · [PDF](figures/03_category_scatter.pdf) · [SVG](figures/03_category_scatter.svg) |
| 图 4 | 按任务分块的区域可学习性热图（5′UTR 41 项 / 3′UTR 61 项） | [PNG](figures/04_learnability_by_region_heatmap.png) · [PDF](figures/04_learnability_by_region_heatmap.pdf) · [SVG](figures/04_learnability_by_region_heatmap.svg) |
| 图 5 | 区域可学习性森林图（获胜模型三折均值 ± SD，不是置信区间） | [PNG](figures/05_learnability_by_region_forest.png) · [PDF](figures/05_learnability_by_region_forest.pdf) · [SVG](figures/05_learnability_by_region_forest.svg) |

图 1–3 的完整图注见 `FIGURE_LEGENDS.zh-CN.md`，图 4–5 见 `REGION_COMPARISON_LEGENDS.zh-CN.md`（随包提供）。图中不画折间误差棒或相关系数区间；逐模型三折 SD 仅为描述性波动。

---

## 6. 文件、复现与上传范围

### 6.1 本目录内容

| 文件 | 说明 |
|---|---|
| `README.md` | 本文档：可行性、可压缩性、公式推导、主要结果与逐数据集结果 |
| `datasets_learnability.csv` | 102 行机器可读汇总（不含原始序列、标签、路径或权重） |
| `learnability_formula_derivation.tex` / `.pdf` | 可学习性公式完整推导（XeLaTeX + ctex，4 页） |
| `compressibility_formula_derivation.tex` / `.pdf` | 可压缩性公式完整推导（XeLaTeX + ctex，5 页） |
| `RESULT_PROTOCOL.json` | 快照时间、协议 SHA256、模型集合、折号与 seed |
| `datasets_learnability.md` | 第 4 节的独立 Markdown 版本（分区域、分任务类型） |
| `formulas.md` | 第 2 节的独立 Markdown 版本 |
| `figures/` | 图 1–5 的 PNG / PDF / SVG |
| `tables/` | 统计关联表、逐模型汇总、共享序列库核验等 |
| `provenance.json` | 输入 SHA256、版本与验证记录 |
| `QA.json` | 分析流程的自动校验结果 |

### 6.2 复现

分析脚本拒绝覆盖已有输出目录；复现时指定一个**新的**输出目录。

```bash
python analyze_learnability_compression.py \
  --snapshot-from <既有快照> \
  --output-dir <新的输出目录>
```

`--snapshot-from` 读取既有分析快照中的指标与配置；序列库核验和长度元数据仍从原项目缓存只读获取并核对元数据哈希。LaTeX 可用 `xelatex`（需 ctex）编译，PDF 由 Python 排版，内容与 `.tex` 同源。

### 6.3 上传范围

本包只包含**派生汇总、Markdown/LaTeX 文档与图**。未上传：

- 原始序列、标签、逐序列预测；
- 模型权重与 embedding 缓存；
- 任何凭据、字体缓存或私有绝对路径；
- 仓库代码的执行结果。

---

## 7. 证据边界与声明

- 主分析沿用冻结资格标记，不擅自更改历史数据准入。一个被恢复任务仍存在 `sequence_context` 与来源冲突；`context_clean_complete` 单列排除该任务的敏感性结果，不等于已重新完成科学 QC。
- **可学习性 L 是模型集条件下观察到的测试表现代理**，不是数据固有上限。对每个数据集取八模型最大值，存在 winner's bias；可用于筛选，不可当作无偏泛化估计。
- **可压缩性 C 只描述序列分布，不使用监督标签**。低序列熵不等于标签更可预测；C 也不等同于 ZIP 文件压缩率，不计码本传输成本与末端残基。
- 负相关**不证明**“压缩性阻碍学习”，正相关也不证明其促进学习；L 与 C 的关联应由实测检验，不能声称 `L = g(C)` 是普遍定理。
- 样本量、标签噪声、实验端点、生物系统与训练策略均可影响观察到的 L。三个 outer fold 的训练集重叠，不是三个独立生物学重复，SD 仅为描述性。
- 当前只有一个训练 seed、三个 Pilot 测试折；这是 Pilot 结果，不是正式十折结果，也未做标签噪声校正。
- 置换检验 p 值把数据集当作可交换观察，是**名义探索性**值；类别内与模型内分别做 BH 校正，q 值继承同一局限。同源任务与共享序列库可能违背可交换性。
- `L_complete` 留空的 5 个数据集不能被当作 0 分，也不能与完整队列混排成同一最终榜单。

## 8. 引用与依据

实现与协议：

- `pilot/compression.py`：`tokenize`、`unique_train`、`fit_counts`、`huffman_lengths`、`compress_one`；协议 `huffman6-heldout-v1-20261021`。
- `pilot/training.py`：metrics；`pilot/results.py`：aggregate；`configs/pilot_protocol.json`：冻结配置。
- SciPy 1.14.1：`scipy.stats.spearmanr`、`scipy.stats.rankdata`（并列秩按 average）。
- Huffman, D. A. (1952). *A Method for the Construction of Minimum-Redundancy Codes*. Proceedings of the IRE, 40(9), 1098–1101.

> 本仓库中的指标为项目操作性定义；add-one 平滑、固定预算与汇总顺序均为工程约定，不声称与其他 benchmark 实现完全相同。
