# 指标公式与推导

以下与两份 PDF / LaTeX 源文件使用同一份内容；这是项目协议的操作性定义。

## 可学习性指标：公式定义与推导

### 先说明“可学习性”指什么

本项目的可学习性是固定数据划分、训练规则与八模型集合下观察到的测试表现代理，不是关于任意算法的理论可学习性定理，也不是数据的固有上限。下面先由秩相关推导单折分数，再按冻结协议定义数据集分数。

记数据集为 d，模型为 m，外层测试折 k 属于 K={0,3,7}。测试集中第 i 个真实标签为 y_i，预测为 ŷ_i；两者在相同测试行上一一对应。模型仅用该折的 outer-train 拟合，inner validation 选择 epoch；外层测试集不参与调参。

### 步骤一：将标签和预测转换为秩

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

### 无并列秩时的常见简式如何得到

无并列时两个秩向量都只是 1 到 n 的排列。令 δ_i=R_i−Z_i，两组秩的均值均为 (n+1)/2，中心平方和均为 A=n(n²−1)/12。展开秩差平方有 Σδ_i²=2A−2Σ(R_i−R̄)(Z_i−Z̄)，代入式 L2 得：

$$
\rho=1-\frac{6\sum_i\delta_i^2}{n(n^2-1)}\quad\mathrm{(no\ ties)}
$$

公式 L3。

存在并列值时不要直接套用 L3；本项目使用 SciPy 的 spearmanr，按平均秩相关计算 L2。

### 步骤二：每个模型先得到三折均值

$$
S_{d,m}=\frac{1}{3}\sum_{k\in\{0,3,7\}}\rho_{d,m,k}
$$

公式 L4。

三个成功且有限的 Spearman 值必须齐全才计算 S。这里每折权重均为 1/3，不按测试样本量加权，也不先拼接三折预测再重新计算 Spearman；这三种汇总一般不等价。

### 步骤三：冻结模型集合内的最佳平均表现

$$
L_d=\max_{m\in\mathcal{M}}S_{d,m},\qquad m_d^*\in\operatorname{argmax}_{m\in\mathcal{M}}S_{d,m}
$$

公式 L5。

M 包含两个从头训练 DL：CNN_BiLSTM_Lite、Transformer_Lite；以及六个冻结 FM + MLP：RNABERT、ERNIE-RNA、UTR-LM、3UTRBERT-6、RiNALMo-Giga、Orthrus。Ridge 是辅助探针，不进入 L 的主最大值。若均值完全相同，按冻结模型顺序决定获胜者；L 不变，但 SD 的来源模型由该规则确定。

### 为什么不是“每折取最大，再求平均”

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

### 未完成结果只能给出当前可用下界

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

### 森林图中的横线来自获胜模型的折间 SD

$$
s_d=\sqrt{\frac{1}{3-1}\sum_{k\in\mathcal{K}}\left(\rho_{d,m_d^*,k}-S_{d,m_d^*}\right)^2}
$$

公式 L10。

$$
\mathrm{whisker}_d=[L_d-s_d,\ L_d+s_d]
$$

公式 L11。

这是样本 SD（ddof=1），不是模型之间的 SD，更不是 95% 置信区间。三个折的训练集重叠、只有一个固定训练 seed；不能直接把三折视为三个独立实验。暂定点的横线只描述当前可用获胜模型，不代表最终八模型最大值的不确定区间。

### 测试表现取最大存在选择乐观性

$$
\mathbb{E}\!\left[\max_m\widehat{S}_m\right]\ \geq\ \max_m\mathbb{E}[\widehat{S}_m]
$$

公式 L12。

对每个 m，总有 max_j Ŝ_j ≥ Ŝ_m；取期望后再对 m 取最大即得 L12。该不等式不需要假定估计无偏。若各模型估计围绕相近表现波动，取最大更容易选中噪声偏高的结果。因此 L 是选优后的观测分数，不能当作无偏泛化上限；若要无选优泄漏地评价选模策略，需要额外独立测试或外层嵌套评价。

### 代入一个实际数据集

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

### 可复核的实现与参考依据

项目依据：pilot/training.py 的 metrics；pilot/results.py 的 aggregate；冻结配置 configs/pilot_protocol.json。数值核对源为本次分析快照中的逐模型三折结果表。

软件依据：SciPy 1.14.1 文档 scipy.stats.spearmanr 与 scipy.stats.rankdata；并列秩按 average 处理。协议为 utr-pilot-v2.1-20261021。上述 L4–L5 是本项目的操作性指标定义，并不冒称其可由某个“固有可学习性理论”唯一推导。

## 可压缩性指标：公式定义与推导

### 压缩指标测量的对象

本项目统计的是固定协议下、由 outer-train 学得的 Huffman 码本对 outer-test 序列的编码长度。它只使用序列、不使用监督标签；是 held-out 6-mer 编码分数，而不是 ZIP 文件大小、模型记忆能力或标签可预测性的直接度量。

### 步骤一：非重叠 6-mer 分词

$$
\mathcal{A}=\{A,C,G,U\},\qquad\mathcal{V}=\mathcal{A}^6,\qquad|\mathcal{V}|=4^6=4096
$$

公式 C1。

$$
M_i=\left\lfloor\frac{n_i}{6}\right\rfloor,\qquad (t_{i1},\ldots,t_{iM_i})\in\mathcal{V}^{M_i}
$$

公式 C2。

先按项目规范把 T 转为 U；从第一个碱基开始、步长为 6，不跨序列拼接窗口。长度 n_i 末端不足 6 nt 的部分舍弃；M_i=0 的序列没有可评价 token，压缩指标记为未定义并从有效序列均值中排除。

### 步骤二：在类别内冻结共同训练预算

$$
T_{d,k}=\sum_{i\in\mathcal{U}_{d,k}}M_i
$$

公式 C3。

$$
B_c=\min\!\left(10^6,\ \min_{d:\,c(d)=c}\ \min_{k\in\mathcal{K}}T_{d,k}\right)
$$

公式 C4。

U(d,k) 是 outer-train 的去重序列集合，c 是包含 UTR 区域与端点类型的 category。码本只用 B_c 个训练 token，不重复补采样。代码随机排列训练序列并依次取 token；若最后一条只需部分 token，则在该序列内无放回抽取，seed 为 20261021+k。它不等同于在所有 token 上一次全局均匀抽样。

### 步骤三：完整字母表上的 add-one 平滑

$$
\sum_{v\in\mathcal{V}}n_{d,k}(v)=B_c,\qquad P_{d,k}(v)=\frac{n_{d,k}(v)+1}{B_c+4096}
$$

公式 C5。

因此每个 6-mer 的权重均为正，未在抽样训练 token 中出现的词仍有合法编码。预算只在同一类别内一致，不同类别不同；跨类别比较可能同时反映预算和序列分布的差异。

### 目标：最小化训练分布下的平均前缀码长度

$$
\ell^*=\operatorname{argmin}_{\ell}\sum_{v\in\mathcal{V}}P(v)\ell(v)
$$

公式 C6。

$$
\ell(v)\in\{1,2,\ldots\},\qquad\sum_{v\in\mathcal{V}}2^{-\ell(v)}\leq1
$$

公式 C7。

式 C7 是二元前缀码可实现性的 Kraft 条件。目标中的 P 可替换为未归一化的 n(v)+1，因为乘同一正常数不改变最优解。项目以全部 4096 个正权重词为叶子，反复合并两个最小权重，最后叶子的深度就是码长 ℓ(v)。

### 贪心最优性的交换—归纳论证

在最优满二叉前缀树中，可以把两个最小权重符号安排为最大深度的一对兄弟叶子：若较小权重处在更浅位置，交换到更深位置不会增大加权路径长度。把这对兄弟合并成权重之和的父结点，问题便少一个符号；若缩小后的树不最优，就能改进原树，矛盾。对缩小问题递归应用，得到 Huffman 的反复最小权合并。

$$
L_{\mathrm{tree}}=L_{\mathrm{merged\ tree}}+w_a+w_b
$$

公式 C8。

合并增加的总代价仅为两个孩子的权重之和，与剩余树如何编码无关，这正是递归最优化成立的关键。对相等权重，项目按“权重、最小数值叶 ID、插入 ID”确定次序；这是复现规则，不是使用测试集挑选码本。

### 满二叉树与概率归一化

$$
\sum_{v\in\mathcal{V}}2^{-\ell(v)}=1,\qquad R_{\ell}(v)=2^{-\ell(v)}
$$

公式 C9。

证明：根结点总质量为 1，每次二叉分裂把质量各分一半；深度 ℓ 的叶子质量为 2^(−ℓ)。完整树所有叶子质量相加仍为 1。因此 R_ℓ 是由码长隐式决定的概率分布；它通常不与平滑训练频率 P 完全相同。

### 步骤四：只在 held-out 序列上计分

$$
B_{i,d,k}=\sum_{j=1}^{M_i}\ell_{d,k}(t_{ij}),\qquad b_{i,d,k}=\frac{B_{i,d,k}}{6M_i}
$$

公式 C10。

B_i 是保留下来的 M_i 个词的总比特数；b_i 的单位是 bit/nt。分母是实际编码的 6M_i 个核苷酸，不是包含被舍弃尾部的原始长度 n_i。码本不在测试集重新拟合。

### 为什么压缩比分母为 12M_i，而不是 48M_i

$$
\log_2 4=2\ \mathrm{bit/nt},\qquad 6\log_2 4=12\ \mathrm{bit/token}
$$

公式 C11。

$$
\mathrm{CR}_{i,d,k}=\frac{B_{i,d,k}}{12M_i}=\frac{b_{i,d,k}}{2}
$$

公式 C12。

参考的是 ACGU 四字母的固定长度二进制编码，每个碱基 2 bit；不是 FASTA/CSV 中每字符 8 bit 的文本存储。这里只计 token 负载，不计文件头、码本传输成本或末端残基，因此不是完整文件压缩率。

### 步骤五：先序列等权，再三折等权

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

### 先定义符合“序列等权”的测试 token 分布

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

### 训练分布下，整数编码冗余小于 1 bit/token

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

### 真实数据集的代入核验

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

### 与可学习性相关分析时，先统一指标方向

$$
\operatorname{Spearman}(L,C)=-\operatorname{Spearman}(L,\overline{b})
$$

公式 C23。

C=1−b̄/2 是严格递减仿射变换。同一批有效数据集内，即使存在并列值，平均秩也满足 rank(C)=N+1−rank(b̄)，所以两个秩相关只相差一个负号；常数导致的未定义情况除外。比较时必须使用相同队列，不能混入覆盖不同的暂定最大值。

### 不能从无标签压缩性唯一推出监督可学习性

同一个序列分布 P(X) 可以配上可由 X 确定的标签，也可以配上与 X 独立的噪声标签。前者可能有高测试可预测性，后者没有总体预测信号，但序列压缩性完全相同。有限样本和模型取最大仍可能让无信号任务得到偏正的观测分数。因此 L 与 C 的关系应由实测关联分析检验，不能声称 L=g(C) 是普遍定理。

### 代码与理论依据

实现：pilot/compression.py 中 tokenize、unique_train、fit_counts、huffman_lengths、compress_one；协议 huffman6-heldout-v1-20261021。Huffman, D. A. (1952), A Method for the Construction of Minimum-Redundancy Codes, Proceedings of the IRE 40(9), 1098–1101。C18 的等式已在文中直接代数推导；add-one、预算和汇总顺序为本项目工程定义，不冒称与其他 benchmark 完全相同。
