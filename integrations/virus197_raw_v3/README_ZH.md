# Virus197 v3 原始处理脚本整理与计数重放

[English](README.md)

本目录整理研究者已有的 9 份脚本。Python 可执行 AST、剪切参数、UMI 定义与标签公式
均保持不变。两份实际为 GB18030、却声明 UTF-8 的历史脚本（07/08）已转为 UTF-8，
源文件未修改；编码和哈希见 [源码清单](source_manifest.json)。不附原始序列、标签、
计数行、FASTQ、BAM、参考文库或模型权重。

## 可直接运行的演示

CPU 即可，无需外部测序软件、私有数据、网络或 GPU。仓库根目录执行：

```bash
python -m pip install -r integrations/virus197_raw_v3/requirements.txt
python integrations/virus197_raw_v3/demo.py --output /tmp/new_virus_count_demo
```

这是 3 个虚构变体、8 个样本的功能演示，不是生物学验证或 FASTQ 全链路复现。
在另行合法取得 mutation 精确计数和参考文件后：

```bash
python integrations/virus197_raw_v3/replay.py merge \
  --counts-dir /authorized/mutation_counts \
  --reference /authorized/mutation_reference.fa \
  --output /tmp/new_virus_merge
python integrations/virus197_raw_v3/replay.py score \
  --input /tmp/new_virus_merge/merged_umi_matrix.tsv \
  --output /tmp/new_virus_score
```

计数输入为 `0h_1`–`0h_4`、`36h_1`–`36h_4` 的 8 个 `{sample}.txt`，需要
`variant_id, umi_count_exact` 列；FASTA 完整头必须精确匹配 ID。输出目录必须不存在。
封装入口先拒绝重复 ID、非有限/负计数、零样本深度和缺失参考序列，然后只改原脚本
的 I/O 配置并执行原科学算法。历史脚本会将无效计数转零；安全入口不隐式继承这种
宽松行为。它不会启动原始测序比对。

## 脚本顺序、输入输出与科学参数

| 阶段 | 脚本 | 职责与保留参数 |
|---|---|---|
| 01 | `01_rename_fastq.py` | 双端 FASTQ 同步编号；支持压缩/未压缩输入；默认单 worker。 |
| 02 | `02_extract_rest.sh` | cutadapt 先 R2 后 R1；R2/R1 overlap 17/16，最短 121/131，错误率 0.2；保留 rest 用于 UMI。默认 20 线程。 |
| 03 | `03_build_reference_from_oneline_fa.py` | 构建完整与 insert FASTA、参考表；默认严格侧翼匹配；variant/accession/坐标组合 ID 重复会报错。 |
| 04 | `04_add_umi_to_read_name.py` | rest 读号匹配，改为 `@readid_UMI`；有效长度 9–13（10–12 ±1）。 |
| 05 | `05_align_and_count.sh` | Bowtie2 very-sensitive；proper pairs `-f 2`；MAPQ≥5；转 BEDPE 计数。默认 48 线程。 |
| 06 | `06_umi_dedup_count.py` | 分变体 exact 及 Hamming≤1 连通分量校正计数；按 UMI 长度分层。 |
| 06 fast | `06_umi_dedup_count_fast.py` | 分变体 unique UMI；仅 exact，不是上述校正算法。有效碱基 A/C/G/T/N、长度 9–13。 |
| 07 | `07_merge_sample_counts.py` | 八样本 `umi_count_exact` 外连接，缺失计数补零；按提供的参考保留序列，不额外裁剪。 |
| 08 | `08_compute_stability_score.py` | 各样本独立 library-size CPM，各时间四重复等权平均，最后加 1 取比值 log2。 |

R1/R2 固定 5′剪切序列分别为 `ACTGGCCGCTTCACTG` / `CGACGCTCTTCCGATCT`。
这不是新的 benchmark 预处理约定。

```text
CPM_ir = count_ir / sum_i(count_ir) × 1,000,000
label_i = log2((mean_r CPM_i,36h,r + 1) / (mean_r CPM_i,0h,r + 1))
```

该标签不是作者 DESeq2 log2FoldChange，不是半衰期或 decay rate；未采用全表
z-score 或 RankGauss。本目录不改 current 路线、标签、队列、准入、protected 成员或十折。

## 已实测范围与边界

[现存结果核验](existing_result_audit.json) 与 [测试记录](validation.json) 分层记录：

| 核验内容 | 结果 |
|---|---|
| mutation 原计数 → merged | 4,655 行，序列与行身份相同，计数/均值最大差异 0。 |
| mutation merged → CPM 标签 | 4,655 行，最大绝对误差 `8.881784197001252e-16`。 |
| secondary 已存完整矩阵的 CPM 公式 | 196,277 行、196,272 唯一序列，最大误差 `6.661338147750939e-16`。 |
| 现脚本编码/语法 | 7 个 Python AST 不变，2 个 Shell 通过 `bash -n`。 |
| FASTQ 全链路 | 未重跑，不记作 PASS。 |
| secondary 完整流程 | 尚未恢复；其历史输出含 IVT、组合 ID，现脚本配置是 mutation 八样本，不含 IVT 评分。 |

参考表共有 5,639 行但只有 5,547 个组合 ID；它们与 mutation FASTA 头不一致；比对脚本
所用 `library_reference.fa` 也未保存。因此，**不能直接把 01–08 串联称作完整历史复现**，
更不能按相似文件名重建索引并默认为同一资产。03 的严格重复检查也不等于恢复了
这份历史参考表。下一次原始重放前须固定精确 reference/index 和外部资产映射。
Shell 中存在删除旧阶段输出的相对路径命令，只能在独立新目录运行，不能原地重放。

mutation 此层存储序列长 224–230 nt、含侧翼；secondary 为 197 nt。07 保留参考原样，
不自动去侧翼。不能把这一层静默替换为 benchmark 的最终输入/QC 层。
secondary 全矩阵公式一致，不代表历史 3,059 条或后续 catalog 队列已复现，更不构成新增准入。

计数重放验证环境：Python 3.10.20 / NumPy 1.26.4 / pandas 2.3.3。历史日志能确认
cutadapt 5.2 / Python 3.9.25；Bowtie2、SAMtools、BEDTools、matplotlib 等精确历史版本
未完全恢复。本轮没有重跑原始 reads、发 SLURM 或训练模型。

## 论文、公开资产与许可

本地归属线索指向 Jung 等
[RNA stability enhancers for durable base-modified mRNA therapeutics](https://doi.org/10.1038/s41587-025-02891-7)
与 [Zenodo 17156838](https://zenodo.org/records/17156838)。2026-10-22 的
[公开库元数据核验](source_record.json) 可确认该记录的 `viral_mpra.zip`
（17,464,557,343 bytes，MD5 `9fe3b6102e980f5c4b47be0688457a5d`）及记录层的 CC BY 4.0。
本次没有下载压缩包；这些信息仍不等于本地 v3 文件与包内资产已逐项对应，也不能据此
确认每个 screen 的细胞、RNA 修饰条件或全部本地衍生文件再分发权。“仅未修饰 RNA”
要求仍需逐 screen 的证据，不能从论文题目或目录名推断。

研究者授权本次同步自己的脚本到私有仓库；未为第三方内容重新选择许可证，未上传数据
或参考资产，未改变仓库可见性。正式公开前仍须核对来源链与第三方权利。
