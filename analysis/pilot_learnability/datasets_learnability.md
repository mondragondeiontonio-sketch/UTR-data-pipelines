# 每个数据集的可学习性

数据快照：**2026-10-22T17:28:25+00:00**；共 102 个任务，97 个完成全部八模型，
5 个仍为暂定下界。本表与现有分析图固定使用同一快照，
不伪称包含随后新完成的任务。完整八模型结果中另有 2 个注册表代理任务不进入主分析。

定义：每个主模型先取测试折 0、3、7 的 Spearman 均值，再在八个主模型中取最大值。
Ridge 不计入主最大值。未完成任务的 `L_complete` 留空；`L_available` 仅为既有模型最大值下界。
SD 是获胜模型的三折样本 SD，不是置信区间。主榜资格与上下文冲突标记独立保留。


## 5′UTR

### MRL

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

### growth_enrichment

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/102_yeast_random_BY4741_NOT_APPLICABLE_OR_UNKNOWN | ≥0.522945（暂定 6/8） | FM_3UTRBERT_6 | 0.001565 | 合格 | 正常 |

### normalized_YFP_reporter_expression

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 5UTR/101_yeast_leaders_yeast_NOT_APPLICABLE_OR_UNKNOWN | 0.829613 | CNN_BiLSTM_Lite | 0.012711 | 合格 | 正常 |

### reporter_RNA_expression_24h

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

### reporter_protein_output_CoM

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

## 3′UTR

### RNA_decay_rate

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

### RNA_half_life

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/020_rabani_embryo_NOT_APPLICABLE_OR_UNKNOWN | 0.499448 | CNN_BiLSTM_Lite | 0.007177 | 合格 | 正常 |
| 3UTR/021_rabani_oocyte_NOT_APPLICABLE_OR_UNKNOWN | 0.486024 | CNN_BiLSTM_Lite | 0.004852 | 合格 | 正常 |
| 3UTR/029_su_SHSY5Y_NOT_APPLICABLE_OR_UNKNOWN | 0.417002 | CNN_BiLSTM_Lite | 0.069337 | 合格 | 正常 |
| 3UTR/013_geisberg_yeast_NOT_APPLICABLE_OR_UNKNOWN | 0.282541 | FM_ORTHRUS | 0.040304 | 合格 | 冲突待核实 |
| 3UTR/028_su_HEK293T_NOT_APPLICABLE_OR_UNKNOWN | 0.134504 | FM_ERNIE_RNA | 0.069235 | 合格 | 正常 |

### RNA_retention_ratio_4h_0h

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/011_david_Beas2B_NOT_APPLICABLE_OR_UNKNOWN | 0.607563 | FM_3UTRBERT_6 | 0.027186 | 合格 | 正常 |
| 3UTR/012_david_Jurkat_NOT_APPLICABLE_OR_UNKNOWN | 0.576434 | CNN_BiLSTM_Lite | 0.006601 | 合格 | 正常 |

### reporter_protein_output_CoM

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

### single_allele_ln_RNA_DNA_activity

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/019_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.410238 | CNN_BiLSTM_Lite | 0.031341 | 合格 | 正常 |
| 3UTR/015_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.377325 | CNN_BiLSTM_Lite | 0.038942 | 合格 | 正常 |
| 3UTR/018_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.231006 | FM_3UTRBERT_6 | 0.045026 | 合格 | 正常 |
| 3UTR/014_maputr_HeLa_NOT_APPLICABLE_OR_UNKNOWN | 0.220205 | FM_3UTRBERT_6 | 0.069934 | 合格 | 正常 |
| 3UTR/017_maputr_HEK293_NOT_APPLICABLE_OR_UNKNOWN | 0.219791 | CNN_BiLSTM_Lite | 0.019802 | 合格 | 正常 |
| 3UTR/016_maputr_HEK293_NOT_APPLICABLE_OR_UNKNOWN | 0.208343 | CNN_BiLSTM_Lite | 0.008397 | 合格 | 正常 |

### single_allele_log2_RNA_DNA_activity

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/022_sabeti_HMEC_NOT_APPLICABLE_OR_UNKNOWN | 0.699908 | CNN_BiLSTM_Lite | 0.017718 | 合格 | 正常 |
| 3UTR/027_sabeti_K562_NOT_APPLICABLE_OR_UNKNOWN | 0.653847 | CNN_BiLSTM_Lite | 0.003801 | 合格 | 正常 |
| 3UTR/026_sabeti_SKNSH_NOT_APPLICABLE_OR_UNKNOWN | 0.631770 | CNN_BiLSTM_Lite | 0.008378 | 合格 | 正常 |
| 3UTR/023_sabeti_GM12878_NOT_APPLICABLE_OR_UNKNOWN | 0.599855 | CNN_BiLSTM_Lite | 0.030460 | 合格 | 正常 |
| 3UTR/025_sabeti_HEPG2_NOT_APPLICABLE_OR_UNKNOWN | 0.567423 | CNN_BiLSTM_Lite | 0.069090 | 合格 | 正常 |
| 3UTR/024_sabeti_HEK293FT_NOT_APPLICABLE_OR_UNKNOWN | 0.562156 | CNN_BiLSTM_Lite | 0.014272 | 合格 | 正常 |

### viral_genome_proxy

| 数据集 UID | 可学习性 | 获胜模型 | fold SD | 主榜资格 | 上下文 |
|---|---:|---|---:|---|---|
| 3UTR/060_virus197_UNVERIFIED_NOT_APPLICABLE_OR_UNKNOWN | 0.675411 | CNN_BiLSTM_Lite | 0.058068 | 排除：代理任务 | 正常 |
| 3UTR/061_virus197_UNVERIFIED_NOT_APPLICABLE_OR_UNKNOWN | 0.257684 | FM_ORTHRUS | 0.099429 | 排除：代理任务 | 正常 |

