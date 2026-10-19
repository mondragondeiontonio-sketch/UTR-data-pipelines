# Non-CoM R3：公开代码、注释层与切分交付

14个非CoM家族，**81个既有任务句柄 + 6个Rabani补充视图 = 87个任务版本**。CoM 21项不在包中。当前候选已完成“声明的数据起点 → QC/原生标签 → Random 10-fold IID → 验证”的发布层封装；这是声明测量层的技术重放，不是raw FASTQ重建，也不等于科学准入或训练授权。

- 70项有公共序列/计数、归一化时序或作者QC表的对应证据；17项以随包注释表或本地测量层为起点。
- 87项均通过标签/身份/哈希/折位审计；0个跨折精确重复。受保护行不进入CV或训练。
- 详细任务表、逐家族标签公式与计数见英文 [README](README.md)；来源、QC与复现方法见 [QC文档](docs/DATASET_QC_REPRODUCIBILITY.md)。

## Sample R3 合并

Sample 现为**四个完整库任务**：设计库100,017；unmodified eGFP 308,882；mCherry 210,641；varying length 25–100 nt **106,530**。varying-length 原五个子集任务合并为一个 `F141__varying_length_25to100__rl`，`subset` 保留为行级字段（controls 1,017；human 16,739；no_uaugs 874；random 87,000；with_uaugs 900）。

合并任务 N_CV=106,522、N_protected=8；沿用五个子集已验证的Random IID折，标签值和当前折位均未改变。五折计数为 10,653 / 10,652 / 10,652 / 10,652 / 10,652 / 10,653 / 10,653 / 10,651 / 10,652 / 10,652。旧子集文件、正式历史split和85/91任务索引均保留，未被覆盖。

## 当前入口与环境

所有当前家族使用 `current/<family>/run.sh NEW_OUTPUT`。家族为 castillo、danio、david、geisberg、maputr、penta、rabani、sabeti、sample、su、tria、virus197、yeast_leaders、yeast_random；Rabani median-beta 使用 `current/rabani_median/run.sh`。

需要两个可并存的 Python 3.12 环境：核心回放使用 [requirements.lock](requirements.lock)（NumPy 2.2.6）；公共源/本地表整合使用 [integrations/requirements-public-source.lock](integrations/requirements-public-source.lock)（NumPy 1.26.4、pandas 2.1.4、openpyxl 3.1.2、SciPy 1.11.4）。分别设置 `PYTHON_CORE_BIN` 与 `PYTHON_SOURCE_BIN`。不需要GPU或模型训练。

```bash
export PYTHON_CORE_BIN=/path/to/core-environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source-environment/bin/python
bash current/castillo/run.sh /path/to/new-castillo-output
bash current/maputr/run.sh /path/to/new-maputr-output
bash current/sample/run.sh /path/to/new-sample-output
```

Sabeti 默认从网络重取固定校验文件；`integrations/sabeti/run.sh NEW_OUTPUT --offline` 可从随包公共源缓存重放。

## 版本、准入与发布

相对旧85任务索引：64项序列集合与原生数值完全一致；16项有显式队列或标签变化；1项为 Sample varying-length 合并。原注册表、正式历史split与旧版本均保留，不用旧名单反筛新队列。

“发布层重放通过”、公共源下载证据、科学准入、active benchmark与公开托管分别记录。当前包不自动改变准入、不训练、不替换正式split。Penta 原保护范围继续保留。当前81任务详细清单见 [metadata/current81_integrated_index_R3.json](metadata/current81_integrated_index_R3.json)；数据包包含独立的 sequence-label、IID manifest 与 dataset card。

自有代码使用 [MIT](LICENSE)；作者数据与研究者提供脚本的权利来源另列，不将MIT套用于所有第三方数据。CoM、缓存编译文件、运行日志及内部对账表不进入代码发布候选。公开托管/推送状态以最终发布报告为准，不能把本地候选称为已上传GitHub。
