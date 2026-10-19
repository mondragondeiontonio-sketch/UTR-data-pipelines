# Non-CoM R2：公开代码、注释层与切分交付

85个既有非CoM任务均已完成“声明的数据起点→QC/原生标签→Random10 IID→验证”的发布层封装，覆盖14个家族。68项另有公共源下载重建的实测证据；17项按研究者授权，以随包注释表或本地测量表为起点，不称为公共原始数据冷启动复现。CoM21项不在包中。

额外保留Rabani A+等权平均2项及本地median(beta)四条件4个补充版本，共91个任务版本。它们是条件/聚合版本，不是91个独立实验。

## 本轮执行规则

- Geisberg按研究者确认的hours发布，数值不作60倍换算。Yeast Leaders采用11027条原生meanYFP；当前旧9382条子集的共同标签已逐值核对一致。历史曾有RankGauss文件，当前发布不选择该字段。
- Su采用已批准的author-annotation层：HEK2280、SH3198条，目标ln(author half-life/minute)。旧本地无权重OLS及zscore/rank列不作为目标。F029的独立公共源入口仍保留。
- Castillo N25已按本轮确认的“至少一个重复total>=100”纳入113199条；纳入后，对所有有效正深度重复的原生MRL取等权平均。N50保持148689，T-cell仅Rep1，HepG2保持total>=100。现行T-cell1条保护身份保留。
- MapUTR从固定Git commit、10个GEO FASTA及官方补充表实际下载重建，并通过独立校验。修复多键FASTA与多等位解析后是新版本，六任务由三个实验的REF/ALT视图组成。先对同序列同subpool的多别名核对六个计数完全一致并去重，移除4497条重复别名，再对不同pool测量等权平均；按canonical sequence聚合和共享Random10；pair/subpool保留lineage/OOD字段。主目标为三重复自身ln(RNA/DNA)均值，不用作者成对lnFC或subpool-centered候选列。
- Sabeti实际重取官方oligo与补充表并通过15项独立断言。提供的六份30058行代表表按原字节保留为源文件；其原脚本优先选代表行。benchmark主导出沿用研究者既定的同序列、同reporter上下文测量等权平均，不选择zscore或Skew。边界与标签修复属于独立新版本。
- Sample从审计明确的六份本地测量表重建当前八个任务（设计库、eGFP unmod、mCherry、五个varying类别）。它们与审计中的“四条件×两重复=八个原始文件”不是同一计数。配对modified eGFP不进入当前主导出。50nt裁剪、深度量纲与QC后等权均值均显式记录；unmod2026重建输入不称为2018未经处理的原始表。旧read-weighted脚本未执行。
- Virus secondary原始发布文件4508行按字节保留；baseMean>10，标签按完整母库固定CPM分母计算36h/0h。序列聚合后4505条，单独生成新IID；不覆盖原3059条版本。mutation4655条与标签代码同时保留。
- DaniO5P真正四项为2/4/6/10hpf的log2(author MRL)，已从作者Annadata注释层核验并封装。F131历史名称的z_前缀不表示本轮目标经过zscore。GSE106677四条件的ln(half-life/hour)明确归属Rabani，不将其冒充DaniO5P。

## 当前入口与环境

所有当前家族使用 `current/<family>/run.sh NEW_OUTPUT`。family为yeast_random、david、rabani、su、castillo、penta、tria、geisberg、yeast_leaders、sample、maputr、sabeti、virus197、danio。补充median(beta)四条件使用current/rabani_median/run.sh。旧experiments下的空接口与旧报告保留为历史，当前路由以current为准。

需要两个可并存的Python3.12环境：核心回放使用requirements.lock（NumPy2.2.6）；新公共源/本地表整合使用integrations/requirements-public-source.lock（NumPy1.26.4、pandas2.1.4、openpyxl3.1.2、SciPy1.11.4）。分别设置PYTHON_CORE_BIN与PYTHON_SOURCE_BIN。不需要GPU或模型训练。示例：

```bash
export PYTHON_CORE_BIN=/path/to/core-environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source-environment/bin/python
bash current/castillo/run.sh /path/to/new-castillo-output
bash current/maputr/run.sh /path/to/new-maputr-output
bash current/sample/run.sh /path/to/new-sample-output
```

Sabeti默认从网络重取固定校验文件；integrations/sabeti/run.sh NEW_OUTPUT --offline可从随包公共源缓存重放。其一次429限流已经重试成功，最终公共源文件哈希一致。

## 版本、准入与发布

本次与旧85任务逐项诊断：69项序列集合和原生数值一致；16项有队列或标签变化，其中包括先前已批准的David作者QC公共版本2项，以及本轮MapUTR6、Sabeti6、Virus secondary1、Yeast Leaders1。Geisberg另有已批准的单位元数据变更。变化不是用旧名单反筛得到；原注册表、原官方分折与历史引用未覆盖。

“可发布层重放通过”、公共源下载证据、科学准入、active benchmark与公开托管分别记录。当前包不自动改变准入，不训练，不替换正式split。Penta原保护范围和T-cell1条保护序列继续保留。当前85详细清单见metadata/current85_integrated_index_R2.json；数据包含独立sequence-label、IID manifest、dataset card。

自有代码使用MIT；作者数据与研究者提供脚本的权利来源另列，不将MIT套用于所有第三方数据。CoM、缓存编译文件、运行日志及内部对账表不进入代码发布候选。公开托管/推送状态以本轮最终报告为准，不能把本地包叫作已经上传GitHub。
