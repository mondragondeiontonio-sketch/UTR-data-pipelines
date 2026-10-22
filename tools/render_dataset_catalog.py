"""Render README catalog tables from metadata/dataset_catalog_87.csv.

Usage:
  python tools/render_dataset_catalog.py            # write README.md
  python tools/render_dataset_catalog.py --lang zh  # write README_ZH.md
  python tools/render_dataset_catalog.py --check    # verify README.md
  python tools/render_dataset_catalog.py --lang zh --check

Task tables use short descriptions (for example `HepG2 · defined · Rep1`);
full task IDs, versions, source hashes and fold counts stay in the CSV/JSON.
"""
import csv
import pathlib
import re
import sys

R = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R))
from analysis.compressibility.catalog import INTRO as CHARACTERISTIC_INTRO, cells as characteristic_cells, load_characteristics
CHARACTERISTICS = load_characteristics(R)
rows = list(csv.DictReader(open(R / 'metadata/dataset_catalog_87.csv', newline='', encoding='utf-8')))

FAMILY_ORDER = ['castillo', 'danio', 'david', 'geisberg', 'maputr', 'penta', 'rabani',
                'sabeti', 'sample', 'su', 'tria', 'virus197', 'yeast_leaders', 'yeast_random']

META = {
    'en': {
        'castillo': dict(title='Castillo-Hair 2024', anchor='castillo', utr='5′UTR',
                         system='H. sapiens (host); synthetic/designed inserts', cells='HEK293T, HepG2, T_cell',
                         label='`AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)`', unit='MRL'),
        'danio': dict(title='Reimão-Pinto / DaniO5P', anchor='danio', utr='5′UTR',
                      system='D. rerio', cells='embryo',
                      label='`log2(author MRL at task hpf)`', unit='log2(MRL)'),
        'david': dict(title='Siegel 2022 (David)', anchor='david', utr='3′UTR',
                      system='H. sapiens (host); human/designed inserts', cells='Beas2B, Jurkat',
                      label='`q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)`', unit='retention index [0,1]'),
        'geisberg': dict(title='Geisberg 2014', anchor='geisberg', utr='3′UTR',
                         system='S. cerevisiae', cells='yeast endogenous transcripts',
                         label='`supplied native isoform half-life`', unit='h'),
        'maputr': dict(title='Fu 2024 / MapUTR', anchor='maputr', utr='3′UTR',
                       system='H. sapiens-derived alleles', cells='HEK293, HeLa',
                       label='`AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]`',
                       unit='ln RNA/DNA activity'),
        'penta': dict(title='Therna / ARC Penta', anchor='penta', utr='5′UTR',
                      system='H. sapiens (cell-line host); designed library', cells='16 cell lines',
                      label='`ln(1 + E_24h)`', unit='ln1p normalized expression'),
        'rabani': dict(title='Rabani 2017', anchor='rabani', utr='3′UTR',
                       system='D. rerio (host); endogenous/designed inserts', cells='embryo, oocyte',
                       label='AM views: `AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta: `ln((ln(2)/median_files(beta)) / 1 h)`',
                       unit='ln half-life (1 h)'),
        'sabeti': dict(title='Griesemer 2021 / Sabeti', anchor='sabeti', utr='3′UTR',
                       system='H. sapiens-derived alleles', cells='6 cell lines',
                       label='`AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)`',
                       unit='log2 RNA/DNA activity'),
        'sample': dict(title='Sample 2019', anchor='sample', utr='5′UTR',
                       system='H. sapiens (host); synthetic/human inserts', cells='HEK293T',
                       label='`AM_available_reps[AM_same-sequence-within-rep(author MRL)]`', unit='MRL'),
        'su': dict(title='Su 2025', anchor='su', utr='3′UTR',
                   system='H. sapiens (host); human/designed inserts', cells='HEK293T, SHSY5Y',
                   label='`ln(author half_life_min / 1 min)`', unit='ln half-life (1 min)'),
        'tria': dict(title='Therna / ARC Tria', anchor='tria', utr='3′UTR',
                     system='H. sapiens (cell-line host); designed library', cells='30 cell lines',
                     label='`-ln(1 + k / (1 h^-1))`', unit='negative ln1p decay rate'),
        'virus197': dict(title='Virus197', anchor='virus197', utr='3′UTR',
                         system='Viral inserts; human assay host', cells='HEK293T',
                         label='`log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))`', unit='log2 CPM retention'),
        'yeast_leaders': dict(title='Akirtava 2025', anchor='yeast_leaders', utr='5′UTR',
                              system='S. cerevisiae', cells='yeast',
                              label='`mean(Rep1YFP, Rep2YFP, Rep3YFP)`', unit='normalized YFP'),
        'yeast_random': dict(title='Cuperus 2017', anchor='yeast_random', utr='5′UTR',
                             system='S. cerevisiae (host); random inserts', cells='BY4741',
                             label='`author growth/enrichment score`', unit='growth score'),
    },
    'zh': {
        'castillo': dict(title='Castillo-Hair 2024', anchor='castillo', utr='5′UTR',
                         system='H. sapiens（宿主）；合成/设计插入物', cells='HEK293T、HepG2、T_cell',
                         label='`AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)`', unit='MRL'),
        'danio': dict(title='Reimão-Pinto / DaniO5P', anchor='danio', utr='5′UTR',
                      system='D. rerio', cells='胚胎',
                      label='`log2(author MRL at task hpf)`', unit='log2(MRL)'),
        'david': dict(title='Siegel 2022 (David)', anchor='david', utr='3′UTR',
                      system='H. sapiens（宿主）；人源/设计插入物', cells='Beas2B、Jurkat',
                      label='`q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)`', unit='保留指数 [0,1]'),
        'geisberg': dict(title='Geisberg 2014', anchor='geisberg', utr='3′UTR',
                         system='S. cerevisiae', cells='酵母内源转录本',
                         label='`supplied native isoform half-life`', unit='h（小时）'),
        'maputr': dict(title='Fu 2024 / MapUTR', anchor='maputr', utr='3′UTR',
                       system='H. sapiens 衍生等位基因', cells='HEK293、HeLa',
                       label='`AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]`',
                       unit='ln RNA/DNA 活性'),
        'penta': dict(title='Therna / ARC Penta', anchor='penta', utr='5′UTR',
                      system='H. sapiens（细胞系宿主）；设计文库', cells='16 个细胞系',
                      label='`ln(1 + E_24h)`', unit='ln1p 归一化表达'),
        'rabani': dict(title='Rabani 2017', anchor='rabani', utr='3′UTR',
                       system='D. rerio（宿主）；内源/设计插入物', cells='胚胎、卵母细胞',
                       label='AM 视图：`AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta：`ln((ln(2)/median_files(beta)) / 1 h)`',
                       unit='ln 半衰期（1 h）'),
        'sabeti': dict(title='Griesemer 2021 / Sabeti', anchor='sabeti', utr='3′UTR',
                       system='H. sapiens 衍生等位基因', cells='6 个细胞系',
                       label='`AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)`',
                       unit='log2 RNA/DNA 活性'),
        'sample': dict(title='Sample 2019', anchor='sample', utr='5′UTR',
                       system='H. sapiens（宿主）；合成/人源插入物', cells='HEK293T',
                       label='`AM_available_reps[AM_same-sequence-within-rep(author MRL)]`', unit='MRL'),
        'su': dict(title='Su 2025', anchor='su', utr='3′UTR',
                   system='H. sapiens（宿主）；人源/设计插入物', cells='HEK293T、SHSY5Y',
                   label='`ln(author half_life_min / 1 min)`', unit='ln 半衰期（1 min）'),
        'tria': dict(title='Therna / ARC Tria', anchor='tria', utr='3′UTR',
                     system='H. sapiens（细胞系宿主）；设计文库', cells='30 个细胞系',
                     label='`-ln(1 + k / (1 h^-1))`', unit='负 ln1p 衰减率'),
        'virus197': dict(title='Virus197', anchor='virus197', utr='3′UTR',
                         system='病毒插入物；人源检测宿主', cells='HEK293T',
                         label='`log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))`', unit='log2 CPM 保留'),
        'yeast_leaders': dict(title='Akirtava 2025', anchor='yeast_leaders', utr='5′UTR',
                              system='S. cerevisiae', cells='酵母',
                              label='`mean(Rep1YFP, Rep2YFP, Rep3YFP)`', unit='归一化 YFP'),
        'yeast_random': dict(title='Cuperus 2017', anchor='yeast_random', utr='5′UTR',
                             system='S. cerevisiae（宿主）；随机插入物', cells='BY4741',
                             label='`author growth/enrichment score`', unit='生长分数'),
    },
}

NOTES = {
    'en': {
        'sample': 'The varying-length task merges the five former subsets; `subset` remains a row-level column. Historical subset tasks are preserved outside the current 87-version catalog. All four tasks start from the audited bundled measurement layer; no raw-read reconstruction is claimed.',
        'rabani': '`[extra]` marks an alternative condition/aggregation view, not an independent experiment. A+/A− denote polyadenylation status, not modified nucleotides.',
        'su': 'The SHSY5Y task has a verified public counterpart; its convenience route still starts from bundled annotation.',
        'geisberg': 'The hour unit is the researcher-approved annotation convention, not an independently recovered GEO unit conversion.',
        'virus197': 'Host and RNA-modification provenance remain qualified; technical packaging does not lift the scientific HOLD.',
    },
    'zh': {
        'sample': 'varying-length 任务合并了原五个子集；`subset` 保留为行级字段。历史子集任务保留在当前 87 版本目录之外。四个任务都从审计后的 bundled 测量层出发；不声称 raw-read 重建。',
        'rabani': '`[extra]` 表示备选条件/聚合视图，不是独立实验。A+/A− 表示多聚腺苷化状态，不是修饰核苷酸。',
        'su': 'SHSY5Y 任务已验证公共源对应；其便捷路线仍从 bundled 注释开始。',
        'geisberg': '小时单位是研究者批准的注释约定，不是从 GEO 独立恢复的单位换算。',
        'virus197': '宿主与 RNA 修饰来源仍为限定状态；技术封装不解除科学 HOLD。',
    },
}

TABLE = {
    'en': ['Task', 'N_samples', 'Length (nt)', 'CV / protected', 'Reproduction', 'b₆ pilot (bit/nt)', 'R₆ pilot', 'N_pilot'],
    'zh': ['任务', 'N_samples', '长度 (nt)', 'CV / protected', '复现', 'b₆ pilot (bit/nt)', 'R₆ pilot', 'N_pilot'],
}

REPRO = {'en': {'public': 'Public', 'bundled': 'Bundled'},
         'zh': {'public': '公共', 'bundled': '随包'}}


def fmt_int(x):
    return f'{int(x):,}'


def fmt_len(r):
    a, b = r['length_min_nt'], r['length_max_nt']
    return a if a == b else f'{a}–{b}'


def public(r):
    return r['public_source_counterpart_verified'] == 'True'


def task_name(r, lang):
    fam, tid, cond = r['family'], r['task_id'], r['condition']
    if fam == 'castillo':
        cell = {'F127': 'HepG2', 'F128': 'T_cell', 'F129': 'HEK293T', 'F130': 'HEK293T'}[tid[:4]]
        detail = {'F127': 'defined · Rep1', 'F128': 'defined · Rep1',
                  'F129': 'random N25', 'F130': 'random N50'}[tid[:4]]
        if lang == 'zh':
            detail = {'F127': '定义库 · Rep1', 'F128': '定义库 · Rep1',
                      'F129': '随机 N25', 'F130': '随机 N50'}[tid[:4]]
        return f'{cell} · {detail}'
    if fam == 'danio':
        return cond
    if fam == 'david':
        return {'F004': 'Beas2B', 'F005': 'Jurkat'}[tid[:4]]
    if fam == 'geisberg':
        return '同工型半衰期' if lang == 'zh' else 'isoform half-life'
    if fam == 'maputr':
        handle, rest = tid.split('_', 1)
        variant = rest.split('_')[-1]
        cell = {'F010A': 'HeLa', 'F011A': 'HEK293', 'F012A': 'HeLa'}[handle]
        source = {'F010A': 'COSMIC', 'F011A': 'gnomAD', 'F012A': 'gnomAD'}[handle]
        return f'{cell} · {source} · {variant}'
    if fam == 'penta':
        return f'{re.match(r"F157____(.+?)__24h$", tid).group(1)} · 24 h'
    if fam == 'rabani':
        names = {
            'en': {
                'F018____stability_label': 'embryo · A− · mean log half-life',
                'F019____stability_label': 'oocyte · A− · mean log half-life',
                'RABANI_A_PLUS_EMBRYO': 'embryo · A+ · mean log half-life [extra]',
                'RABANI_A_PLUS_OOCYTE': 'oocyte · A+ · mean log half-life [extra]',
                'RABANI_MEDIAN_BETA_EMBRYO_AMINUS': 'embryo · A− · median beta [extra]',
                'RABANI_MEDIAN_BETA_EMBRYO_APLUS': 'embryo · A+ · median beta [extra]',
                'RABANI_MEDIAN_BETA_OOCYTE_AMINUS': 'oocyte · A− · median beta [extra]',
                'RABANI_MEDIAN_BETA_OOCYTE_APLUS': 'oocyte · A+ · median beta [extra]',
            },
            'zh': {
                'F018____stability_label': '胚胎 · A− · 平均 log 半衰期',
                'F019____stability_label': '卵母细胞 · A− · 平均 log 半衰期',
                'RABANI_A_PLUS_EMBRYO': '胚胎 · A+ · 平均 log 半衰期 [extra]',
                'RABANI_A_PLUS_OOCYTE': '卵母细胞 · A+ · 平均 log 半衰期 [extra]',
                'RABANI_MEDIAN_BETA_EMBRYO_AMINUS': '胚胎 · A− · median beta [extra]',
                'RABANI_MEDIAN_BETA_EMBRYO_APLUS': '胚胎 · A+ · median beta [extra]',
                'RABANI_MEDIAN_BETA_OOCYTE_AMINUS': '卵母细胞 · A− · median beta [extra]',
                'RABANI_MEDIAN_BETA_OOCYTE_APLUS': '卵母细胞 · A+ · median beta [extra]',
            },
        }
        return names[lang][tid]
    if fam == 'sabeti':
        return {'F021': 'GM12878', 'F022': 'HEK293FT', 'F023': 'HEPG2',
                'F024': 'HMEC', 'F025': 'K562', 'F026': 'SKNSH'}[tid[:4]]
    if fam == 'sample':
        names = {
            'en': {'F136____rl': 'designed library', 'F139____rl': 'unmodified eGFP',
                   'F140____rl': 'mCherry', 'F141__varying_length_25to100__rl': 'varying length 25–100 nt'},
            'zh': {'F136____rl': '设计库', 'F139____rl': '未修饰 eGFP',
                   'F140____rl': 'mCherry', 'F141__varying_length_25to100__rl': '变长 25–100 nt'},
        }
        return names[lang][tid]
    if fam == 'su':
        return {'F028': 'HEK293T', 'F029': 'SHSY5Y'}[tid[:4]]
    if fam == 'tria':
        return re.match(r'F158____(.+)$', tid).group(1)
    if fam == 'virus197':
        names = {
            'en': {'F017____stability_score_36h_vs_0h': 'mutation UMI',
                   'F027____stability_score_36h_vs_0h': 'secondary baseMean>10'},
            'zh': {'F017____stability_score_36h_vs_0h': '突变 UMI',
                   'F027____stability_score_36h_vs_0h': 'secondary baseMean>10'},
        }
        return names[lang][tid]
    if fam == 'yeast_leaders':
        return '天然 mean YFP' if lang == 'zh' else 'native mean YFP'
    if fam == 'yeast_random':
        return '生长率' if lang == 'zh' else 'growth rate'
    raise ValueError(tid)


def sort_key(r):
    if r['family'] == 'danio':
        return int(re.search(r'(\d+)\s*hpf', r['condition']).group(1))
    return r['task_id']


def family_section(fam, lang):
    m, table, notes = META[lang][fam], TABLE[lang], NOTES[lang]
    fr = sorted((r for r in rows if r['family'] == fam), key=sort_key)
    n_pub, n = sum(public(r) for r in fr), len(fr)
    if fam == 'rabani':
        count = (f'2 个任务 + 6 个视图 · {n_pub}/{n} public' if lang == 'zh'
                 else f'2 tasks + 6 views · {n_pub}/{n} public')
    elif lang == 'zh':
        count = f'{n} 个任务 · {n_pub}/{n} public'
    else:
        count = f'{n} task{"s" if n != 1 else ""} · {n_pub}/{n} public'
    out = [
        f'<a id="{m["anchor"]}"></a>',
        f'### [{m["title"]}](docs/DATASET_QC_REPRODUCIBILITY.md#{m["anchor"]}) · {m["utr"]}',
        '',
        f'**{count}** · {m["system"]} · {m["cells"]}  ',
        f'**{"标签" if lang == "zh" else "Label"}** {m["label"]} · '
        f'**{"单位" if lang == "zh" else "Unit"}** {m["unit"]}',
        '',
        '| ' + ' | '.join(table) + ' |',
        '|---|---:|---:|---:|---|---:|---:|---:|',
    ]
    for r in fr:
        repro = REPRO[lang]['public' if public(r) else 'bundled']
        metric = characteristic_cells(r, CHARACTERISTICS.get(r['task_id']), lang)
        out.append(f'| {task_name(r, lang)} | {fmt_int(r["N_samples"])} | {fmt_len(r)} | '
                   f'{fmt_int(r["N_CV"])} / {fmt_int(r["N_protected"])} | {repro} | '
                   + ' | '.join(metric) + ' |')
    out.append('')
    if fam in notes:
        out.extend([notes[fam], ''])
    return '\n'.join(out)


HEADER = {
    'en': '''# EXACT_UTR — Dataset Catalog

A research catalog and reproducible processing collection for **81 existing task handles + 6 supplementary Rabani views = 87 task versions**. CoM is excluded.

Snapshot **2026-10-19** · source candidate **Sample merge R3** · [CSV](metadata/dataset_catalog_87.csv) · [JSON](metadata/dataset_catalog_87.json) · [QC, labels and sources](docs/DATASET_QC_REPRODUCIBILITY.md) · [中文目录](README_ZH.md)

Technical replay is verified at each declared source layer. This is not a raw-read reconstruction claim, not a scientific-admission decision, and not a training authorization.

## Reading the catalog

- `N_samples`: retained sequence–label rows after task-specific QC and consolidation. Current exports contain one row per canonical sequence, so `N_unique_sequences = N_samples`.
- `Length`: observed min–max of the model input sequence, in nt. A single number means all retained sequences have that length.
- `CV / protected`: ten-fold-eligible rows / held-out protected rows. Their sum is `N_samples`; protected rows never enter cross-validation or training.
- `Public`: a verified public sequence/count, normalized-timecourse or author-QC table reconstruction. It does not imply raw FASTQ replay.
- `Bundled`: an approved supplied annotation or measurement layer. Upstream public reconstruction is not claimed.
- No current target is z-scored or rank-transformed, even where a historical ID contains `z_log2`.
- Task labels omit internal `F...` handles for readability (`HepG2 · defined · Rep1`); full task IDs, versions, source hashes and fold counts are in the CSV/JSON.

Coverage: **70 public-source counterparts · 17 bundled-only starts · 87 total versions**. Existing handles contribute 68 public / 13 bundled; the six Rabani views add 2 public / 4 bundled.

## Family index

[Castillo-Hair](#castillo) · [DaniO5P](#danio) · [David](#david) · [Geisberg](#geisberg) · [MapUTR](#maputr) · [Penta](#penta) · [Rabani](#rabani) · [Sabeti](#sabeti) · [Sample](#sample) · [Su](#su) · [Tria](#tria) · [Virus197](#virus197) · [Akirtava](#yeast_leaders) · [Cuperus](#yeast_random)

## Families and tasks

''',
    'zh': '''# EXACT_UTR — 数据集目录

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

''',
}

FOOTER = {
    'en': '''## QC and independent reproduction

Read the [independent QC and reproduction guide](docs/DATASET_QC_REPRODUCIBILITY.md)
for original-paper citations, source starting layers, current configs, formulas,
replicate policies, gates and limits. The catalog tables on this page are rendered
from the CSV by [tools/render_dataset_catalog.py](tools/render_dataset_catalog.py);
run it with `--check` to confirm the checked-in README is current.

Install [core dependencies](requirements.lock) and
[source integration dependencies](integrations/requirements-public-source.lock) in
separate environments. Then select an independent family route:

```bash
export PYTHON_CORE_BIN=/path/to/core/environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source/environment/bin/python
bash current/castillo/run.sh /path/to/new/castillo_output
```

All 14 families have a `current/FAMILY/run.sh` route; Rabani median-beta uses
`current/rabani_median/run.sh`. Use a fresh output directory. Historical
`experiments/` READMEs are retained for provenance and can describe older states;
use the current routes and catalog for this candidate.

An optional [Virus197 raw-script archive and count replay](integrations/virus197_raw_v3/README.md)
provides a CPU-only synthetic demonstration. It does not certify FASTQ-level
reconstruction or change benchmark datasets.

## Evaluation and release status

Random 10-fold IID keeps identical canonical sequences in a single fold. Group-OOD
results are separate. All 87 listed versions passed the exact crossfold sequence
check (0 failures). Protected membership, including Penta lockbox and the eight
Sample varying-length rows, remains intact. Source/QC verification and training
eligibility are separate; no model training or automatic scientific admission has
been performed. Seventeen existing-task versions differ from historical
cohort/labels and remain explicitly versioned. Original registries and official
historical splits are unchanged.

The original reconstruction suite has 75 checks, including four merge-specific
checks; 13 compressibility/export and 12 Virus count-replay checks bring the
validated total to 100.
The Sample merge does not constitute a new raw-data reconstruction. Data tables are
distributed in the separate data candidate; `data_bundle_relative_path` in the
catalog resolves inside that bundle, not inside this code repository. This README
does not assert a hosted data release or a GitHub download URL before publication.

## Citation and licensing

Cite the original paper for every family used; DOI links are in the
[family methods and sources](docs/DATASET_QC_REPRODUCIBILITY.md). Original code is
covered by [LICENSE](LICENSE). Author data retain source-specific terms; code MIT
does not grant blanket redistribution rights over upstream datasets.
''',
    'zh': '''## QC 与独立复现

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
''',
}


def main():
    lang = 'en'
    if '--lang' in sys.argv:
        lang = sys.argv[sys.argv.index('--lang') + 1]
    if lang not in ('en', 'zh'):
        raise SystemExit('--lang must be en or zh')
    header = HEADER[lang]
    boundary = header.rfind('\n## ') + 1
    header = header[:boundary] + CHARACTERISTIC_INTRO[lang] + header[boundary:]
    text = (header + '\n'.join(family_section(f, lang) for f in FAMILY_ORDER)
            + '\n' + FOOTER[lang])
    target = R / ('README_ZH.md' if lang == 'zh' else 'README.md')
    if '--check' in sys.argv:
        if target.read_text(encoding='utf-8') != text:
            raise SystemExit(f'{target.name} is stale; run with --lang {lang}')
        print(f'{target.name} is current ({len(rows)} task versions)')
    else:
        target.write_text(text, encoding='utf-8')
        print(f'Rendered {target.name}: {len(FAMILY_ORDER)} families, {len(rows)} task versions')


if __name__ == '__main__':
    main()
