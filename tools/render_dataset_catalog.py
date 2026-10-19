"""Render the root README catalog from metadata/dataset_catalog_87.csv.

Run from anywhere: python tools/render_dataset_catalog.py
The output is deterministic; --check exits non-zero if README.md is stale.
"""
import csv
import pathlib
import re
import sys

R = pathlib.Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(R / 'metadata/dataset_catalog_87.csv', newline='', encoding='utf-8')))

FAMILY_ORDER = ['castillo', 'danio', 'david', 'geisberg', 'maputr', 'penta', 'rabani',
                'sabeti', 'sample', 'su', 'tria', 'virus197', 'yeast_leaders', 'yeast_random']

META = {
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
                   label='`AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]`', unit='ln RNA/DNA activity'),
    'penta': dict(title='Therna / ARC Penta', anchor='penta', utr='5′UTR',
                  system='H. sapiens (cell-line host); designed library', cells='16 cell lines',
                  label='`ln(1 + E_24h)`', unit='ln1p normalized expression'),
    'rabani': dict(title='Rabani 2017', anchor='rabani', utr='3′UTR',
                   system='D. rerio (host); endogenous/designed inserts', cells='embryo, oocyte',
                   label='AM views: `AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta: `ln((ln(2)/median_files(beta)) / 1 h)`',
                   unit='ln half-life (1 h)'),
    'sabeti': dict(title='Griesemer 2021 / Sabeti', anchor='sabeti', utr='3′UTR',
                   system='H. sapiens-derived alleles', cells='6 cell lines',
                   label='`AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)`', unit='log2 RNA/DNA activity'),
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
}

NOTES = {
    'sample': 'F141 merges the five former varying-length subsets; `subset` remains a row-level column. Historical subset tasks are preserved outside the current 87-version catalog. All four tasks start from the audited bundled measurement layer; no raw-read reconstruction is claimed.',
    'rabani': '`[extra]` marks an alternative condition/aggregation view, not an independent experiment. A+/A− denote polyadenylation status, not modified nucleotides.',
    'su': 'F029 has a verified public counterpart; its convenience route still starts from bundled annotation.',
    'geisberg': 'The hour unit is the researcher-approved annotation convention, not an independently recovered GEO unit conversion.',
    'virus197': 'Host and RNA-modification provenance remain qualified; technical packaging does not lift the scientific HOLD.',
}


def fmt_int(x):
    return f'{int(x):,}'


def fmt_len(r):
    a, b = r['length_min_nt'], r['length_max_nt']
    return a if a == b else f'{a}–{b}'


def public(r):
    return r['public_source_counterpart_verified'] == 'True'


def repro(r):
    return 'Public' if public(r) else 'Bundled'


def task_name(r):
    fam, tid, cond = r['family'], r['task_id'], r['condition']
    if fam == 'castillo':
        cell = {'F127': 'HepG2', 'F128': 'T_cell', 'F129': 'HEK293T', 'F130': 'HEK293T'}[tid[:4]]
        detail = {'F127': 'defined · Rep1', 'F128': 'defined · Rep1',
                  'F129': 'random N25', 'F130': 'random N50'}[tid[:4]]
        return f'{tid[:4]} · {cell} · {detail}'
    if fam == 'danio':
        return f'F131 · {cond}'
    if fam == 'david':
        cell = {'F004': 'Beas2B', 'F005': 'Jurkat'}[tid[:4]]
        return f'{tid[:4]} · {cell}'
    if fam == 'geisberg':
        return 'F020 · isoform half-life'
    if fam == 'maputr':
        handle, rest = tid.split('_', 1)
        variant = rest.split('_')[-1]
        cell = {'F010A': 'HeLa', 'F011A': 'HEK293', 'F012A': 'HeLa'}[handle]
        source = {'F010A': 'COSMIC', 'F011A': 'gnomAD', 'F012A': 'gnomAD'}[handle]
        return f'{handle} · {cell} · {source} · {variant}'
    if fam == 'penta':
        m = re.match(r'F157____(.+?)__24h$', tid)
        return f'F157 · {m.group(1)} · 24 h'
    if fam == 'rabani':
        names = {
            'F018____stability_label': 'F018 · embryo · A− · mean log half-life',
            'F019____stability_label': 'F019 · oocyte · A− · mean log half-life',
            'RABANI_A_PLUS_EMBRYO': 'A+ · embryo · mean log half-life [extra]',
            'RABANI_A_PLUS_OOCYTE': 'A+ · oocyte · mean log half-life [extra]',
            'RABANI_MEDIAN_BETA_EMBRYO_AMINUS': 'A− · embryo · median beta [extra]',
            'RABANI_MEDIAN_BETA_EMBRYO_APLUS': 'A+ · embryo · median beta [extra]',
            'RABANI_MEDIAN_BETA_OOCYTE_AMINUS': 'A− · oocyte · median beta [extra]',
            'RABANI_MEDIAN_BETA_OOCYTE_APLUS': 'A+ · oocyte · median beta [extra]',
        }
        return names[tid]
    if fam == 'sabeti':
        cell = {'F021': 'GM12878', 'F022': 'HEK293FT', 'F023': 'HEPG2',
                'F024': 'HMEC', 'F025': 'K562', 'F026': 'SKNSH'}[tid[:4]]
        return f'{tid[:4]} · {cell}'
    if fam == 'sample':
        detail = {'F136____rl': 'designed library', 'F139____rl': 'unmodified eGFP',
                  'F140____rl': 'mCherry', 'F141__varying_length_25to100__rl': 'varying length 25–100 nt'}[tid]
        return f'{tid.split("_")[0]} · {detail}'
    if fam == 'su':
        cell = {'F028': 'HEK293T', 'F029': 'SHSY5Y'}[tid[:4]]
        return f'{tid[:4]} · {cell}'
    if fam == 'tria':
        return f'F158 · {re.match(r"F158____(.+)$", tid).group(1)}'
    if fam == 'virus197':
        return {'F017____stability_score_36h_vs_0h': 'F017 · mutation UMI',
                'F027____stability_score_36h_vs_0h': 'F027 · secondary baseMean>10'}[tid]
    if fam == 'yeast_leaders':
        return 'AKIRTAVA · native mean YFP'
    if fam == 'yeast_random':
        return 'F133 · growth rate'
    raise ValueError(tid)


def sort_key(r):
    if r['family'] == 'danio':
        return int(re.search(r'(\d+)\s*hpf', r['condition']).group(1))
    return r['task_id']


def family_section(fam):
    m = META[fam]
    fr = sorted((r for r in rows if r['family'] == fam), key=sort_key)
    n_pub, n = sum(public(r) for r in fr), len(fr)
    if fam == 'rabani':
        count = f'2 tasks + 6 views · {n_pub}/{n} public'
    else:
        count = f'{n} task{"s" if n != 1 else ""} · {n_pub}/{n} public'
    out = [
        f'<a id="{m["anchor"]}"></a>',
        f'### [{m["title"]}](docs/DATASET_QC_REPRODUCIBILITY.md#{m["anchor"]}) · {m["utr"]}',
        '',
        f'**{count}** · {m["system"]} · {m["cells"]}  ',
        f'**Label** {m["label"]} · **Unit** {m["unit"]}',
        '',
        '| Task | N_samples | Length (nt) | CV / protected | Reproduction |',
        '|---|---:|---:|---:|---|',
    ]
    for r in fr:
        out.append(f'| {task_name(r)} | {fmt_int(r["N_samples"])} | {fmt_len(r)} | '
                   f'{fmt_int(r["N_CV"])} / {fmt_int(r["N_protected"])} | {repro(r)} |')
    out.append('')
    if fam in NOTES:
        out.extend([NOTES[fam], ''])
    return '\n'.join(out)


HEADER = '''# EXACT_UTR — Dataset Catalog

A research catalog and reproducible processing collection for **14 non-CoM experiment families: 81 existing task handles + 6 supplementary Rabani views = 87 task versions**. CoM is excluded.

Snapshot **2026-10-19** · source candidate **Sample merge R3** · [CSV](metadata/dataset_catalog_87.csv) · [JSON](metadata/dataset_catalog_87.json) · [QC, labels and sources](docs/DATASET_QC_REPRODUCIBILITY.md)

Technical replay is verified at each declared source layer. This is not a raw-read reconstruction claim, not a scientific-admission decision, and not a training authorization.

## Reading the catalog

- `N_samples`: retained sequence–label rows after task-specific QC and consolidation. Current exports contain one row per canonical sequence, so `N_unique_sequences = N_samples`.
- `Length`: observed min–max of the model input sequence, in nt. A single number means all retained sequences have that length.
- `CV / protected`: ten-fold-eligible rows / held-out protected rows. Their sum is `N_samples`; protected rows never enter cross-validation or training.
- `Public`: a verified public sequence/count, normalized-timecourse or author-QC table reconstruction. It does not imply raw FASTQ replay.
- `Bundled`: an approved supplied annotation or measurement layer. Upstream public reconstruction is not claimed.
- No current target is z-scored or rank-transformed, even where a historical ID contains `z_log2`.
- Task labels are shortened for readability (`F127 · HepG2`); full task IDs, versions, source hashes and fold counts are in the CSV/JSON.

Coverage: **70 public-source counterparts · 17 bundled-only starts · 87 total versions**. Existing handles contribute 68 public / 13 bundled; the six Rabani views add 2 public / 4 bundled.

## Family index

[Castillo-Hair](#castillo) · [DaniO5P](#danio) · [David](#david) · [Geisberg](#geisberg) · [MapUTR](#maputr) · [Penta](#penta) · [Rabani](#rabani) · [Sabeti](#sabeti) · [Sample](#sample) · [Su](#su) · [Tria](#tria) · [Virus197](#virus197) · [Akirtava](#yeast_leaders) · [Cuperus](#yeast_random)

## Families and tasks

'''

FOOTER = '''## QC and independent reproduction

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

## Evaluation and release status

Random 10-fold IID keeps identical canonical sequences in a single fold. Group-OOD
results are separate. All 87 listed versions passed the exact crossfold sequence
check (0 failures). Protected membership, including Penta lockbox and the eight
Sample varying-length rows, remains intact. Source/QC verification and training
eligibility are separate; no model training or automatic scientific admission has
been performed. Seventeen existing-task versions differ from historical
cohort/labels and remain explicitly versioned. Original registries and official
historical splits are unchanged.

The current regression suite passed 75 tests, including four merge-specific checks.
The Sample merge does not constitute a new raw-data reconstruction. Data tables are
distributed in the separate data candidate; `data_bundle_relative_path` in the
catalog resolves inside that bundle, not inside this code repository. This README
does not assert a hosted release or a GitHub download URL before publication.

## Citation and licensing

Cite the original paper for every family used; DOI links are in the
[family methods and sources](docs/DATASET_QC_REPRODUCIBILITY.md). Original code is
covered by [LICENSE](LICENSE). Author data retain source-specific terms; code MIT
does not grant blanket redistribution rights over upstream datasets.
'''

text = HEADER + '\n'.join(family_section(f) for f in FAMILY_ORDER) + '\n' + FOOTER
target = R / 'README.md'
if '--check' in sys.argv:
    if target.read_text(encoding='utf-8') != text:
        raise SystemExit('README.md is stale; run python tools/render_dataset_catalog.py')
    print(f'README.md is current ({len(rows)} task versions)')
else:
    target.write_text(text, encoding='utf-8')
    print(f'Rendered {len(FAMILY_ORDER)} families and {len(rows)} task versions')
