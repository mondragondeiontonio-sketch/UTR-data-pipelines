# EXACT_UTR — Dataset Catalog

A research catalog and reproducible processing collection for **81 existing task handles + 6 supplementary Rabani views = 87 task versions**. CoM is excluded.

Snapshot **2026-10-19** · source candidate **Sample merge R3** · [CSV](metadata/dataset_catalog_87.csv) · [JSON](metadata/dataset_catalog_87.json) · [QC, labels and sources](docs/DATASET_QC_REPRODUCIBILITY.md) · [中文目录](README_ZH.md) · [Pilot learnability](analysis/pilot_learnability/README.md)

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

## Sequence compressibility and future learnability

The task tables include **pilot-reference** coding statistics, not new measurements
of every current catalog release: **81 non-CoM pilot tasks / 243 held-out folds**.
`b₆ pilot` is Huffman bits per consumed nucleotide; `R₆ pilot = b₆ / 2` is the
fraction of the fixed 2-bit/nt baseline (**lower means more compressible**).
`N_pilot` identifies the scored pilot CV pool, not the current table's full N.

**† marks 18 pilot-vs-current CV count differences. Those values are historical
pilot references only, not scores for the current release cohort.** The other
63 count matches do not establish byte-identical sequences/splits either. The
existing release-version QC notes use a different baseline and are not changed.
Six supplementary Rabani views remain unmeasured; a dash never means zero.

See [method, scope and interpretation](docs/SEQUENCE_COMPRESSIBILITY.md),
[all pilot results](analysis/compressibility/results/pilot_summary.csv),
[fold results](analysis/compressibility/results/pilot_folds.csv), and the
[version-aware crosswalk](analysis/compressibility/results/catalog_characteristics.csv).
The [portable code](analysis/compressibility/compute.py) uses numeric labels neither
to fit nor to evaluate the codebook. This descriptor characterizes sequence
redundancy under a fixed protocol, **not task quality or learnability**. CoM
measurements and all row-level sequence/label/coding arrays remain excluded.

### Pilot learnability (102-task v2 pilot)

A separate **102-task, 8-model pilot** now reports observed learnability next to
held-out compressibility, together with compute-feasibility ETA scenarios and the
full formula derivations: **[pilot README](analysis/pilot_learnability/README.md)**.
The primary cohort is 95 eligible datasets over test folds {0, 3, 7}; the headline
association is Spearman rho = -0.225 (source-family cluster-bootstrap 95% CI
[-0.746, 0.239], crossing zero), so it does **not** support a general
"more compressible implies more learnable" claim. This pilot uses a different
cohort and protocol from the 87-version catalog; it adds documents only and
revises no catalog value, label or split.

## Families and tasks

<a id="castillo"></a>
### [Castillo-Hair 2024](docs/DATASET_QC_REPRODUCIBILITY.md#castillo) · 5′UTR

**4 tasks · 4/4 public** · H. sapiens (host); synthetic/designed inserts · HEK293T, HepG2, T_cell  
**Label** `AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)` · **Unit** MRL

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HepG2 · defined · Rep1 | 288,572 | 50 | 288,572 / 0 | Public | 1.990828 | 0.995414 | 288,572 |
| T_cell · defined · Rep1 | 349,633 | 50 | 349,632 / 1 | Public | 1.989703 | 0.994851 | 349,632 |
| HEK293T · random N25 | 113,199 | 25 | 113,199 / 0 | Public | 1.981254 | 0.990627 | 113,199 |
| HEK293T · random N50 | 148,689 | 50 | 148,689 / 0 | Public | 1.977503 | 0.988751 | 148,689 |

<a id="danio"></a>
### [Reimão-Pinto / DaniO5P](docs/DATASET_QC_REPRODUCIBILITY.md#danio) · 5′UTR

**4 tasks · 0/4 public** · D. rerio · embryo  
**Label** `log2(author MRL at task hpf)` · **Unit** log2(MRL)

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| 2 hpf | 18,021 | 15–238 | 18,021 / 0 | Bundled | 1.968486 | 0.984243 | 18,021 |
| 4 hpf | 18,021 | 15–238 | 18,021 / 0 | Bundled | 1.968486 | 0.984243 | 18,021 |
| 6 hpf | 18,021 | 15–238 | 18,021 / 0 | Bundled | 1.968486 | 0.984243 | 18,021 |
| 10 hpf | 18,021 | 15–238 | 18,021 / 0 | Bundled | 1.968486 | 0.984243 | 18,021 |

<a id="david"></a>
### [Siegel 2022 (David)](docs/DATASET_QC_REPRODUCIBILITY.md#david) · 3′UTR

**2 tasks · 2/2 public** · H. sapiens (host); human/designed inserts · Beas2B, Jurkat  
**Label** `q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)` · **Unit** retention index [0,1]

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| Beas2B | 7,613 | 150–170 | 7,613 / 0 | Public | 1.914704† | 0.957352† | 7,231† |
| Jurkat | 30,253 | 150–170 | 30,253 / 0 | Public | 1.908647† | 0.954324† | 28,739† |

<a id="geisberg"></a>
### [Geisberg 2014](docs/DATASET_QC_REPRODUCIBILITY.md#geisberg) · 3′UTR

**1 task · 0/1 public** · S. cerevisiae · yeast endogenous transcripts  
**Label** `supplied native isoform half-life` · **Unit** h

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| isoform half-life | 21,244 | 1–400 | 21,244 / 0 | Bundled | 1.836992 | 0.918496 | 21,244 |

The hour unit is the researcher-approved annotation convention, not an independently recovered GEO unit conversion.

<a id="maputr"></a>
### [Fu 2024 / MapUTR](docs/DATASET_QC_REPRODUCIBILITY.md#maputr) · 3′UTR

**6 tasks · 6/6 public** · H. sapiens-derived alleles · HEK293, HeLa  
**Label** `AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]` · **Unit** ln RNA/DNA activity

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HeLa · COSMIC · ALT | 11,929 | 164 | 11,929 / 0 | Public | 1.955886† | 0.977943† | 8,805† |
| HeLa · COSMIC · REF | 8,828 | 164 | 8,828 / 0 | Public | 1.956330† | 0.978165† | 8,805† |
| HEK293 · gnomAD · ALT | 14,470 | 164 | 14,470 / 0 | Public | 1.948301† | 0.974151† | 13,769† |
| HEK293 · gnomAD · REF | 13,699 | 164 | 13,699 / 0 | Public | 1.949130† | 0.974565† | 13,696† |
| HeLa · gnomAD · ALT | 14,474 | 164 | 14,474 / 0 | Public | 1.948562† | 0.974281† | 13,774† |
| HeLa · gnomAD · REF | 13,702 | 164 | 13,702 / 0 | Public | 1.949123† | 0.974562† | 13,700† |

<a id="penta"></a>
### [Therna / ARC Penta](docs/DATASET_QC_REPRODUCIBILITY.md#penta) · 5′UTR

**16 tasks · 16/16 public** · H. sapiens (cell-line host); designed library · 16 cell lines  
**Label** `ln(1 + E_24h)` · **Unit** ln1p normalized expression

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| BT-474 · 24 h | 24,144 | 50 | 19,305 / 4,839 | Public | 1.869598 | 0.934799 | 19,305 |
| HCT15 · 24 h | 24,959 | 50 | 19,966 / 4,993 | Public | 1.873921 | 0.936961 | 19,966 |
| HEC-1-A · 24 h | 26,377 | 50 | 21,083 / 5,294 | Public | 1.881334 | 0.940667 | 21,083 |
| HT-29 · 24 h | 22,230 | 50 | 17,793 / 4,437 | Public | 1.863776 | 0.931888 | 17,793 |
| KATO_III · 24 h | 25,476 | 50 | 20,381 / 5,095 | Public | 1.875865 | 0.937932 | 20,381 |
| LS_180 · 24 h | 26,326 | 50 | 21,047 / 5,279 | Public | 1.880124 | 0.940062 | 21,047 |
| LoVo · 24 h | 24,457 | 50 | 19,525 / 4,932 | Public | 1.870878 | 0.935439 | 19,525 |
| NCI-H1573 · 24 h | 23,837 | 50 | 19,061 / 4,776 | Public | 1.869516 | 0.934758 | 19,061 |
| NCI-H2030 · 24 h | 24,786 | 50 | 19,826 / 4,960 | Public | 1.872778 | 0.936389 | 19,826 |
| NCI-H2122 · 24 h | 24,450 | 50 | 19,546 / 4,904 | Public | 1.871358 | 0.935679 | 19,546 |
| NCI-H23 · 24 h | 24,503 | 50 | 19,565 / 4,938 | Public | 1.871114 | 0.935557 | 19,565 |
| NCI-H460 · 24 h | 25,865 | 50 | 20,675 / 5,190 | Public | 1.878438 | 0.939219 | 20,675 |
| PANC-1 · 24 h | 22,281 | 50 | 17,820 / 4,461 | Public | 1.863365 | 0.931682 | 17,820 |
| SW1417 · 24 h | 24,348 | 50 | 19,475 / 4,873 | Public | 1.871711 | 0.935856 | 19,475 |
| SW480 · 24 h | 27,012 | 50 | 21,617 / 5,395 | Public | 1.884783 | 0.942391 | 21,617 |
| SW48 · 24 h | 25,696 | 50 | 20,559 / 5,137 | Public | 1.876986 | 0.938493 | 20,559 |

<a id="rabani"></a>
### [Rabani 2017](docs/DATASET_QC_REPRODUCIBILITY.md#rabani) · 3′UTR

**2 tasks + 6 views · 4/8 public** · D. rerio (host); endogenous/designed inserts · embryo, oocyte  
**Label** AM views: `AM[ln((ln(2)/beta_r) / 1 h)]` · median-beta: `ln((ln(2)/median_files(beta)) / 1 h)` · **Unit** ln half-life (1 h)

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| embryo · A− · mean log half-life | 79,759 | 110 | 79,759 / 0 | Public | 1.941747† | 0.970874† | 89,044† |
| oocyte · A− · mean log half-life | 66,430 | 110 | 66,430 / 0 | Public | 1.960126† | 0.980063† | 43,591† |
| embryo · A+ · mean log half-life [extra] | 89,044 | 110 | 89,044 / 0 | Public | — | — | Not measured |
| oocyte · A+ · mean log half-life [extra] | 43,591 | 110 | 43,591 / 0 | Public | — | — | Not measured |
| embryo · A− · median beta [extra] | 79,759 | 110 | 79,759 / 0 | Bundled | — | — | Not measured |
| embryo · A+ · median beta [extra] | 89,044 | 110 | 89,044 / 0 | Bundled | — | — | Not measured |
| oocyte · A− · median beta [extra] | 66,430 | 110 | 66,430 / 0 | Bundled | — | — | Not measured |
| oocyte · A+ · median beta [extra] | 43,591 | 110 | 43,591 / 0 | Bundled | — | — | Not measured |

`[extra]` marks an alternative condition/aggregation view, not an independent experiment. A+/A− denote polyadenylation status, not modified nucleotides.

<a id="sabeti"></a>
### [Griesemer 2021 / Sabeti](docs/DATASET_QC_REPRODUCIBILITY.md#sabeti) · 3′UTR

**6 tasks · 6/6 public** · H. sapiens-derived alleles · 6 cell lines  
**Label** `AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)` · **Unit** log2 RNA/DNA activity

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| GM12878 | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941691† | 0.970845† | 29,816† |
| HEK293FT | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941652† | 0.970826† | 29,812† |
| HEPG2 | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941691† | 0.970845† | 29,816† |
| HMEC | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941691† | 0.970845† | 29,816† |
| K562 | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941691† | 0.970845† | 29,816† |
| SKNSH | 30,058 | 16–101 | 30,058 / 0 | Public | 1.941691† | 0.970845† | 29,816† |

<a id="sample"></a>
### [Sample 2019](docs/DATASET_QC_REPRODUCIBILITY.md#sample) · 5′UTR

**4 tasks · 0/4 public** · H. sapiens (host); synthetic/human inserts · HEK293T  
**Label** `AM_available_reps[AM_same-sequence-within-rep(author MRL)]` · **Unit** MRL

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| designed library | 100,017 | 50 | 99,301 / 716 | Bundled | 1.949777 | 0.974889 | 99,301 |
| unmodified eGFP | 308,882 | 50 | 308,882 / 0 | Bundled | 1.990346 | 0.995173 | 308,882 |
| mCherry | 210,641 | 50 | 210,641 / 0 | Bundled | 1.999908 | 0.999954 | 210,641 |
| varying length 25–100 nt | 106,530 | 25–100 | 106,522 / 8 | Bundled | 1.996697 | 0.998348 | 106,522 |

The varying-length task merges the five former subsets; `subset` remains a row-level column. Historical subset tasks are preserved outside the current 87-version catalog. All four tasks start from the audited bundled measurement layer; no raw-read reconstruction is claimed.

<a id="su"></a>
### [Su 2025](docs/DATASET_QC_REPRODUCIBILITY.md#su) · 3′UTR

**2 tasks · 1/2 public** · H. sapiens (host); human/designed inserts · HEK293T, SHSY5Y  
**Label** `ln(author half_life_min / 1 min)` · **Unit** ln half-life (1 min)

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| HEK293T | 2,280 | 121–143 | 2,280 / 0 | Bundled | 1.866946 | 0.933473 | 2,280 |
| SHSY5Y | 3,198 | 121–150 | 3,198 / 0 | Public | 1.866793 | 0.933396 | 3,198 |

The SHSY5Y task has a verified public counterpart; its convenience route still starts from bundled annotation.

<a id="tria"></a>
### [Therna / ARC Tria](docs/DATASET_QC_REPRODUCIBILITY.md#tria) · 3′UTR

**30 tasks · 30/30 public** · H. sapiens (cell-line host); designed library · 30 cell lines  
**Label** `-ln(1 + k / (1 h^-1))` · **Unit** negative ln1p decay rate

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| A-172 | 23,840 | 240 | 23,840 / 0 | Public | 1.937490 | 0.968745 | 23,840 |
| A-427 | 20,311 | 240 | 20,311 / 0 | Public | 1.938836 | 0.969418 | 20,311 |
| A498 | 23,138 | 240 | 23,138 / 0 | Public | 1.937514 | 0.968757 | 23,138 |
| A549 | 24,400 | 240 | 24,400 / 0 | Public | 1.937440 | 0.968720 | 24,400 |
| AsPC-1 | 23,008 | 240 | 23,008 / 0 | Public | 1.937686 | 0.968843 | 23,008 |
| BT-474 | 22,480 | 240 | 22,480 / 0 | Public | 1.938354 | 0.969177 | 22,480 |
| C-33A | 21,197 | 240 | 21,197 / 0 | Public | 1.938245 | 0.969122 | 21,197 |
| C32 | 24,482 | 240 | 24,482 / 0 | Public | 1.937258 | 0.968629 | 24,482 |
| H4 | 23,103 | 240 | 23,103 / 0 | Public | 1.937820 | 0.968910 | 23,103 |
| HOP62 | 24,311 | 240 | 24,311 / 0 | Public | 1.937374 | 0.968687 | 24,311 |
| HT-29 | 21,666 | 240 | 21,666 / 0 | Public | 1.936938 | 0.968469 | 21,666 |
| Hs_766T | 23,221 | 240 | 23,221 / 0 | Public | 1.937776 | 0.968888 | 23,221 |
| J82 | 23,994 | 240 | 23,994 / 0 | Public | 1.937511 | 0.968756 | 23,994 |
| KATO_III | 19,738 | 240 | 19,738 / 0 | Public | 1.938328 | 0.969164 | 19,738 |
| LOX-IMVI | 23,708 | 240 | 23,708 / 0 | Public | 1.937637 | 0.968819 | 23,708 |
| LS_180 | 22,960 | 240 | 22,960 / 0 | Public | 1.937903 | 0.968951 | 22,960 |
| LoVo | 23,280 | 240 | 23,280 / 0 | Public | 1.938037 | 0.969018 | 23,280 |
| MIA_PaCa-2 | 21,488 | 240 | 21,488 / 0 | Public | 1.938061 | 0.969031 | 21,488 |
| NCI-H1792 | 23,476 | 240 | 23,476 / 0 | Public | 1.937863 | 0.968931 | 23,476 |
| NCI-H2030 | 24,503 | 240 | 24,503 / 0 | Public | 1.937579 | 0.968789 | 24,503 |
| NCI-H2122 | 23,221 | 240 | 23,221 / 0 | Public | 1.937910 | 0.968955 | 23,221 |
| NCI-H23 | 24,150 | 240 | 24,150 / 0 | Public | 1.937598 | 0.968799 | 24,150 |
| NCI-H460 | 24,737 | 240 | 24,737 / 0 | Public | 1.937096 | 0.968548 | 24,737 |
| PANC-1 | 19,046 | 240 | 19,046 / 0 | Public | 1.935369 | 0.967685 | 19,046 |
| RPMI-7951 | 19,740 | 240 | 19,740 / 0 | Public | 1.938569 | 0.969284 | 19,740 |
| SW48 | 23,078 | 240 | 23,078 / 0 | Public | 1.937942 | 0.968971 | 23,078 |
| SW480 | 23,177 | 240 | 23,177 / 0 | Public | 1.937627 | 0.968814 | 23,177 |
| SW_1271 | 24,306 | 240 | 24,306 / 0 | Public | 1.937532 | 0.968766 | 24,306 |
| SW_900 | 23,552 | 240 | 23,552 / 0 | Public | 1.937831 | 0.968915 | 23,552 |
| hTERT-HPNE | 24,199 | 240 | 24,199 / 0 | Public | 1.937444 | 0.968722 | 24,199 |

<a id="virus197"></a>
### [Virus197](docs/DATASET_QC_REPRODUCIBILITY.md#virus197) · 3′UTR

**2 tasks · 0/2 public** · Viral inserts; human assay host · HEK293T  
**Label** `log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))` · **Unit** log2 CPM retention

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| mutation UMI | 4,655 | 224–230 | 4,655 / 0 | Bundled | 1.352319 | 0.676159 | 4,655 |
| secondary baseMean>10 | 4,505 | 197 | 4,505 / 0 | Bundled | 1.995696† | 0.997848† | 3,059† |

Host and RNA-modification provenance remain qualified; technical packaging does not lift the scientific HOLD.

<a id="yeast_leaders"></a>
### [Akirtava 2025](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_leaders) · 5′UTR

**1 task · 0/1 public** · S. cerevisiae · yeast  
**Label** `mean(Rep1YFP, Rep2YFP, Rep3YFP)` · **Unit** normalized YFP

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| native mean YFP | 11,027 | 6–184 | 11,027 / 0 | Bundled | 1.805731† | 0.902866† | 9,382† |

<a id="yeast_random"></a>
### [Cuperus 2017](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_random) · 5′UTR

**1 task · 1/1 public** · S. cerevisiae (host); random inserts · BY4741  
**Label** `author growth/enrichment score` · **Unit** growth score

| Task | N_samples | Length (nt) | CV / protected | Reproduction | b₆ pilot (bit/nt) | R₆ pilot | N_pilot |
|---|---:|---:|---:|---|---:|---:|---:|
| growth rate | 489,348 | 50 | 489,348 / 0 | Public | 1.997438 | 0.998719 | 489,348 |

## QC and independent reproduction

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
