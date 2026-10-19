# EXACT_UTR — Dataset Catalog

A research catalog and reproducible processing collection for **14 non-CoM experiment
families, 85 existing task handles and 6 supplementary Rabani views: 91 task versions**.
CoM is excluded. Catalog snapshot: **2026-10-19**, source candidate: **20261018 R2**.

Explore [family overview](#family-overview), [all 91 task versions](#task-catalog),
[QC, label definitions and sources](docs/DATASET_QC_REPRODUCIBILITY.md), or download the
machine-readable [CSV](metadata/dataset_catalog_91.csv) /
[JSON](metadata/dataset_catalog_91.json). Technical replay is verified at each declared
source layer; this is not a complete raw-read reproduction claim or automatic scientific
admission into an active benchmark.

## Reading the catalog

- `N_samples`: retained sequence–label rows after task-specific QC and consolidation.
- `N_unique_sequences`: distinct canonical sequences in those retained rows. It is
  independently defined; the counts happen to match because these exports contain
  one row per canonical sequence. They are not source read/observation counts.
- `Length`: observed min–max of the actual model input sequence, in nt.
- `CV / protected`: ten-fold-eligible rows / held-out protected rows. Their sum is
  `N_samples`; protected rows must not enter cross-validation or training.
- `[extra]`: an alternative Rabani condition/aggregation view, not a new independent
  experiment. A+ and A− denote polyadenylation status, not modified nucleotides.
- `Public counterpart`: public sequence/count, normalized-timecourse or author-QC
  table reconstruction has been verified. It does not imply raw FASTQ replay.
  Su F029 has a public counterpart although its current convenience route starts
  from bundled annotation. `Bundled layer` starts from approved supplied annotation
  or measurements; upstream public reconstruction is not claimed.

## Family overview

Sample ranges are per task version; they must not be summed as independent molecules.
The public column includes supplementary views (70/91 overall, 68/85 existing tasks).

| Family / methods | UTR | Species / insert origin | Cells / systems | Measured label | Tasks | N_samples range | Length (nt) | Public / versions |
|---|---|---|---|---|---|---|---|---|
| [Castillo-Hair 2024](docs/DATASET_QC_REPRODUCIBILITY.md#castillo) | 5′UTR | H. sapiens (host); synthetic/designed inserts | HEK293T, HepG2, T_cell | AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj) | 4 | 113,199–349,633 | 25–50 | 4/4 |
| [Reimão-Pinto / DaniO5P](docs/DATASET_QC_REPRODUCIBILITY.md#danio) | 5′UTR | D. rerio | embryo | log2(author MRL at task hpf) | 4 | 18,021–18,021 | 15–238 | 0/4 |
| [Siegel 2022 (David)](docs/DATASET_QC_REPRODUCIBILITY.md#david) | 3′UTR | H. sapiens (host); human/designed inserts | Beas2B, Jurkat | q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt) | 2 | 7,613–30,253 | 150–170 | 2/2 |
| [Geisberg 2014](docs/DATASET_QC_REPRODUCIBILITY.md#geisberg) | 3′UTR | S. cerevisiae | yeast endogenous transcripts | supplied native isoform half-life | 1 | 21,244–21,244 | 1–400 | 0/1 |
| [Fu 2024 / MapUTR](docs/DATASET_QC_REPRODUCIBILITY.md#maputr) | 3′UTR | H. sapiens-derived alleles | HEK293, HeLa | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | 6 | 8,828–14,474 | 164–164 | 6/6 |
| [Therna / ARC Penta](docs/DATASET_QC_REPRODUCIBILITY.md#penta) | 5′UTR | H. sapiens (cell-line host); designed library | BT-474, HCT15, HEC-1-A, HT-29, KATO_III, LS_180, LoVo, NCI-H1573, NCI-H2030, NCI-H2122, NCI-H23, NCI-H460, PANC-1, SW1417, SW48, SW480 | ln(1 + E_24h) | 16 | 22,230–27,012 | 50–50 | 16/16 |
| [Rabani 2017](docs/DATASET_QC_REPRODUCIBILITY.md#rabani) | 3′UTR | D. rerio (host); endogenous/designed inserts | embryo, oocyte | AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2) | 2 + 6 views | 43,591–89,044 | 110–110 | 4/8 |
| [Griesemer 2021 / Sabeti](docs/DATASET_QC_REPRODUCIBILITY.md#sabeti) | 3′UTR | H. sapiens-derived alleles | GM12878, HEK293FT, HEPG2, HMEC, K562, SKNSH | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | 6 | 30,058–30,058 | 16–101 | 6/6 |
| [Sample 2019](docs/DATASET_QC_REPRODUCIBILITY.md#sample) | 5′UTR | H. sapiens (host); synthetic/human inserts | HEK293T | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | 8 | 874–308,882 | 25–100 | 0/8 |
| [Su 2025](docs/DATASET_QC_REPRODUCIBILITY.md#su) | 3′UTR | H. sapiens (host); human/designed inserts | HEK293T, SHSY5Y | ln(author half_life_min / 1 min) | 2 | 2,280–3,198 | 121–150 | 1/2 |
| [Therna / ARC Tria](docs/DATASET_QC_REPRODUCIBILITY.md#tria) | 3′UTR | H. sapiens (cell-line host); designed library | A-172, A-427, A498, A549, AsPC-1, BT-474, C-33A, C32, H4, HOP62, HT-29, Hs_766T, J82, KATO_III, LOX-IMVI, LS_180, LoVo, MIA_PaCa-2, NCI-H1792, NCI-H2030, NCI-H2122, NCI-H23, NCI-H460, PANC-1, RPMI-7951, SW48, SW480, SW_1271, SW_900, hTERT-HPNE | -ln(1 + k / (1 h^-1)) | 30 | 19,046–24,737 | 240–240 | 30/30 |
| [Virus197](docs/DATASET_QC_REPRODUCIBILITY.md#virus197) | 3′UTR | Viral inserts; human assay host | HEK293T (paper; verify exact screen condition) | log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1)) | 2 | 4,505–4,655 | 197–230 | 0/2 |
| [Akirtava 2025](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_leaders) | 5′UTR | S. cerevisiae | yeast | mean(Rep1YFP, Rep2YFP, Rep3YFP) | 1 | 11,027–11,027 | 6–184 | 0/1 |
| [Cuperus 2017](docs/DATASET_QC_REPRODUCIBILITY.md#yeast_random) | 5′UTR | S. cerevisiae (host); random inserts | BY4741 | author growth/enrichment score | 1 | 489,348–489,348 | 50–50 | 1/1 |

## Task catalog

The complete table contains **91 rows**. Full provenance, versions, source hashes,
direction of effect and fold counts are in the linked CSV/JSON. Label direction and
measurement interpretation are defined per family in the
[QC and reproducibility guide](docs/DATASET_QC_REPRODUCIBILITY.md).
No current target is z-scored or rank-Gaussianized, even when a historical ID contains
`z_log2`. MRL, reporter RNA/DNA activity, normalized expression, growth enrichment,
retention and half-life are distinct measurements.

| Task version | Family | Cell / condition | N_samples | N_unique_sequences | Length (nt) | Label formula | Unit | CV / protected | Reproduction |
|---|---|---|---|---|---|---|---|---|---|
| F127____rl | castillo | HepG2; defined; Rep1 | 288,572 | 288,572 | 50–50 | AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj) | MRL: released polysome-fraction weighted ribosome-load scale | 288,572 / 0 | Public counterpart |
| F128____rl | castillo | T_cell; defined; Rep1 | 349,633 | 349,633 | 50–50 | MRL_Rep1 = sum_j(p_Rep1,j × w_Rep1,j) | MRL: released polysome-fraction weighted ribosome-load scale | 349,632 / 1 | Public counterpart |
| F129____rl | castillo | HEK293T; random N25 | 113,199 | 113,199 | 25–25 | AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj) | MRL: released polysome-fraction weighted ribosome-load scale | 113,199 / 0 | Public counterpart |
| F130____rl | castillo | HEK293T; random N50 | 148,689 | 148,689 | 50–50 | AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj) | MRL: released polysome-fraction weighted ribosome-load scale | 148,689 / 0 | Public counterpart |
| F131____z_log2_MRL_10hpf | danio | embryo; 10 hpf | 18,021 | 18,021 | 15–238 | log2(author MRL at task hpf) | log2(MRL / native MRL unit) | 18,021 / 0 | Bundled layer |
| F131____z_log2_MRL_2hpf | danio | embryo; 2 hpf | 18,021 | 18,021 | 15–238 | log2(author MRL at task hpf) | log2(MRL / native MRL unit) | 18,021 / 0 | Bundled layer |
| F131____z_log2_MRL_4hpf | danio | embryo; 4 hpf | 18,021 | 18,021 | 15–238 | log2(author MRL at task hpf) | log2(MRL / native MRL unit) | 18,021 / 0 | Bundled layer |
| F131____z_log2_MRL_6hpf | danio | embryo; 6 hpf | 18,021 | 18,021 | 15–238 | log2(author MRL at task hpf) | log2(MRL / native MRL unit) | 18,021 / 0 | Bundled layer |
| F004____mrna_stability | david | Beas2B; UNKNOWN | 7,613 | 7,613 | 150–170 | q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt) | dimensionless retention index [0,1] | 7,613 / 0 | Public counterpart |
| F005____mrna_stability | david | Jurkat; UNKNOWN | 30,253 | 30,253 | 150–170 | q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt) | dimensionless retention index [0,1] | 30,253 / 0 | Public counterpart |
| F020____half_life | geisberg | yeast endogenous transcripts; isoform half-life | 21,244 | 21,244 | 1–400 | supplied native isoform half-life | h (researcher-approved annotation convention) | 21,244 / 0 | Bundled layer |
| F010A_ALT | maputr | HeLa; COSMIC; ALT | 11,929 | 11,929 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 11,929 / 0 | Public counterpart |
| F010A_REF | maputr | HeLa; COSMIC; REF | 8,828 | 8,828 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 8,828 / 0 | Public counterpart |
| F011A_ALT | maputr | HEK293; gnomAD; ALT | 14,470 | 14,470 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 14,470 / 0 | Public counterpart |
| F011A_REF | maputr | HEK293; gnomAD; REF | 13,699 | 13,699 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 13,699 / 0 | Public counterpart |
| F012A_ALT | maputr | HeLa; gnomAD; ALT | 14,474 | 14,474 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 14,474 / 0 | Public counterpart |
| F012A_REF | maputr | HeLa; gnomAD; REF | 13,702 | 13,702 | 164–164 | AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)] | natural-log RNA/DNA reporter activity | 13,702 / 0 | Public counterpart |
| F157____BT-474__24h | penta | BT-474; 24 h | 24,144 | 24,144 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,305 / 4,839 | Public counterpart |
| F157____HCT15__24h | penta | HCT15; 24 h | 24,959 | 24,959 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,966 / 4,993 | Public counterpart |
| F157____HEC-1-A__24h | penta | HEC-1-A; 24 h | 26,377 | 26,377 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 21,083 / 5,294 | Public counterpart |
| F157____HT-29__24h | penta | HT-29; 24 h | 22,230 | 22,230 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 17,793 / 4,437 | Public counterpart |
| F157____KATO_III__24h | penta | KATO_III; 24 h | 25,476 | 25,476 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 20,381 / 5,095 | Public counterpart |
| F157____LS_180__24h | penta | LS_180; 24 h | 26,326 | 26,326 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 21,047 / 5,279 | Public counterpart |
| F157____LoVo__24h | penta | LoVo; 24 h | 24,457 | 24,457 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,525 / 4,932 | Public counterpart |
| F157____NCI-H1573__24h | penta | NCI-H1573; 24 h | 23,837 | 23,837 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,061 / 4,776 | Public counterpart |
| F157____NCI-H2030__24h | penta | NCI-H2030; 24 h | 24,786 | 24,786 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,826 / 4,960 | Public counterpart |
| F157____NCI-H2122__24h | penta | NCI-H2122; 24 h | 24,450 | 24,450 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,546 / 4,904 | Public counterpart |
| F157____NCI-H23__24h | penta | NCI-H23; 24 h | 24,503 | 24,503 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,565 / 4,938 | Public counterpart |
| F157____NCI-H460__24h | penta | NCI-H460; 24 h | 25,865 | 25,865 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 20,675 / 5,190 | Public counterpart |
| F157____PANC-1__24h | penta | PANC-1; 24 h | 22,281 | 22,281 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 17,820 / 4,461 | Public counterpart |
| F157____SW1417__24h | penta | SW1417; 24 h | 24,348 | 24,348 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 19,475 / 4,873 | Public counterpart |
| F157____SW480__24h | penta | SW480; 24 h | 27,012 | 27,012 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 21,617 / 5,395 | Public counterpart |
| F157____SW48__24h | penta | SW48; 24 h | 25,696 | 25,696 | 50–50 | ln(1 + E_24h) | dimensionless ln1p(author normalized expression) | 20,559 / 5,137 | Public counterpart |
| F018____stability_label | rabani | embryo; A−; mean log half-life | 79,759 | 79,759 | 110–110 | AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2) | natural-log half-life relative to 1 h | 79,759 / 0 | Public counterpart |
| F019____stability_label | rabani | oocyte; A−; mean log half-life | 66,430 | 66,430 | 110–110 | AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2) | natural-log half-life relative to 1 h | 66,430 / 0 | Public counterpart |
| RABANI_A_PLUS_EMBRYO [extra] | rabani | embryo; A+; mean log half-life | 89,044 | 89,044 | 110–110 | AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2) | natural-log half-life relative to 1 h | 89,044 / 0 | Public counterpart |
| RABANI_A_PLUS_OOCYTE [extra] | rabani | oocyte; A+; mean log half-life | 43,591 | 43,591 | 110–110 | AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2) | natural-log half-life relative to 1 h | 43,591 / 0 | Public counterpart |
| RABANI_MEDIAN_BETA_EMBRYO_AMINUS [extra] | rabani | embryo; A−; median beta | 79,759 | 79,759 | 110–110 | ln((ln(2) / median_files(beta_final_file)) / 1 h) | natural-log half-life relative to 1 h | 79,759 / 0 | Bundled layer |
| RABANI_MEDIAN_BETA_EMBRYO_APLUS [extra] | rabani | embryo; A+; median beta | 89,044 | 89,044 | 110–110 | ln((ln(2) / median_files(beta_final_file)) / 1 h) | natural-log half-life relative to 1 h | 89,044 / 0 | Bundled layer |
| RABANI_MEDIAN_BETA_OOCYTE_AMINUS [extra] | rabani | oocyte; A−; median beta | 66,430 | 66,430 | 110–110 | ln((ln(2) / median_files(beta_final_file)) / 1 h) | natural-log half-life relative to 1 h | 66,430 / 0 | Bundled layer |
| RABANI_MEDIAN_BETA_OOCYTE_APLUS [extra] | rabani | oocyte; A+; median beta | 43,591 | 43,591 | 110–110 | ln((ln(2) / median_files(beta_final_file)) / 1 h) | natural-log half-life relative to 1 h | 43,591 / 0 | Bundled layer |
| F021____log2FC_GM12878 | sabeti | GM12878; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F022____log2FC_HEK293FT | sabeti | HEK293FT; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F023____log2FC_HEPG2 | sabeti | HEPG2; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F024____log2FC_HMEC | sabeti | HMEC; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F025____log2FC_K562 | sabeti | K562; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F026____log2FC_SKNSH | sabeti | SKNSH; UNKNOWN | 30,058 | 30,058 | 16–101 | AM_same-context-and-cell(author own-allele log2 RNA/DNA activity) | log2 RNA/DNA reporter activity | 30,058 / 0 | Public counterpart |
| F136____rl | sample | HEK293T; designed library | 100,017 | 100,017 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 99,301 / 716 | Bundled layer |
| F139____rl | sample | HEK293T; unmodified eGFP | 308,882 | 308,882 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 308,882 / 0 | Bundled layer |
| F140____rl | sample | HEK293T; mCherry | 210,641 | 210,641 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 210,641 / 0 | Bundled layer |
| F141__controls__rl | sample | HEK293T; controls | 1,017 | 1,017 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 1,017 / 0 | Bundled layer |
| F141__human__rl | sample | HEK293T; human | 16,739 | 16,739 | 25–100 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 16,731 / 8 | Bundled layer |
| F141__no_uaugs__rl | sample | HEK293T; no_uaugs | 874 | 874 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 874 / 0 | Bundled layer |
| F141__random__rl | sample | HEK293T; random | 87,000 | 87,000 | 25–100 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 87,000 / 0 | Bundled layer |
| F141__with_uaugs__rl | sample | HEK293T; with_uaugs | 900 | 900 | 50–50 | AM_available_reps[AM_same-sequence-within-rep(author MRL)] | MRL: author mean ribosome-load scale | 900 / 0 | Bundled layer |
| F028____half_life_min | su | HEK293T; UNKNOWN | 2,280 | 2,280 | 121–143 | ln(author half_life_min / 1 min) | natural-log half-life relative to 1 min | 2,280 / 0 | Bundled layer |
| F029____half_life_min | su | SHSY5Y; UNKNOWN | 3,198 | 3,198 | 121–150 | ln(author half_life_min / 1 min) | natural-log half-life relative to 1 min | 3,198 / 0 | Public counterpart |
| F158____A-172 | tria | A-172; decay assay | 23,840 | 23,840 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,840 / 0 | Public counterpart |
| F158____A-427 | tria | A-427; decay assay | 20,311 | 20,311 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 20,311 / 0 | Public counterpart |
| F158____A498 | tria | A498; decay assay | 23,138 | 23,138 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,138 / 0 | Public counterpart |
| F158____A549 | tria | A549; decay assay | 24,400 | 24,400 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,400 / 0 | Public counterpart |
| F158____AsPC-1 | tria | AsPC-1; decay assay | 23,008 | 23,008 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,008 / 0 | Public counterpart |
| F158____BT-474 | tria | BT-474; decay assay | 22,480 | 22,480 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 22,480 / 0 | Public counterpart |
| F158____C-33A | tria | C-33A; decay assay | 21,197 | 21,197 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 21,197 / 0 | Public counterpart |
| F158____C32 | tria | C32; decay assay | 24,482 | 24,482 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,482 / 0 | Public counterpart |
| F158____H4 | tria | H4; decay assay | 23,103 | 23,103 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,103 / 0 | Public counterpart |
| F158____HOP62 | tria | HOP62; decay assay | 24,311 | 24,311 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,311 / 0 | Public counterpart |
| F158____HT-29 | tria | HT-29; decay assay | 21,666 | 21,666 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 21,666 / 0 | Public counterpart |
| F158____Hs_766T | tria | Hs_766T; decay assay | 23,221 | 23,221 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,221 / 0 | Public counterpart |
| F158____J82 | tria | J82; decay assay | 23,994 | 23,994 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,994 / 0 | Public counterpart |
| F158____KATO_III | tria | KATO_III; decay assay | 19,738 | 19,738 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 19,738 / 0 | Public counterpart |
| F158____LOX-IMVI | tria | LOX-IMVI; decay assay | 23,708 | 23,708 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,708 / 0 | Public counterpart |
| F158____LS_180 | tria | LS_180; decay assay | 22,960 | 22,960 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 22,960 / 0 | Public counterpart |
| F158____LoVo | tria | LoVo; decay assay | 23,280 | 23,280 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,280 / 0 | Public counterpart |
| F158____MIA_PaCa-2 | tria | MIA_PaCa-2; decay assay | 21,488 | 21,488 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 21,488 / 0 | Public counterpart |
| F158____NCI-H1792 | tria | NCI-H1792; decay assay | 23,476 | 23,476 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,476 / 0 | Public counterpart |
| F158____NCI-H2030 | tria | NCI-H2030; decay assay | 24,503 | 24,503 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,503 / 0 | Public counterpart |
| F158____NCI-H2122 | tria | NCI-H2122; decay assay | 23,221 | 23,221 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,221 / 0 | Public counterpart |
| F158____NCI-H23 | tria | NCI-H23; decay assay | 24,150 | 24,150 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,150 / 0 | Public counterpart |
| F158____NCI-H460 | tria | NCI-H460; decay assay | 24,737 | 24,737 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,737 / 0 | Public counterpart |
| F158____PANC-1 | tria | PANC-1; decay assay | 19,046 | 19,046 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 19,046 / 0 | Public counterpart |
| F158____RPMI-7951 | tria | RPMI-7951; decay assay | 19,740 | 19,740 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 19,740 / 0 | Public counterpart |
| F158____SW48 | tria | SW48; decay assay | 23,078 | 23,078 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,078 / 0 | Public counterpart |
| F158____SW480 | tria | SW480; decay assay | 23,177 | 23,177 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,177 / 0 | Public counterpart |
| F158____SW_1271 | tria | SW_1271; decay assay | 24,306 | 24,306 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,306 / 0 | Public counterpart |
| F158____SW_900 | tria | SW_900; decay assay | 23,552 | 23,552 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 23,552 / 0 | Public counterpart |
| F158____hTERT-HPNE | tria | hTERT-HPNE; decay assay | 24,199 | 24,199 | 240–240 | -ln(1 + k / (1 h^-1)) | dimensionless negative ln1p decay rate | 24,199 / 0 | Public counterpart |
| F017____stability_score_36h_vs_0h | virus197 | HEK293T (paper; verify exact screen condition); UNKNOWN | 4,655 | 4,655 | 224–230 | log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1)) | log2 CPM retention ratio; pseudocount 1 CPM | 4,655 / 0 | Bundled layer |
| F027____stability_score_36h_vs_0h | virus197 | HEK293T (paper; verify exact screen condition); UNKNOWN | 4,505 | 4,505 | 197–197 | log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1)) | log2 CPM retention ratio; pseudocount 1 CPM | 4,505 / 0 | Bundled layer |
| AKIRTAVA_NATIVE_MEAN_YFP | yeast_leaders | yeast; UNKNOWN | 11,027 | 11,027 | 6–184 | mean(Rep1YFP, Rep2YFP, Rep3YFP) | normalized YFP (relative units) | 11,027 / 0 | Bundled layer |
| F133____growth_rate | yeast_random | BY4741; UNKNOWN | 489,348 | 489,348 | 50–50 | author growth/enrichment score | author growth score (unchanged) | 489,348 / 0 | Public counterpart |

## QC and independent reproduction

Read the [independent QC and reproduction guide](docs/DATASET_QC_REPRODUCIBILITY.md)
for original-paper citations, source starting layers, current configs, formulas,
replicate policies, gates and limits. The 85-task release has 68 public-source
counterparts and 17 bundled-only starts. Supplementary Rabani adds 2 public-source
AM views and 4 bundled median-beta views.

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
results are separate. All 91 listed versions passed the prior exact crossfold
sequence check (0 failures). Protected membership, including Penta lockbox, remains
intact. Source/QC processing verification and training eligibility are separate;
no model training or automatic scientific admission has been performed. Sixteen
existing-task versions differ from historical cohort/labels and remain explicitly
versioned. Original registries and official historical splits are unchanged.

The prior implementation validation passed 79 tests. Catalog editing does not
constitute a new raw-data reconstruction. Data tables are distributed in the separate
data candidate; `data_bundle_relative_path` in the catalog resolves inside that
bundle, not inside this code repository. This README does not assert a hosted release
or a GitHub download URL before publication.

## Citation and licensing

Cite the original paper for every family used; DOI links are in the
[family methods and sources](docs/DATASET_QC_REPRODUCIBILITY.md). Original code is
covered by [LICENSE](LICENSE). Author data retain source-specific terms; code MIT
does not grant blanket redistribution rights over upstream datasets.
