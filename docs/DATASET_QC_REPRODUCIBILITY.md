# Sources, QC and reproducibility

This document describes the current release candidate, not historical admission.
Technical replay PASS is scoped to the stated input layer. Public processed tables
are not raw FASTQ. Bundled annotation replay does not establish independent public
sequence reconstruction. No training, official split replacement or admission promotion
is performed.

## Endpoint conventions

`AM` means an equal-weight arithmetic mean over valid observations at the specified
level. Natural log is `ln`; base-2 log is `log2`. MRL is the source polysome-fraction
weighted mean ribosome load. Reporter expression, RNA/DNA activity, retention indices
and growth enrichment must not be relabeled as directly measured TE or half-life.

## yeast_random

**Study:** Cuperus 2017; [original paper](https://doi.org/10.1101/gr.224964.117).

**System:** 5′UTR; S. cerevisiae (host); random inserts. Conditions: BY4741.

**Measurement and label:** `author growth/enrichment score`. Unit: author growth score (unchanged). Higher = greater growth/enrichment; translation proxy, not direct TE.

**QC and aggregation:** Author processed growth → valid ACGT, finite values, length≤50; conflicting duplicate endpoints withheld.

**Starting source:** GSM2793752.

**Current runnable route:** [current/yeast_random/run.sh](../current/yeast_random/run.sh).

Pinned public assets: [source manifest](../experiments/yeast_random/source_manifest.json).

This is a growth-selection **proxy endpoint**, not directly measured mean ribosome load. The reporter sequence-context classification and endpoint proxy designation are separate concepts.

## yeast_leaders

**Study:** Akirtava 2025; [original paper](https://doi.org/10.1093/nar/gkaf165).

**System:** 5′UTR; S. cerevisiae. Conditions: yeast.

**Measurement and label:** `mean(Rep1YFP, Rep2YFP, Rep3YFP)`. Unit: normalized YFP (relative units). Higher = greater normalized reporter fluorescence.

**QC and aggregation:** Use supplied native mean-YFP annotation; finite labels, canonical sequences, exact-duplicate mean. No RankGauss target.

**Starting source:** Bundled annotated sequence–YFP table.

**Current runnable route:** [current/yeast_leaders/run.sh](../current/yeast_leaders/run.sh).

Current settings: [entrypoint](../current/yeast_leaders/run.sh) and [extension configs](../extensions/).

## geisberg

**Study:** Geisberg 2014; [original paper](https://doi.org/10.1016/j.cell.2013.12.026).

**System:** 3′UTR; S. cerevisiae. Conditions: yeast endogenous transcripts.

**Measurement and label:** `supplied native isoform half-life`. Unit: h (researcher-approved annotation convention). Higher = longer transcript half-life.

**QC and aggregation:** Use supplied annotated 21,244-sequence layer. Preserve numeric values; unit recorded as hours per researcher ruling, without a ×60 or ÷60 conversion. Public GEO sequence/decimal reconstruction remains unresolved.

**Starting source:** GSE52286; bundled sequence annotation.

**Current runnable route:** [current/geisberg/run.sh](../current/geisberg/run.sh).

Current settings: [entrypoint](../current/geisberg/run.sh) and [extension configs](../extensions/).

This is an endogenous-transcript **proxy**: the isolated UTR does not establish a fixed-CDS causal experiment. Hours are the researcher-approved release convention, not an independently recovered original-GEO unit conversion.

## david

**Study:** Siegel 2022 (David); [original paper](https://doi.org/10.1093/g3journal/jkab404).

**System:** 3′UTR; H. sapiens (host); human/designed inserts. Conditions: Beas2B, Jurkat.

**Measurement and label:** `q4 / (q4 + q0); qt = RNAt / (RNAt + DNAt)`. Unit: dimensionless retention index [0,1]. Higher = greater relative RNA retention at 4 h.

**QC and aggregation:** Author-QC ratios_T4T0 retained; finite [0,1], valid DNA; same-cell exact-sequence endpoint mean. No GC residualization.

**Starting source:** david-a-siegel/AU-Rich-Elements.

**Current runnable route:** [current/david/run.sh](../current/david/run.sh).

Pinned public assets: [source manifest](../experiments/david/source_manifest.json).

## rabani

**Study:** Rabani 2017; [original paper](https://doi.org/10.1016/j.molcel.2017.11.014).

**System:** 3′UTR; D. rerio (host); endogenous/designed inserts. Conditions: embryo, oocyte.

**Measurement and label:** `AM[ln((ln(2)/beta_r) / 1 h)]; beta_r = -slope_r × ln(2)`. Unit: natural-log half-life relative to 1 h. Higher = longer half-life / slower decay.

**QC and aggregation:** Published normalized time courses → inherited early/piecewise decay fits → positive-rate fit QC → equal available-replicate mean of ln half-life. A− and A+ remain separate.

**Starting source:** GSE106677.

**Current runnable route:** [current/rabani/run.sh](../current/rabani/run.sh).

Pinned public assets: [source manifest](../experiments/rabani/source_manifest.json).

Eight task versions are listed: two original A− AM views, two supplementary A+ AM views, and four separate median-beta views. Median-beta is applied before the half-life transform and differs from averaging log half-lives. The [median route](../current/rabani_median/run.sh) verifies supplied beta/half-life/log relationships; it does not replace the AM views.

## su

**Study:** Su 2025; [original paper](https://doi.org/10.7554/eLife.97682).

**System:** 3′UTR; H. sapiens (host); human/designed inserts. Conditions: HEK293T, SHSY5Y.

**Measurement and label:** `ln(author half_life_min / 1 min)`. Unit: natural-log half-life relative to 1 min. Higher = longer half-life.

**QC and aggregation:** Use approved native annotations; verify ln against half_life_min_author; no local OLS substitute. Public SH-SY5Y counterpart additionally verifies mean 3-replicate count≥100.

**Starting source:** GSE217518; approved author annotations.

**Current runnable route:** [current/su/run.sh](../current/su/run.sh).

Current bundled-input hashes and column mappings: [integration profiles](../integrations/profiles.json).

Both current tasks start from bundled approved annotation. F029 additionally has a verified [public counterpart](../experiments/su/README.md); F028 does not have equivalent public source closure.

## castillo

**Study:** Castillo-Hair 2024; [original paper](https://doi.org/10.1038/s41467-024-49508-2).

**System:** 5′UTR; H. sapiens (host); synthetic/designed inserts. Conditions: HEK293T, HepG2, T_cell.

**Measurement and label:** `AM_available_reps(MRL_r); MRL_r = sum_j(p_rj × w_rj)`. Unit: MRL: released polysome-fraction weighted ribosome-load scale. Higher = greater reporter ribosome load; translation output proxy.

**QC and aggregation:** Use author processed fraction/MRL tables. N25 admission: at least one replicate total≥100, then equal available valid positive-depth replicate MRL mean; N50 total≥100. HepG2 total≥100. T-cell Rep1 only; no Rep2 pooling.

**Starting source:** GSE232927.

**Current runnable route:** [current/castillo/run.sh](../current/castillo/run.sh).

Current settings: [entrypoint](../current/castillo/run.sh) and [extension configs](../extensions/).

## sample

**Study:** Sample 2019; [original paper](https://doi.org/10.1038/s41587-019-0164-5).

**System:** 5′UTR; H. sapiens (host); synthetic/human inserts. Conditions: HEK293T.

**Measurement and label:** `AM_available_reps[AM_same-sequence-within-rep(author MRL)]`. Unit: MRL: author mean ribosome-load scale. Higher = greater reporter ribosome load.

**QC and aggregation:** Use supplied audited RL measurements. Unmodified eGFP and mCherry: first 50 nt, depth≥100. Designed/varying-length: finite valid measurements and supplied positive-depth checks, no invented depth≥100 gate. Library categories stay separate; no old read-weighted mean.

**Starting source:** GSE114002; bundled audited measurement layer.

**Current runnable route:** [current/sample/run.sh](../current/sample/run.sh).

Current bundled-input hashes and column mappings: [integration profiles](../integrations/profiles.json).


### Merged varying-length library — 2026-10-19

The former controls/human/no_uaugs/random/with_uaugs tasks are now one
`F141__varying_length_25to100__rl` task: **106,530 retained unique sequences**.
`subset` remains a row-level annotation, not five independent benchmark tasks.
Counts: controls 1,017; human 16,739; no_uaugs 874; random 87,000;
with_uaugs 900. Label values are unchanged native MRL; no z-score/rank.

Random 10-fold IID is stratified by these five subsets by reusing each subset's
already verified Random IID manifest. Every subset differs by at most one CV
sample per fold. Eight human sequences retain their historical protected role;
N_CV=106,522 and N_protected=8. Overall fold counts are
10,653 / 10,652 / 10,652 / 10,652 / 10,652 / 10,653 / 10,653 / 10,651 /
10,652 / 10,652. Labels, performance and test results are not inputs to allocation.
All inherited IID fold assignments are unchanged; Group manifests are historical
separate protocols. The [merged implementation](../integrations/sample_varying_merged/run.py)
checks source SHA, cohort closure, subset uniqueness, all fold roles and label values.

Sample now has four full-library tasks. The current release has 81 original-task
handles plus 6 Rabani views (87 versions); prior 85/91 indexes are historical.

## danio

**Study:** Reimão-Pinto / DaniO5P; [original paper](https://doi.org/10.1016/j.devcel.2024.12.038).

**System:** 5′UTR; D. rerio. Conditions: embryo.

**Measurement and label:** `log2(author MRL at task hpf)`. Unit: log2(MRL / native MRL unit). Higher = greater ribosome load at the specified developmental time.

**QC and aggregation:** Use author annotation at 2, 4, 6, 10 hpf; verify log2(MRL) numerically; finite labels and canonical sequences. Historical z_log2 IDs do not mean current z-scored targets.

**Starting source:** Bundled Zb_5UTR_MPRA_Annadata.tsv.

**Current runnable route:** [current/danio/run.sh](../current/danio/run.sh).

Current bundled-input hashes and column mappings: [integration profiles](../integrations/profiles.json).

## maputr

**Study:** Fu 2024 / MapUTR; [original paper](https://doi.org/10.1038/s41467-024-46795-7).

**System:** 3′UTR; H. sapiens-derived alleles. Conditions: HEK293, HeLa.

**Measurement and label:** `AM_distinct-pools[mean_r=1..3 ln(RNA_own,r / DNA_own,r)]`. Unit: natural-log RNA/DNA reporter activity. Higher = greater reporter RNA abundance relative to plasmid DNA; not half-life.

**QC and aggregation:** Public allele oligos + UMI tables; expand merged FASTA keys, preserve multiallelic keys; paired SNV/complete counts/all-positive PASS3 gate. Collapse aliases of identical physical (sequence, subpool) measurements before equal-pool AM. Six single-sequence tasks, not REF/ALT effect prediction.

**Starting source:** GSE232571 / GSE232572; gxiaolab/MapUTR.

**Current runnable route:** [current/maputr/run.sh](../current/maputr/run.sh).

Current source reconstruction: [integration directory](../integrations/maputr/).

The 81,746 allele rows represent 40,873 pairs before alias removal. Repeated WT aliases do not create independent measurements: all six RNA/DNA counts must agree within a physical (sequence, subpool) group. 4,497 aliases are removed; final labels average distinct pool measurements. HeLa gnomAD uses author-mapped HEK293 plasmid DNA for the same subpool, as documented in the integration protocol.

## sabeti

**Study:** Griesemer 2021 / Sabeti; [original paper](https://doi.org/10.1016/j.cell.2021.08.025).

**System:** 3′UTR; H. sapiens-derived alleles. Conditions: GM12878, HEK293FT, HEPG2, HMEC, K562, SKNSH.

**Measurement and label:** `AM_same-context-and-cell(author own-allele log2 RNA/DNA activity)`. Unit: log2 RNA/DNA reporter activity. Higher = greater reporter RNA abundance relative to DNA; not measured half-life.

**QC and aggregation:** Public FASTA + official activity workbook; adapter-anchored variable insert extraction (16–101 nt), pair/source validation; exact-sequence own-allele endpoint AM within identical reporter context. No Skew, ALT−REF target or z-score.

**Starting source:** jxmavs/MPRAu; official supplementary activity workbook.

**Current runnable route:** [current/sabeti/run.sh](../current/sabeti/run.sh).

Current source reconstruction: [integration directory](../integrations/sabeti/).

## virus197

**Study:** Virus197; [original paper](https://doi.org/10.1038/s41587-025-02891-7).

**System:** 3′UTR; Viral inserts; human assay host. Conditions: HEK293T (paper; verify exact screen condition).

**Measurement and label:** `log2((mean4 CPM_36h + 1) / (mean4 CPM_0h + 1))`. Unit: log2 CPM retention ratio; pseudocount 1 CPM. Higher = greater 36 h RNA retention relative to 0 h.

**QC and aggregation:** Secondary: approved DESeq2 baseMean>10 table, 4,508 observations → 4,505 sequences; retain fixed full-mother-library CPM denominators, no subset renormalization. Mutation: supplied UMI matrix → native 36/0 score, 4,655 sequences. Exact duplicate endpoint AM; no read-level/DESeq2 rerun claimed.

**Starting source:** Bundled secondary QC table / mutation UMI matrix.

**Current runnable route:** [current/virus197/run.sh](../current/virus197/run.sh).

Current bundled-input hashes and column mappings: [integration profiles](../integrations/profiles.json).

Sequence origin is viral; the assay host field is not a virus species assignment. Host and RNA-modification provenance remain qualified where unresolved; technical packaging does not lift scientific HOLD. The secondary 4,508 input rows must not be called 4,508 unique sequences.

## penta

**Study:** Therna / ARC Penta; [original paper](https://doi.org/10.64898/2026.09.13.751267).

**System:** 5′UTR; H. sapiens (cell-line host); designed library. Conditions: BT-474, HCT15, HEC-1-A, HT-29, KATO_III, LS_180, LoVo, NCI-H1573, NCI-H2030, NCI-H2122, NCI-H23, NCI-H460, PANC-1, SW1417, SW48, SW480.

**Measurement and label:** `ln(1 + E_24h)`. Unit: dimensionless ln1p(author normalized expression). Higher = greater normalized reporter expression at 24 h; not isolated TE.

**QC and aggregation:** Author normalized pooled counts; DNA_T0≥600, canonical unique 50 nt, E24>0. Preserve selected 16 cells, zero-removed 24 h label and protected lockbox; no admission/threshold retuning.

**Starting source:** therna/Penta-47x27K.

**Current runnable route:** [current/penta/run.sh](../current/penta/run.sh).

Pinned public input files, checksums and current QC settings: [current config](../extensions/penta_public.json).

## tria

**Study:** Therna / ARC Tria; [original paper](https://doi.org/10.64898/2026.09.13.751267).

**System:** 3′UTR; H. sapiens (cell-line host); designed library. Conditions: A-172, A-427, A498, A549, AsPC-1, BT-474, C-33A, C32, H4, HOP62, HT-29, Hs_766T, J82, KATO_III, LOX-IMVI, LS_180, LoVo, MIA_PaCa-2, NCI-H1792, NCI-H2030, NCI-H2122, NCI-H23, NCI-H460, PANC-1, RPMI-7951, SW48, SW480, SW_1271, SW_900, hTERT-HPNE.

**Measurement and label:** `-ln(1 + k / (1 h^-1))`. Unit: dimensionless negative ln1p decay rate. Higher (closer to 0) = slower decay / greater stability.

**QC and aggregation:** Author official rates plus dPCR time courses; structural PASS, finite official k>0, at least 4 positive timepoints including 0 h or 2 h; positive-count ln-OLS decay lower 95% CI>0. Preserve selected 30 cells and existing label version; no refitting the official label.

**Starting source:** therna/Tria-47x28K.

**Current runnable route:** [current/tria/run.sh](../current/tria/run.sh).

Pinned public input files, checksums and current QC settings: [current config](../extensions/tria_public.json).

## Reproduction levels and counts

| Scope | Public-source counterpart | Bundled-only layer | Total versions |
|---|---:|---:|---:|
| Existing task handles | 68 | 13 | 81 |
| Supplementary Rabani views | 2 | 4 | 6 |
| All listed versions | 70 | 17 | 87 |

The 68 count (out of 81 current task handles) includes Su F029, whose current convenience route uses bundled annotation
but whose independent public-source counterpart was verified. It does not mean that
every current/ command downloads all inputs. None of these counts is a claim of raw
read-to-benchmark reconstruction for all datasets.

## Split and verification

The main protocol is Random 10-fold IID by canonical exact sequence identity.
Repeated measurements of the same sequence are consolidated before allocation.
Mutants sharing a backbone may appear in different folds. OOD group manifests are
separate protocols and are not interchangeable with IID. Existing conforming folds
are reused only after sequence/cohort closure; repaired/new cohorts have independently
versioned folds. Protected rows have no CV fold and must remain outside training and
CV. N_CV + N_protected = N_samples. Penta lockbox membership is preserved.

The catalog reports 0 crossfold exact-duplicate failures in all 87 versions. This
does not imply biological independence between related sequences or between task
versions. Do not pool Rabani alternative aggregations as independent experiments.

## Run independently

Install core and source-integration dependencies in separate environments, using
[requirements.lock](../requirements.lock) and
[source requirements](../integrations/requirements-public-source.lock).

```bash
export PYTHON_CORE_BIN=/path/to/core/environment/bin/python
export PYTHON_SOURCE_BIN=/path/to/source/environment/bin/python
bash current/maputr/run.sh /path/to/new/maputr_output
bash current/rabani/run.sh /path/to/new/rabani_output
bash current/rabani_median/run.sh /path/to/new/rabani_median_output
```

Use a fresh output directory. Each current route selects the validated source/QC
implementation and emits sequence/label data, IID manifests and verification outputs.
Per-family historical experiments/ READMEs may contain prior blocked statuses; they
are retained as historical evidence, not current family status.

## Data terms and scientific status

Original repository code is covered by [LICENSE](../LICENSE). Author datasets retain
their source-specific terms. Public accessibility and author QC do not by themselves
grant blanket redistribution rights. Technical replay, scientific admission, active
benchmark status and publication authorization are separate fields. Corrected cohorts
remain distinct versions; no historic registry or official split is overwritten.
