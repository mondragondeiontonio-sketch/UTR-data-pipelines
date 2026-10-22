#!/usr/bin/env bash
set -euo pipefail

########################################
# Hyperparameters / paths
########################################

THREADS=48
MAPQ=5

SAMPLES=(
#  "ivt"
  "0h_1" "0h_2" "0h_3" "0h_4"
  "36h_1" "36h_2" "36h_3" "36h_4"
)

INPUT_DIR="work/03_umi_fastq"
REF_TSV="reference/library_reference.tsv"
REF_FA="reference/library_reference.fa"
INDEX_DIR="reference/bowtie2_index"
INDEX_PREFIX="${INDEX_DIR}/library_reference"

ALIGN_DIR="work/04_alignments"
BED_DIR="work/04_beds"
COUNT_DIR="work/04_counts_raw"
QC_DIR="work/04_qc"
LOG_DIR="work/logs/05_align"

SUMMARY_TSV="${QC_DIR}/05_align_summary.tsv"

########################################
# Prepare directories
########################################

mkdir -p "${INDEX_DIR}" "${ALIGN_DIR}" "${BED_DIR}" "${COUNT_DIR}" "${QC_DIR}" "${LOG_DIR}"

########################################
# Check dependencies
########################################

for cmd in python bowtie2 bowtie2-build samtools bedtools gzip; do
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "[ERROR] Missing dependency: ${cmd}" >&2
    exit 1
  fi
done

########################################
# Build reference FASTA from TSV if needed
########################################

if [[ ! -f "${REF_FA}" ]]; then
  echo "[INFO] Building reference FASTA from ${REF_TSV}"
  python - "${REF_TSV}" "${REF_FA}" <<'PY'
import sys
import pandas as pd

tsv = sys.argv[1]
out_fa = sys.argv[2]

df = pd.read_csv(tsv, sep="\t")

id_candidates = [
    "unique_variant_id",
    "variant_id",
    "id",
    "name",
    "tile_id",
]

seq_candidates = [
    "insert_seq",
    "3UTR_seq",
    "utr3_seq",
    "Sequence",
    "sequence",
    "seq",
    "3utr_seq",
    "full_oligo_seq",
]

id_col = next((c for c in id_candidates if c in df.columns), None)
seq_col = next((c for c in seq_candidates if c in df.columns), None)

if id_col is None or seq_col is None:
    raise ValueError(
        f"Cannot find required columns in {tsv}. "
        f"Detected columns: {list(df.columns)}"
    )

def clean_seq(x):
    x = str(x).strip().upper()
    x = x.replace("U", "T")
    return x

n_total = 0
n_written = 0
seen = set()

with open(out_fa, "w", encoding="utf-8") as out:
    for _, row in df.iterrows():
        n_total += 1

        vid = str(row[id_col]).strip()
        seq = clean_seq(row[seq_col])

        if not vid or vid.lower() == "nan":
            continue
        if not seq or seq.lower() == "nan":
            continue
        if seq == "":
            continue

        if any(base not in set("ACGTN") for base in seq):
            continue

        if vid in seen:
            continue
        seen.add(vid)

        out.write(f">{vid}\n{seq}\n")
        n_written += 1

print(f"[INFO] FASTA written: {out_fa}")
print(f"[INFO] id_col={id_col}, seq_col={seq_col}")
print(f"[INFO] total_rows={n_total}, written_records={n_written}")
PY
fi

########################################
# Build bowtie2 index if needed
########################################

if [[ ! -f "${INDEX_PREFIX}.1.bt2" ]]; then
  echo "[INFO] Building bowtie2 index"
  bowtie2-build "${REF_FA}" "${INDEX_PREFIX}" --threads "${THREADS}"
fi

########################################
# Summary header
########################################

echo -e "sample\traw_alignments\tconcordant_records\tfiltered_records\tbedpe_pairs\tcounted_variants" > "${SUMMARY_TSV}"

########################################
# Main loop
########################################

for SAMPLE in "${SAMPLES[@]}"; do
  IN_R1="${INPUT_DIR}/${SAMPLE}.r1.fastq.gz"
  IN_R2="${INPUT_DIR}/${SAMPLE}.r2.fastq.gz"

  RAW_BAM="${ALIGN_DIR}/${SAMPLE}.bam"
  CONC_BAM="${ALIGN_DIR}/${SAMPLE}.concordant.namesort.bam"
  FILT_BAM="${ALIGN_DIR}/${SAMPLE}.filtered.namesort.bam"
  BEDPE_GZ="${BED_DIR}/${SAMPLE}.filtered.bedpe.gz"
  COUNT_TXT="${COUNT_DIR}/${SAMPLE}.txt"

  ALIGN_LOG="${LOG_DIR}/${SAMPLE}.bowtie2.log"

  echo "[INFO] Processing sample: ${SAMPLE}"

  if [[ ! -f "${IN_R1}" || ! -f "${IN_R2}" ]]; then
    echo "[ERROR] Missing input FASTQ for ${SAMPLE}" >&2
    exit 1
  fi

  rm -f "${RAW_BAM}" "${CONC_BAM}" "${FILT_BAM}" "${BEDPE_GZ}" "${COUNT_TXT}" "${ALIGN_LOG}"

  bowtie2 \
    -p "${THREADS}" \
    -x "${INDEX_PREFIX}" \
    --very-sensitive \
    -1 "${IN_R1}" \
    -2 "${IN_R2}" \
    2> "${ALIGN_LOG}" | \
  samtools view -@ "${THREADS}" -b - > "${RAW_BAM}"

  samtools view -@ "${THREADS}" -h -f 2 "${RAW_BAM}" | \
  samtools sort -@ "${THREADS}" -n -o "${CONC_BAM}" -

  samtools view -@ "${THREADS}" -b -q "${MAPQ}" "${CONC_BAM}" > "${FILT_BAM}"

  bedtools bamtobed -bedpe -ed -i "${FILT_BAM}" | gzip -c > "${BEDPE_GZ}"

  gzip -dc "${BEDPE_GZ}" | \
  cut -f1 | \
  sort | \
  uniq -c | \
  sed 's/^ *//' | \
  awk -F' ' '{print $2 "\t" $1}' > "${COUNT_TXT}"

  RAW_ALIGNMENTS=$(samtools view -@ "${THREADS}" -c "${RAW_BAM}")
  CONC_ALIGNMENTS=$(samtools view -@ "${THREADS}" -c "${CONC_BAM}")
  FILT_ALIGNMENTS=$(samtools view -@ "${THREADS}" -c "${FILT_BAM}")
  BEDPE_LINES=$(gzip -dc "${BEDPE_GZ}" | awk 'END{print NR+0}')
  COUNT_VARIANTS=$(awk 'END{print NR+0}' "${COUNT_TXT}")

  echo -e "${SAMPLE}\t${RAW_ALIGNMENTS}\t${CONC_ALIGNMENTS}\t${FILT_ALIGNMENTS}\t${BEDPE_LINES}\t${COUNT_VARIANTS}" >> "${SUMMARY_TSV}"

  echo "[INFO] Finished sample: ${SAMPLE}"
  echo "       raw_alignments   : ${RAW_ALIGNMENTS}"
  echo "       concordant_recs  : ${CONC_ALIGNMENTS}"
  echo "       filtered_recs    : ${FILT_ALIGNMENTS}"
  echo "       bedpe_pairs      : ${BEDPE_LINES}"
  echo "       counted_variants : ${COUNT_VARIANTS}"
  echo
done

echo "========================================"
echo "[INFO] All samples finished successfully."
echo "[INFO] Summary TSV: ${SUMMARY_TSV}"
echo "========================================"