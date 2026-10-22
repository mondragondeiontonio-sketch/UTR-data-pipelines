#!/usr/bin/env bash
set -euo pipefail

########################################
# Hyperparameters / paths
########################################

THREADS=20

INPUT_DIR="work/01_renamed"
TRIMMED_DIR="work/02_trimmed"
REST_DIR="work/02_rest"
LOG_DIR="work/logs/cutadapt"
QC_DIR="work/02_qc"

SAMPLES=(
  "0h_1" "0h_2" "0h_3" "0h_4"
  "36h_1" "36h_2" "36h_3" "36h_4"
)

# Adapter settings from the author's workflow
R1_FIVE="ACTGGCCGCTTCACTG"
R2_FIVE="CGACGCTCTTCCGATCT"

R1_MIN_OVERLAP=16
R2_MIN_OVERLAP=17

# Read length assumptions from the secondary_screen workflow
READLEN=151

# Author-like minimum lengths
R1_MINLEN=$((READLEN - 16 - 3 - 1))   # 131
R2_MINLEN=$((READLEN - 17 - 12 - 1))  # 121

ERROR_RATE="0.2"

SUMMARY_TSV="${QC_DIR}/02_extract_rest_summary.tsv"
SUMMARY_PNG="${QC_DIR}/02_extract_rest_summary.png"

########################################
# Prepare directories
########################################

mkdir -p "${TRIMMED_DIR}" "${REST_DIR}" "${LOG_DIR}" "${QC_DIR}"

########################################
# Check dependencies
########################################

if ! command -v cutadapt >/dev/null 2>&1; then
  echo "[ERROR] cutadapt not found in PATH." >&2
  exit 1
fi

if ! command -v python >/dev/null 2>&1; then
  echo "[ERROR] python not found in PATH." >&2
  exit 1
fi

########################################
# Helper functions
########################################

count_fastq_reads() {
  local fq="$1"
  python - "$fq" <<'PY'
import gzip, sys
fq = sys.argv[1]
n = 0
with gzip.open(fq, "rt") as f:
    for i, _ in enumerate(f, 1):
        pass
print(i // 4 if 'i' in locals() else 0)
PY
}

count_text_lines() {
  local txt="$1"
  if [[ -f "$txt" ]]; then
    awk 'END{print NR+0}' "$txt"
  else
    echo 0
  fi
}

########################################
# Main
########################################

echo "========================================"
echo "02_extract_rest.sh"
echo "THREADS      : ${THREADS}"
echo "INPUT_DIR    : ${INPUT_DIR}"
echo "TRIMMED_DIR  : ${TRIMMED_DIR}"
echo "REST_DIR     : ${REST_DIR}"
echo "LOG_DIR      : ${LOG_DIR}"
echo "QC_DIR       : ${QC_DIR}"
echo "READLEN      : ${READLEN}"
echo "R1 adapter   : ${R1_FIVE}"
echo "R2 adapter   : ${R2_FIVE}"
echo "R1 minlen    : ${R1_MINLEN}"
echo "R2 minlen    : ${R2_MINLEN}"
echo "========================================"
echo

echo -e "sample\traw_pairs\ttrimmed_pairs\trest_lines\tretention_rate" > "${SUMMARY_TSV}"

TOTAL_SAMPLES=0

for SAMPLE in "${SAMPLES[@]}"; do
  IN_R1="${INPUT_DIR}/${SAMPLE}.r1.fastq.gz"
  IN_R2="${INPUT_DIR}/${SAMPLE}.r2.fastq.gz"

  OUT_R1="${TRIMMED_DIR}/${SAMPLE}.r1.fastq.gz"
  OUT_R2="${TRIMMED_DIR}/${SAMPLE}.r2.fastq.gz"
  OUT_REST="${REST_DIR}/${SAMPLE}.txt"

  REPORT="${LOG_DIR}/${SAMPLE}.cutadapt.log"

  echo "[INFO] Processing sample: ${SAMPLE}"
  echo "       Input R1 : ${IN_R1}"
  echo "       Input R2 : ${IN_R2}"
  echo "       Output R1: ${OUT_R1}"
  echo "       Output R2: ${OUT_R2}"
  echo "       Rest file: ${OUT_REST}"
  echo "       Log file : ${REPORT}"

  if [[ ! -f "${IN_R1}" ]]; then
    echo "[ERROR] Missing file: ${IN_R1}" >&2
    exit 1
  fi
  if [[ ! -f "${IN_R2}" ]]; then
    echo "[ERROR] Missing file: ${IN_R2}" >&2
    exit 1
  fi

  RAW_PAIRS=$(count_fastq_reads "${IN_R1}")

  rm -f "${OUT_R1}" "${OUT_R2}" "${OUT_REST}" "${REPORT}"

  # Following the author's workflow:
  # input order is R2 first, then R1
  # output -o -> trimmed R2
  # output -p -> trimmed R1
  cutadapt \
    -g "${R2_FIVE};min_overlap=${R2_MIN_OVERLAP}" \
    -G "${R1_FIVE};min_overlap=${R1_MIN_OVERLAP}" \
    --pair-filter=any \
    -e "${ERROR_RATE}" \
    --minimum-length "${R2_MINLEN}:${R1_MINLEN}" \
    --match-read-wildcards \
    --discard-untrimmed \
    --cores "${THREADS}" \
    --rest-file "${OUT_REST}" \
    -o "${OUT_R2}" \
    -p "${OUT_R1}" \
    "${IN_R2}" "${IN_R1}" \
    > "${REPORT}" 2>&1

  TRIMMED_PAIRS=$(count_fastq_reads "${OUT_R1}")
  REST_LINES=$(count_text_lines "${OUT_REST}")

  RETENTION_RATE=$(python - "${RAW_PAIRS}" "${TRIMMED_PAIRS}" <<'PY'
import sys
raw = int(sys.argv[1])
trimmed = int(sys.argv[2])
print(f"{(trimmed / raw * 100) if raw > 0 else 0:.2f}")
PY
)

  echo -e "${SAMPLE}\t${RAW_PAIRS}\t${TRIMMED_PAIRS}\t${REST_LINES}\t${RETENTION_RATE}" >> "${SUMMARY_TSV}"

  echo "[INFO] Finished sample: ${SAMPLE}"
  echo "       raw_pairs      : ${RAW_PAIRS}"
  echo "       trimmed_pairs  : ${TRIMMED_PAIRS}"
  echo "       rest_lines     : ${REST_LINES}"
  echo "       retention_rate : ${RETENTION_RATE}%"
  echo

  TOTAL_SAMPLES=$((TOTAL_SAMPLES + 1))
done

########################################
# Make summary plot
########################################

python - "${SUMMARY_TSV}" "${SUMMARY_PNG}" <<'PY'
import sys
import pandas as pd
import matplotlib.pyplot as plt

summary_tsv = sys.argv[1]
summary_png = sys.argv[2]

df = pd.read_csv(summary_tsv, sep="\t")

if df.empty:
    raise ValueError("Summary table is empty.")

# sort samples in a biologically intuitive order
desired_order = ["ivt", "0h_1", "0h_2", "0h_3", "0h_4", "36h_1", "36h_2", "36h_3", "36h_4"]
df["sample"] = pd.Categorical(df["sample"], categories=desired_order, ordered=True)
df = df.sort_values("sample")

samples = df["sample"].astype(str).tolist()
x = range(len(samples))
width = 0.38

fig = plt.figure(figsize=(14, 8))

# Panel 1: raw vs trimmed
ax1 = fig.add_axes([0.08, 0.55, 0.86, 0.36])
ax1.bar([i - width/2 for i in x], df["raw_pairs"], width=width, label="raw_pairs")
ax1.bar([i + width/2 for i in x], df["trimmed_pairs"], width=width, label="trimmed_pairs")
ax1.set_xticks(list(x))
ax1.set_xticklabels(samples, rotation=45, ha="right")
ax1.set_ylabel("Read pairs")
ax1.set_title("Raw vs trimmed read pairs")
ax1.legend()

# Panel 2: retention rate
ax2 = fig.add_axes([0.08, 0.12, 0.86, 0.28])
ax2.bar(list(x), df["retention_rate"])
ax2.set_xticks(list(x))
ax2.set_xticklabels(samples, rotation=45, ha="right")
ax2.set_ylabel("Retention rate (%)")
ax2.set_title("Cutadapt retention rate")

for i, v in enumerate(df["retention_rate"]):
    ax2.text(i, v, f"{v:.1f}", ha="center", va="bottom", fontsize=8)

fig.suptitle("Secondary screen cutadapt summary", fontsize=14)
fig.savefig(summary_png, dpi=300, bbox_inches="tight")
print(f"[INFO] Saved plot to: {summary_png}")
PY

########################################
# Final report
########################################

echo "========================================"
echo "[INFO] All samples finished successfully."
echo "[INFO] Total samples processed : ${TOTAL_SAMPLES}"
echo "[INFO] Summary table           : ${SUMMARY_TSV}"
echo "[INFO] Summary figure          : ${SUMMARY_PNG}"
echo "========================================"