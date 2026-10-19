#!/usr/bin/env bash
# Re-fetch the public sources used by build_sabeti_official_datasets.py.
#
# Run from the project root:
#   bash scripts/fetch_sabeti_public_sources.sh
#
# Downloaded code repositories are data, not trusted code. Do not execute
# them. This script only clones/reads files and verifies checksums.
set -euo pipefail

ROOT="${SABETI_WORKSPACE:?Set an independent SABETI_WORKSPACE}"
SABETI="$ROOT/data/Sabeti"
CLOSURE="$SABETI/source_closure"
mkdir -p "$CLOSURE"

fetch() {
  local url="$1" out="$2"
  echo "[fetch] $out"
  curl -sSL --fail --retry 3 --max-time 300 \
    -A "Mozilla/5.0 (X11; Linux x86_64)" \
    "$url" -o "$out"
}

# 1. bioRxiv supplementary tables (official measurements, raw counts, tiling).
BASE="https://www.biorxiv.org/content/biorxiv/early/2021/01/13/2021.01.13.424697"
fetch "$BASE/DC2/embed/media-2.xlsx?download=true" "$CLOSURE/media-2.xlsx"
fetch "$BASE/DC3/embed/media-3.xlsx?download=true" "$CLOSURE/media-3.xlsx"
fetch "$BASE/DC4/embed/media-4.xlsx?download=true" "$CLOSURE/media-4.xlsx"
fetch "$BASE/DC5/embed/media-5.xlsx?download=true" "$CLOSURE/media-5.xlsx"
fetch "$BASE/DC6/embed/media-6.xlsx?download=true" "$CLOSURE/media-6.xlsx"

# 2. Official oligo sequences / array assignment.
if [ ! -d "$CLOSURE/MPRAu_repo/.git" ]; then
  git clone --depth 1 https://github.com/jxmavs/MPRAu.git "$CLOSURE/MPRAu_repo"
fi

# 3. Optional cross-reference repository used to check the published tables.
if [ ! -d "$CLOSURE/vilov_repo/.git" ]; then
  git clone --depth 1 https://github.com/sergeyvilov/investigating-foundation-models-3utr.git "$CLOSURE/vilov_repo"
fi

# 4. GenBank references for the reporter backbone and EGFP ORF.
fetch "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=FJ376737&rettype=gb&retmode=text" "$CLOSURE/FJ376737.gb"
fetch "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=U55763&rettype=gb&retmode=text" "$CLOSURE/U55763.gb"

# 5. Addgene vector page (full sequence requires login).
fetch "https://www.addgene.org/176640/" "$CLOSURE/addgene_176640_page.html"

# 6. ENCODE FASTAs (cross-check only; not used for final sequences).
if [ "${FETCH_ENCODE:-0}" = "1" ]; then
  fetch "https://www.encodeproject.org/files/ENCFF090JTW/@@download/ENCFF090JTW.fasta.gz" "$CLOSURE/ENCFF090JTW.fasta.gz"
  fetch "https://www.encodeproject.org/files/ENCFF770UJN/@@download/ENCFF770UJN.fasta.gz" "$CLOSURE/ENCFF770UJN.fasta.gz"
fi

echo
echo "[verify] downloaded source checksums"
( cd "$ROOT" && md5sum -c <<'EOF'
039c2229a72c1314c2a3e7e1b2242562  data/Sabeti/source_closure/media-2.xlsx
1b54f9e4f1c765fa3f3095b8bbb1bd16  data/Sabeti/source_closure/MPRAu_repo/data/GWASrewritepos_CMS_alignment_file.fasta
EOF
)

echo
echo "[note] run the builder to regenerate the benchmark:"
echo "  python3 -I scripts/build_sabeti_official_datasets.py"

echo
echo "done. Note: the PMC author-manuscript supplement (NIHMS1739899-supplement-8.xlsx)"
echo "is behind a reCAPTCHA and is not used; the bioRxiv media-2.xlsx is the"
echo "official accessible Supplementary Table 1."
