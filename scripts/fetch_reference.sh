#!/usr/bin/env bash
# Fetch the pESBL-EA11 reference plasmid (GenBank: NC_018659, 88,544 bp) from NCBI
# into data/NC_018659.fasta. Requires curl and network access to eutils.ncbi.nlm.nih.gov.
set -euo pipefail

ACCESSION="NC_018659.1"
OUT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data"
OUT="${OUT_DIR}/NC_018659.fasta"
EXPECTED_LEN=88544

mkdir -p "${OUT_DIR}"

curl -fsS \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${ACCESSION}&rettype=fasta&retmode=text" \
  -o "${OUT}"

LEN=$(grep -v '^>' "${OUT}" | tr -d '\n' | wc -c | tr -d ' ')
if [ "${LEN}" -ne "${EXPECTED_LEN}" ]; then
  echo "ERROR: ${OUT} is ${LEN} bp, expected ${EXPECTED_LEN} bp." >&2
  echo "All feature coordinates in src/map_and_verify_oriT.py assume ${ACCESSION}." >&2
  exit 1
fi

echo "Wrote ${OUT} (${LEN} bp)."
