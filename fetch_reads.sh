#!/bin/bash
# Download the forward reads of selected ENA runs into data/reads/.
# Only R1 is used: the pipeline treats reads independently, and a single
# end per fragment is enough evidence for presence/absence screening.
set -u
OUT=${OUT:-data/reads}
PROJECT=${PROJECT:-PRJNA1355199}
mkdir -p "$OUT"
REPORT="$OUT/.filereport.tsv"
if [ ! -s "$REPORT" ]; then
  curl -sS -m 120 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$PROJECT&result=read_run&fields=run_accession,read_count,fastq_ftp&limit=0" -o "$REPORT"
fi
for acc in "$@"; do
  dest="$OUT/$acc.fastq.gz"
  if [ -s "$dest" ]; then echo "have $acc"; continue; fi
  url=$(awk -F'\t' -v a="$acc" '$1==a {split($3,u,";"); print u[1]}' "$REPORT")
  if [ -z "$url" ]; then echo "no url for $acc" >&2; continue; fi
  echo "fetching $acc"
  curl -sS -m 1800 --retry 3 --retry-delay 5 "https://$url" -o "$dest.part" && mv "$dest.part" "$dest" || echo "FAILED $acc" >&2
done
ls -l "$OUT" | tail -n +2 | awk '{print $9, $5}'
