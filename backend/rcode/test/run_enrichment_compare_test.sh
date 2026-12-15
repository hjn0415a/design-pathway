#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."

Rscript rcode/run_enrichment_compare.R \
  rcode/test/enrichment_compare_sources.csv \
  rcode/test/enrichment_compare_GO_output \
  org.Hs.eg.db \
  0.05 \
  10 \
  10 \
  8 \
  GO
