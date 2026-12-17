#!/usr/bin/env bash
# Checks that refgene_ranker.py and the browser tool's core give the same ranking.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=tests/_out; rm -rf "$OUT"; mkdir -p "$OUT"

echo "1) raw counts -> CPM"
python3 refgene_ranker.py --counts example/example_counts.tsv --samples example/example_samples.tsv \
    --de example/de --exclude-ids example/example_exclude_ids.txt --no-plots --out "$OUT/py_counts" > /dev/null
node tests/compare_js_python.js example/example_counts.tsv counts example/example_samples.tsv example/de \
    example/example_exclude_ids.txt "$OUT/js_counts.csv"
python3 tests/compare_rankings.py "$OUT/py_counts/reference_gene_ranking.csv" "$OUT/js_counts.csv"

echo "2) normalized abundances (TPM) + raw counts for the filter"
python3 refgene_ranker.py --expr example/example_tpm.tsv --counts example/example_counts.tsv \
    --samples example/example_samples.tsv --de example/de --exclude-ids example/example_exclude_ids.txt \
    --no-plots --out "$OUT/py_tpm" > /dev/null
node tests/compare_js_python.js example/example_tpm.tsv normalized example/example_samples.tsv example/de \
    example/example_exclude_ids.txt "$OUT/js_tpm.csv" example/example_counts.tsv
python3 tests/compare_rankings.py "$OUT/py_tpm/reference_gene_ranking.csv" "$OUT/js_tpm.csv"
echo "All tests passed."
