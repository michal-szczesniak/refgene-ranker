# Example data (simulated)

Nothing in this folder is measured data. `make_example_data.py` draws counts
for 600 synthetic genes in 16 samples (4 controls and three treatments × 4)
and writes

* `example_counts.tsv` – raw counts with gene names and lengths
* `example_tpm.tsv` – TPM computed from those counts
* `example_samples.tsv` – sample sheet (`group`: control / treated; `condition`: the four conditions)
* `example_exclude_ids.txt` – six simulated multi-copy genes with identical counts
* `de/*.tsv` – three "treatment vs control" tables in DESeq2-like layout (Welch t-test on log₂ CPM with Benjamini-Hochberg adjustment, **not** DESeq2 output)

The same dataset is embedded in `docs/index.html` as the example the browser
tool opens with.
