# Published analysis

Files used for the transcriptome-wide stability ranking in the publication.

| File | Content |
|---|---|
| `select_reference_genes_v4.py` | The analysis script. It reads per-sample RSEM output, DESeq2 result tables and a GTF file; the sample annotation is embedded in the script. |
| `samples_all_89.tsv` | Sample annotation extracted from the script (all sequenced samples). |
| `samples_discovery_43.tsv` | The 43 samples of the discovery ranking (7 untreated controls, 36 treated). |
| `samples_condition_matched_22.tsv` | The 22 samples of the condition-matched ranking (controls and fully treated samples). |
| `exclude_ids.txt` | Ten insertion-sequence-associated loci removed before filtering. |
| `reference_gene_candidates_short.csv` | The published ranking: 1,916 genes, output of the original script (`--duration short --alpha 3 --beta 5`). |
| `Figura_1B.R` | R script (ggplot2, ggrepel) for Figure 1B. Run it from this folder; it reads `reference_gene_candidates_short.csv` and writes `Figure1B_rank_landscape.pdf`. |
| `data/` | Processed expression tables, sample sheet and the 12 DESeq2 tables for the 43 discovery samples, with step-by-step loading instructions in [`data/README.md`](data/README.md). |

## Original script

```bash
python paper/select_reference_genes_v4.py /path/to/rsem \
    --gtf Escherichia_coli_str_k_12_substr_mg1655_gca_000005845.ASM584v2.57.gtf \
    --deseq2-dir /path/to/DESeq2 \
    --duration short --alpha 3 --beta 5 \
    --output-dir results_paper/
```

`--duration short` selects the 43 discovery samples and the 12 matching DESeq2
contrasts (files with `_short_` in their name).

## Same analysis with the general tool

```bash
python scripts/rsem_to_matrix.py /path/to/rsem --out paper_data \
    --samples paper/samples_discovery_43.tsv --gtf annotation.gtf

python refgene_ranker.py \
    --expr paper_data_tpm.tsv --counts paper_data_expected_count.tsv \
    --samples paper/samples_discovery_43.tsv \
    --de /path/to/DESeq2/*_short_*.xls \
    --exclude-ids paper/exclude_ids.txt --exclude-regex '^ins[A-Z](-\d+)?$' \
    --alpha 3 --beta 5 --out results_general/
```

On simulated data with the same file layout, both routes retain the same genes
and produce identical ranks.

Column names differ between the two outputs:

| Original script | General tool |
|---|---|
| `M_value`, `M_rank` | `pairwise_stability`, `pairwise_rank` |
| `composite_CV_M` | `rank_score` |
| `n_DE_comparisons` | `n_DE` |
| `penalized_score`, `final_rank` | `final_score`, `rank` |
| `NormFinder` | `group_aware_SD` |
