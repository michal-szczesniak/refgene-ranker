# Published dataset

Processed data behind the stability ranking in the publication: 43 samples
(7 untreated controls, 36 treated) and 12 DESeq2 comparisons.

| File | Content |
|---|---|
| `1_expression_TPM.tsv` | TPM values, one row per gene (`gene_id`, `gene_name`, then 43 sample columns). |
| `2_raw_counts.tsv` | RSEM expected counts for the same genes and samples. |
| `3_sample_sheet.tsv` | Sample annotation: `sample`, `group` (control / treated), `condition`, `treatment_series`. |
| `4_DESeq2_tables/` | The 12 DESeq2 result tables (tab-separated text with an `.xls` extension, as written by the original pipeline). |
| `5_genes_to_leave_out.txt` | Insertion-sequence genes excluded before filtering (gene IDs and gene names). |

The ranking these files should reproduce is
[`../reference_gene_candidates_short.csv`](../reference_gene_candidates_short.csv).

## Loading the dataset into the browser tool

Open the tool (`docs/index.html`). It starts with a simulated example; the
steps below replace it with the published data.

1. **Step 1, Expression table.** Click "Choose table..." and select
   `1_expression_TPM.tsv`. Set the value type to "normalized (TPM, FPKM...)".
   Then click "Add raw-count table..." and select `2_raw_counts.tsv`.
2. **Step 2, Samples and groups.** Click "Fill in from a sample sheet..." and
   select `3_sample_sheet.tsv`.
3. **Step 3, Differential expression.** Click "Add result tables..." and select
   all 12 files in `4_DESeq2_tables/`.
4. Open "Settings" and paste the content of `5_genes_to_leave_out.txt` into
   "Genes to leave out". Leave the other settings at their defaults
   (minimum abundance 10, minimum count 10, alpha 3, beta 5, adjusted p 0.05).
5. Click "Rank genes".

Expected result: 1,916 genes retained; 43 samples (control 7, treated 36);
12 DE comparisons; the ranking starts with amiB, djlA, csdA, trmA, hemY.

## Same analysis on the command line

Run from the repository root:

```bash
python refgene_ranker.py \
    --expr paper/data/1_expression_TPM.tsv \
    --counts paper/data/2_raw_counts.tsv \
    --samples paper/data/3_sample_sheet.tsv \
    --de paper/data/4_DESeq2_tables \
    --exclude-ids paper/data/5_genes_to_leave_out.txt \
    --alpha 3 --beta 5 --out results_paper/
```
