# RefGene Ranker

Transcriptome-guided selection of candidate reference genes for RT-qPCR.

RefGene Ranker takes an RNA-seq expression matrix (genes × samples) and ranks
every expressed gene by a composite stability score. The top of the ranking is
a shortlist of candidates to validate by RT-qPCR. It does not replace that
validation.

The repository contains

| Path | What it is |
|---|---|
| `docs/index.html` | Browser tool. One self-contained page; tables are read locally and never uploaded. |
| `refgene_ranker.py` | Command-line implementation of the same method. |
| `scripts/rsem_to_matrix.py` | Merges per-sample RSEM output into the matrices used as input. |
| `example/` | Simulated example dataset and the script that generates it. |
| `paper/` | The script, sample annotation, processed data and ranking of the published analysis, and the Figure 1B script. |
| `tests/` | Checks that the browser and Python implementations give the same ranking. |

## The score

```
final score = √(CV rank × pairwise-stability rank) × [1 + α × (nDE / N)] × GMFC^β
```

Lower is more stable.

| Term | Definition |
|---|---|
| Expression filter | A gene is retained only if its abundance is ≥ 10 **and** its raw count is ≥ 10 in every sample (both thresholds adjustable). |
| CV | Coefficient of variation (SD / mean) of abundance across all samples. |
| Pairwise stability | After log₂(abundance + 1) transformation, the mean over all other retained genes of the standard deviation of the log-ratio between the gene and that gene. This is the geNorm *M* measure computed transcriptome-wide. |
| Ranks | Genes are ranked separately by CV and by pairwise stability (1 = most stable; ties share the lowest rank). The geometric mean of the two ranks is the base of the score. |
| nDE / N | Number of differential-expression contrasts in which the gene has an adjusted p-value below the cutoff (default 0.05), divided by the number of contrasts supplied. |
| GMFC | Group mean fold change: the highest group mean abundance divided by the lowest. Groups come from the sample sheet. |
| α, β | Weight of the DE penalty (default 3) and exponent of the GMFC penalty (default 5). |

Why two penalties on top of the ranks: CV and pairwise stability measure
overall spread, so a gene with tight replicates but a systematic shift between
control and treated samples can still rank well. GMFC penalizes that shift
directly. The DE term is graded rather than a hard filter because with many
contrasts and good statistical power almost every gene is significant in at
least one of them.

## Browser tool

Open `docs/index.html` in a browser, or serve the `docs/` folder with GitHub
Pages (repository **Settings → Pages → Deploy from a branch → `main` / `docs`**).

1. Load the expression table and say whether it holds raw counts or normalized abundances.
2. Assign samples to groups, by hand or from a sample sheet.
3. Optionally add differential-expression result tables, one per contrast.
4. Adjust the settings if needed and select **Rank genes**.

The result is a sortable, searchable table with CSV and Excel export, a plot of
CV rank against pairwise-stability rank, and a per-gene plot of expression in
every sample. The page opens with the simulated example so that all parts can
be tried immediately. Charts and Excel import/export use Plotly and SheetJS
loaded from a CDN, so the page needs an internet connection for those parts.

## Command line

Requirements: Python ≥ 3.9 with `numpy`, `pandas`, `openpyxl`; `matplotlib` is
optional (PDF figure).

```bash
pip install -r requirements.txt

python refgene_ranker.py \
    --counts  example/example_counts.tsv \
    --samples example/example_samples.tsv \
    --de      example/de/*.tsv \
    --exclude-ids example/example_exclude_ids.txt \
    --out results/
```

Output in `results/`:

* `reference_gene_ranking.csv` and `.xlsx` – one row per retained gene, all metrics (the workbook also records parameters, contrasts and samples)
* `reference_gene_plots.pdf` – rank scatter and expression of the top candidates
* `run_parameters.json`

`python refgene_ranker.py --help` lists all options.

## Input

### Expression table (required)

Tab-, comma- or semicolon-separated text, or Excel. Decimal commas are accepted.

| gene_id | gene_name | length | sample_1 | sample_2 | … |
|---|---|---|---|---|---|
| b0002 | thrA | 2463 | 46917 | 51020 | … |

* First column: unique gene IDs.
* Every numeric column is a sample.
* Optional: one text column (read as gene name) and a numeric column named `length` (gene length in bp, used only for TPM).

You can supply

* **raw counts only** (`--counts`): abundances are computed as CPM, or as TPM with `--normalize tpm` when lengths are available; the same counts are used for the minimum-count filter;
* **normalized abundances only** (`--expr`; TPM, FPKM, CPM, normalized counts): the minimum-count filter is skipped;
* **both** (`--expr` and `--counts`): abundances for the metrics, counts for the filter. This is the setup of the published analysis (RSEM TPM and expected counts).

The default threshold of 10 was chosen for TPM in a bacterial transcriptome.
For CPM, or for genomes with many more genes, consider whether it is still
appropriate.

### Sample sheet (recommended)

| sample | group |
|---|---|
| ctrl_1 | control |
| drugA_1 | treated |

Only samples listed in the sheet are analyzed. The column called `group` (or
the second column, or `--group-column`) defines the groups for GMFC. Two
groups, untreated versus all treated samples, is the design used in the
publication; any number of groups works. Groups with a single sample are
ignored for GMFC. Without a sample sheet the GMFC term is 1.

### Differential-expression tables (optional)

One result table per contrast, as written by DESeq2, edgeR or limma. The tool
finds the gene-ID column by overlap with the expression table and the adjusted
p-value column by name (`padj`, `FDR`, `adj.P.Val`, `qvalue`, …;
override with `--padj-column`). Genes missing from a table, or with `NA`, count
as not significant in that contrast. Alternatively pass one wide table of
adjusted p-values (gene ID plus one column per contrast) with `--de-matrix`.
Without DE tables the DE penalty is 1 for every gene.

### Genes to leave out (optional)

`--exclude-ids FILE` (one gene ID or name per line) and/or
`--exclude-regex PATTERN`. Use this for genes whose apparent stability is an
artefact, for example multi-copy insertion-sequence genes that receive
identical multi-mapped counts.

## Output columns

| Column | Meaning |
|---|---|
| `rank` | Position by `final_score` (1 = best candidate) |
| `mean_expr`, `sd_expr`, `min_expr`, `max_expr` | Abundance across samples |
| `CV`, `CV_rank` | Coefficient of variation and its rank |
| `pairwise_stability`, `pairwise_rank` | Transcriptome-wide geNorm-style *M* and its rank |
| `rank_score` | √(CV rank × pairwise rank) |
| `GMFC`, `GMFC_penalty` | Group mean fold change and GMFC^β |
| `n_DE`, `n_contrasts`, `DE_fraction`, `DE_penalty` | DE frequency and 1 + α × fraction |
| `final_score` | Product of `rank_score`, `DE_penalty` and `GMFC_penalty` |
| `MFC`, `MFC_x_CV` | Max / min abundance, and its product with CV. Not used in the score. |
| `group_aware_SD` | SD on the log₂ scale split into between- and within-group parts. A descriptive, NormFinder-inspired value; it is **not** the NormFinder algorithm and is not used in the score. |
| `mean_<group>` | Mean abundance per group |

## From RSEM output

```bash
python scripts/rsem_to_matrix.py /path/to/rsem --out mydata --gtf annotation.gtf
python refgene_ranker.py --expr mydata_tpm.tsv --counts mydata_expected_count.tsv \
    --samples samples.tsv --de deseq2_results/ --out results/
```

## Reproducing the published analysis

See [`paper/README.md`](paper/README.md).

## Tests

```bash
bash tests/run_tests.sh      # needs Python and Node.js
```

The test runs the Python tool and the browser tool's core on the example data
and checks that all ranks are identical and all metrics agree.

## Things to keep in mind

* The ranking prioritizes candidates. Stability in RNA-seq does not guarantee stability in RT-qPCR; validate the top genes experimentally (for example with geNorm and NormFinder) and normalize to at least two of them.
* Pairwise stability is relative to the set of retained genes, so values and ranks change when the filter or the sample set changes.
* A ranking is specific to the conditions in the dataset. Include every condition you intend to compare by RT-qPCR.
* α and β are heuristics. Check how the shortlist changes with other values before fixing it.

## Citation

If you use this tool, please cite: *citation to be added on publication.*

## License

MIT, see [`LICENSE`](LICENSE).
