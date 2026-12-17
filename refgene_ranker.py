#!/usr/bin/env python3
"""
RefGene Ranker - transcriptome-guided ranking of candidate RT-qPCR reference genes.

Ranks every expressed gene in an expression matrix (genes x samples) by a
composite stability score:

    final score = sqrt(CV rank x pairwise-stability rank)
                  x [1 + alpha x (nDE / N)]
                  x GMFC ^ beta

    CV                  coefficient of variation of expression across samples
    pairwise stability  mean SD of log2 expression ratios between the gene and
                        every other retained gene (geNorm-style M value)
    nDE / N             fraction of differential-expression contrasts in which
                        the gene is significant (optional)
    GMFC                group mean fold change: highest / lowest group mean

Lower scores indicate more stable expression.

Example
-------
    python refgene_ranker.py \\
        --counts example/example_counts.tsv \\
        --samples example/example_samples.tsv \\
        --de example/de/*.tsv \\
        --out results/

Run `python refgene_ranker.py --help` for all options.
"""

import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

__version__ = "1.0.0"

PADJ_NAMES = ["padj", "adj.p.val", "adj.pval", "adj_pval", "adjpval", "p.adjust",
              "p_adj", "padjust", "fdr", "qvalue", "q_value", "q.value", "qval",
              "adj.p", "p.adj", "bh", "padj_bh"]
LENGTH_NAMES = ["length", "effective_length", "gene_length", "len"]


# --------------------------------------------------------------------------
# Reading tables
# --------------------------------------------------------------------------

def read_table(path):
    """Read TSV / CSV (comma or semicolon, decimal point or comma) or Excel.
    Returns a DataFrame of strings; numeric conversion happens later."""
    with open(path, "rb") as fh:
        magic = fh.read(8)
    # Real Excel files are recognised by content, not extension: DESeq2 result
    # tables are often saved as tab-separated text with an .xls extension.
    if magic.startswith(b"PK") or magic.startswith(b"\xd0\xcf\x11\xe0"):
        df = pd.read_excel(path, dtype=str)
        df = df.fillna("")
    else:
        skip, head = 0, ""
        with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    head = line
                    break
                skip += 1
        counts = {s: head.count(s) for s in ("\t", ";", ",")}
        sep = max(counts, key=counts.get) if max(counts.values()) > 0 else "\t"
        df = pd.read_csv(path, sep=sep, dtype=str, skiprows=skip,
                         encoding="utf-8-sig", keep_default_na=False)
    if not isinstance(df.index, pd.RangeIndex):
        # header one field shorter than the rows (R's write.table with row names)
        df = df.reset_index()
        df = df.rename(columns={df.columns[0]: "gene_id"})
    df.columns = [str(c).strip() for c in df.columns]
    return df


def to_numeric(series, decimal_comma_ok=True):
    """Convert a string Series to float; accepts '0,123' when unambiguous."""
    s = series.astype(str).str.strip()
    out = pd.to_numeric(s, errors="coerce")
    if decimal_comma_ok and out.isna().any():
        alt = pd.to_numeric(s.str.replace(",", ".", regex=False), errors="coerce")
        out = out.where(out.notna(), alt)
    return out


def is_numeric_column(series):
    s = series.astype(str).str.strip()
    filled = s[(s != "") & (~s.str.upper().isin(["NA", "NAN", "NULL"]))]
    if len(filled) == 0:
        return False
    return to_numeric(filled).notna().mean() > 0.95


def load_matrix(path, label):
    """Load a genes x samples matrix.

    The first column holds gene IDs. Any other non-numeric column is treated
    as annotation (the first one as the gene name). A numeric column called
    'length' / 'effective_length' is treated as gene length, not as a sample.
    """
    raw = read_table(path)
    if raw.shape[1] < 2:
        sys.exit(f"ERROR: {label} table '{path}' has fewer than 2 columns - "
                 f"check the column separator.")
    ids = raw.iloc[:, 0].astype(str).str.strip()
    if ids.duplicated().any():
        dups = ids[ids.duplicated()].unique()[:5]
        sys.exit(f"ERROR: duplicated gene IDs in {label} table '{path}' "
                 f"(e.g. {', '.join(dups)}). Gene IDs must be unique.")
    names, lengths, sample_cols = None, None, []
    for col in raw.columns[1:]:
        if is_numeric_column(raw[col]):
            if col.lower() in LENGTH_NAMES:
                if lengths is None:
                    lengths = to_numeric(raw[col])
                    lengths.index = ids
            else:
                sample_cols.append(col)
        elif names is None:
            names = raw[col].astype(str).str.strip()
            names.index = ids
    if not sample_cols:
        sys.exit(f"ERROR: no numeric sample columns found in '{path}'.")
    mat = pd.DataFrame({c: to_numeric(raw[c]).values for c in sample_cols}, index=ids)
    mat.index.name = "gene_id"
    n_missing = int(mat.isna().sum().sum())
    if n_missing:
        print(f"  NOTE: {n_missing} empty / non-numeric cells in {label} table "
              f"were set to 0.")
        mat = mat.fillna(0.0)
    return mat, names, lengths


def load_samples(path, group_column=None):
    raw = read_table(path)
    if raw.shape[1] < 2:
        sys.exit(f"ERROR: sample sheet '{path}' needs at least two columns: "
                 f"sample ID and group.")
    lower = {c.lower(): c for c in raw.columns}
    if group_column:
        if group_column not in raw.columns:
            sys.exit(f"ERROR: column '{group_column}' not found in sample sheet. "
                     f"Available: {', '.join(raw.columns)}")
        gcol = group_column
    else:
        gcol = lower.get("group", raw.columns[1])
    sheet = pd.DataFrame({
        "sample": raw.iloc[:, 0].astype(str).str.strip().values,
        "group": raw[gcol].astype(str).str.strip().values,
    })
    sheet = sheet[sheet["sample"] != ""]
    if sheet["sample"].duplicated().any():
        sys.exit("ERROR: duplicated sample IDs in the sample sheet.")
    return sheet.set_index("sample")["group"], gcol


def load_annotation(path):
    """Gene ID -> gene name from a GTF/GFF-like file or a two-column table."""
    id2name = {}
    if re.search(r"\.(gtf|gff)(\.gz)?$", path, flags=re.I):
        import gzip
        opener = gzip.open if path.endswith(".gz") else open
        pid = re.compile(r'gene_id "([^"]+)"')
        pnm = re.compile(r'gene_name "([^"]+)"')
        with opener(path, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 9 or cols[2] != "gene":
                    continue
                mi, mn = pid.search(cols[8]), pnm.search(cols[8])
                if mi and mn:
                    id2name[mi.group(1)] = mn.group(1)
    else:
        raw = read_table(path)
        for gid, nm in zip(raw.iloc[:, 0].astype(str), raw.iloc[:, 1].astype(str)):
            id2name[gid.strip()] = nm.strip()
    return id2name


# --------------------------------------------------------------------------
# Differential expression input
# --------------------------------------------------------------------------

def expand_paths(items):
    paths = []
    for item in items or []:
        if os.path.isdir(item):
            paths += sorted(p for p in glob.glob(os.path.join(item, "*"))
                            if os.path.isfile(p))
        else:
            hits = sorted(glob.glob(item))
            paths += hits if hits else [item]
    return paths


def load_de_tables(paths, gene_ids, padj_cutoff, padj_column=None):
    """One result table per contrast (DESeq2 / edgeR / limma style).
    Returns (per-gene count of significant contrasts, list of contrast info)."""
    universe = set(gene_ids)
    n_de = pd.Series(0, index=gene_ids, dtype=int)
    info = []
    for path in paths:
        raw = read_table(path)
        lower = {c.lower(): c for c in raw.columns}
        if padj_column:
            pcol = padj_column if padj_column in raw.columns else None
        else:
            pcol = next((lower[n] for n in PADJ_NAMES if n in lower), None)
        if pcol is None:
            sys.exit(f"ERROR: no adjusted p-value column found in '{path}'. "
                     f"Columns: {', '.join(raw.columns)}. Use --padj-column.")
        # gene ID column = the column that overlaps best with the matrix IDs
        best, best_hits = None, 0
        for col in raw.columns:
            if col == pcol:
                continue
            hits = raw[col].astype(str).str.strip().isin(universe).sum()
            if hits > best_hits:
                best, best_hits = col, hits
        if best is None:
            sys.exit(f"ERROR: no gene IDs in '{path}' match the expression "
                     f"matrix. Check that both use the same identifiers.")
        padj = to_numeric(raw[pcol])
        ids = raw[best].astype(str).str.strip()
        sig = set(ids[(padj.notna()) & (padj < padj_cutoff)])
        sig &= universe
        n_de.loc[list(sig)] += 1
        info.append({"contrast": os.path.basename(path), "gene_column": best,
                     "padj_column": pcol, "genes_matched": int(best_hits),
                     "significant": len(sig)})
    return n_de, info


def load_de_matrix(path, gene_ids, padj_cutoff):
    """Wide table: gene ID + one column of adjusted p-values per contrast."""
    raw = read_table(path)
    ids = raw.iloc[:, 0].astype(str).str.strip()
    universe = set(gene_ids)
    if not ids.isin(universe).any():
        sys.exit(f"ERROR: no gene IDs in '{path}' match the expression matrix.")
    n_de = pd.Series(0, index=gene_ids, dtype=int)
    info = []
    for col in raw.columns[1:]:
        if not is_numeric_column(raw[col]):
            continue
        padj = to_numeric(raw[col])
        sig = set(ids[(padj.notna()) & (padj < padj_cutoff)]) & universe
        n_de.loc[list(sig)] += 1
        info.append({"contrast": col, "gene_column": raw.columns[0],
                     "padj_column": col, "genes_matched": int(ids.isin(universe).sum()),
                     "significant": len(sig)})
    return n_de, info


# --------------------------------------------------------------------------
# Stability metrics
# --------------------------------------------------------------------------

def rank_min(values):
    """Ascending rank, ties share the lowest rank (1 = most stable)."""
    return pd.Series(values).rank(method="min").astype(int).values


def pairwise_stability(expr, pseudocount=1.0, block=256):
    """geNorm-style M value computed across ALL retained genes.

    For gene i:  M_i = mean over j != i of  SD_samples( log2(x_i) - log2(x_j) ).
    Uses SD(a - b)^2 = var(a) + var(b) - 2 cov(a, b), evaluated in row blocks so
    that memory stays bounded for large gene sets.
    """
    logx = np.log2(np.asarray(expr, dtype=float) + pseudocount)
    n, s = logx.shape
    if n < 2 or s < 2:
        return np.full(n, np.nan)
    z = logx - logx.mean(axis=1, keepdims=True)
    var = (z * z).sum(axis=1) / (s - 1)
    m = np.empty(n)
    for start in range(0, n, block):
        stop = min(start + block, n)
        cov = z[start:stop] @ z.T / (s - 1)
        d2 = var[start:stop, None] + var[None, :] - 2.0 * cov
        np.maximum(d2, 0.0, out=d2)
        d = np.sqrt(d2)
        d[np.arange(stop - start), np.arange(start, stop)] = 0.0
        m[start:stop] = d.sum(axis=1) / (n - 1)
    return m


def group_metrics(expr, groups, pseudocount=1.0):
    """GMFC, per-group means and an auxiliary group-aware SD.

    expr: DataFrame genes x samples; groups: Series sample -> group.
    Groups with fewer than two samples are ignored for GMFC.
    """
    labels = [g for g in pd.unique(groups.values)
              if (groups == g).sum() >= 2]
    means = pd.DataFrame({g: expr.loc[:, groups.index[groups == g]].mean(axis=1)
                          for g in pd.unique(groups.values)})
    if len(labels) < 2:
        gmfc = pd.Series(1.0, index=expr.index)
        gsd = pd.Series(np.nan, index=expr.index)
        return gmfc, means, gsd, labels
    used = means[labels]
    lo, hi = used.min(axis=1), used.max(axis=1)
    gmfc = (hi / lo.where(lo > 0)).fillna(np.inf)

    # Auxiliary, NOT part of the score: group-aware SD on log2 scale
    # sqrt( between-group variance (bias-corrected) + pooled within-group variance )
    logx = np.log2(expr + pseudocount)
    overall = logx.mean(axis=1)
    gm = pd.DataFrame({g: logx.loc[:, groups.index[groups == g]].mean(axis=1) for g in labels})
    gv = pd.DataFrame({g: logx.loc[:, groups.index[groups == g]].var(axis=1, ddof=1) for g in labels})
    sizes = np.array([(groups == g).sum() for g in labels], dtype=float)
    within = (gv.values * sizes).sum(axis=1) / sizes.sum()
    between = gm.sub(overall, axis=0).var(axis=1, ddof=1).values - within / sizes.mean()
    gsd = pd.Series(np.sqrt(np.maximum(between, 0.0) + within), index=expr.index)
    return gmfc, means, gsd, labels


def rank_genes(expr, groups, n_de, n_contrasts, alpha=3.0, beta=5.0, pseudocount=1.0):
    """Compute all metrics and the final score for a filtered matrix."""
    x = expr.astype(float)
    mean = x.mean(axis=1)
    sd = x.std(axis=1, ddof=1)
    res = pd.DataFrame(index=x.index)
    res["mean_expr"] = mean
    res["sd_expr"] = sd
    res["min_expr"] = x.min(axis=1)
    res["max_expr"] = x.max(axis=1)
    res["CV"] = sd / mean
    res["pairwise_stability"] = pairwise_stability(x.values, pseudocount)
    res["CV_rank"] = rank_min(res["CV"].values)
    res["pairwise_rank"] = rank_min(res["pairwise_stability"].values)
    res["rank_score"] = np.sqrt(res["CV_rank"] * res["pairwise_rank"])

    gmfc, means, gsd, used_groups = group_metrics(x, groups, pseudocount)
    res["GMFC"] = gmfc
    res["GMFC_penalty"] = gmfc ** beta

    res["n_DE"] = n_de.reindex(x.index).fillna(0).astype(int)
    res["n_contrasts"] = int(n_contrasts)
    res["DE_fraction"] = res["n_DE"] / n_contrasts if n_contrasts > 0 else 0.0
    res["DE_penalty"] = 1.0 + alpha * res["DE_fraction"]

    res["final_score"] = res["rank_score"] * res["DE_penalty"] * res["GMFC_penalty"]

    # auxiliary columns (not used in the score)
    res["MFC"] = res["max_expr"] / res["min_expr"].where(res["min_expr"] > 0)
    res["MFC_x_CV"] = res["MFC"] * res["CV"]
    res["group_aware_SD"] = gsd
    for g in means.columns:
        res[f"mean_{g}"] = means[g]

    res = res.sort_values("final_score", kind="mergesort")
    res.insert(0, "rank", np.arange(1, len(res) + 1))
    return res, used_groups


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------

MAIN_COLUMNS = ["rank", "gene_id", "gene_name", "mean_expr", "CV", "CV_rank",
                "pairwise_stability", "pairwise_rank", "rank_score", "GMFC",
                "GMFC_penalty", "n_DE", "n_contrasts", "DE_fraction",
                "DE_penalty", "final_score", "sd_expr", "min_expr", "max_expr",
                "MFC", "MFC_x_CV", "group_aware_SD"]


def write_excel(table, params, samples, de_info, path):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    ws = wb.active
    ws.title = "Ranking"
    head_font = Font(name="Arial", bold=True, color="FFFFFF", size=10)
    head_fill = PatternFill("solid", fgColor="1F4E79")
    body_font = Font(name="Arial", size=10)
    ws.append(list(table.columns))
    for cell in ws[1]:
        cell.font, cell.fill = head_font, head_fill
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for row in table.itertuples(index=False):
        ws.append([None if (isinstance(v, float) and not np.isfinite(v)) else v for v in row])
    int_cols = {"rank", "CV_rank", "pairwise_rank", "n_DE", "n_contrasts"}
    for ci, col in enumerate(table.columns, 1):
        letter = get_column_letter(ci)
        ws.column_dimensions[letter].width = max(11, min(22, len(str(col)) + 3))
        fmt = None
        if col in int_cols:
            fmt = "0"
        elif col in ("gene_id", "gene_name"):
            fmt = None
        elif col in ("CV", "pairwise_stability", "group_aware_SD", "MFC_x_CV", "DE_fraction"):
            fmt = "0.0000"
        else:
            fmt = "0.00"
        for cell in ws[letter][1:]:
            cell.font = body_font
            if fmt and col not in ("gene_id", "gene_name"):
                cell.number_format = fmt
    ws.freeze_panes = "C2"
    ws.auto_filter.ref = ws.dimensions

    wp = wb.create_sheet("Parameters")
    wp.append(["Parameter", "Value"])
    for k, v in params.items():
        wp.append([k, v if isinstance(v, (int, float, str)) else json.dumps(v)])
    if de_info:
        wp.append([])
        wp.append(["Contrast", "Gene ID column", "Adjusted p column",
                   "Genes matched", "Significant among retained genes"])
        for d in de_info:
            wp.append([d["contrast"], d["gene_column"], d["padj_column"],
                       d["genes_matched"], d["significant"]])
    wp.column_dimensions["A"].width = 38
    wp.column_dimensions["B"].width = 44
    for row in wp.iter_rows():
        for cell in row:
            cell.font = body_font
    for cell in wp[1]:
        cell.font = Font(name="Arial", bold=True, size=10)

    wsamp = wb.create_sheet("Samples")
    wsamp.append(["sample", "group"])
    for s, g in samples.items():
        wsamp.append([s, g])
    wsamp.column_dimensions["A"].width = 24
    wsamp.column_dimensions["B"].width = 24
    for row in wsamp.iter_rows():
        for cell in row:
            cell.font = body_font
    for cell in wsamp[1]:
        cell.font = Font(name="Arial", bold=True, size=10)
    wb.save(path)


def write_plots(table, expr, groups, path, n_top=15):
    """Two-page PDF: rank scatter and expression of the top candidates."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError:
        print("  matplotlib not installed - skipping plots.")
        return False
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False,
                         "axes.spines.right": False})
    n_top = min(n_top, len(table))
    top = table.head(n_top)
    rest = table.iloc[n_top:]
    blue, grey = "#257de0", "#b9b9b9"
    with PdfPages(path) as pdf:
        fig, ax = plt.subplots(figsize=(6.2, 5.6))
        ax.scatter(rest["CV_rank"], rest["pairwise_rank"], s=6, c=grey, linewidths=0,
                   label="other retained genes", rasterized=True)
        ax.scatter(top["CV_rank"], top["pairwise_rank"], s=26, c=blue, linewidths=0.8,
                   edgecolors="white", label=f"top {n_top} by final score", zorder=3)
        for _, r in top.head(8).iterrows():
            ax.annotate(r["gene_name"] or r["gene_id"], (r["CV_rank"], r["pairwise_rank"]),
                        xytext=(4, 3), textcoords="offset points", fontsize=7)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("CV rank (1 = least variable)")
        ax.set_ylabel("Pairwise-stability rank (1 = most stable)")
        ax.set_title("Rank agreement of the two stability measures", loc="left", fontsize=10)
        ax.grid(True, which="major", color="#e7e7e7", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        labels = list(pd.unique(groups.values))
        fig, axes = plt.subplots(3, 5, figsize=(11, 6.6))
        rng = np.random.default_rng(1)
        for ax, (_, r) in zip(axes.ravel(), top.iterrows()):
            for gi, g in enumerate(labels):
                vals = expr.loc[r["gene_id"], groups.index[groups == g]].values
                ax.scatter(gi + rng.uniform(-0.16, 0.16, len(vals)), vals, s=11, c=blue,
                           alpha=0.75, linewidths=0)
                ax.hlines(vals.mean(), gi - 0.28, gi + 0.28, color="#191919", linewidth=1.2)
            ax.set_xticks(range(len(labels)))
            ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=6.5)
            ax.set_ylim(bottom=0)
            ax.set_title(f"#{int(r['rank'])}  {r['gene_name'] or r['gene_id']}",
                         loc="left", fontsize=8.5)
            ax.grid(True, axis="y", color="#e7e7e7", linewidth=0.6)
            ax.set_axisbelow(True)
        for ax in axes.ravel()[n_top:]:
            ax.axis("off")
        fig.suptitle("Expression of the top candidates by sample group "
                     "(points = samples, bar = group mean)", x=0.01, ha="left", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.96)); pdf.savefig(fig); plt.close(fig)
    return True


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog="refgene_ranker.py",
        description="Rank candidate RT-qPCR reference genes from an expression matrix.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    g = ap.add_argument_group("input")
    g.add_argument("--expr", help="Normalized abundance matrix (TPM, FPKM, CPM, "
                   "normalized counts): first column gene ID, one column per sample.")
    g.add_argument("--counts", help="Raw read-count matrix with the same layout. Used "
                   "for the minimum-count filter; if --expr is not given, abundances "
                   "are computed from these counts (see --normalize).")
    g.add_argument("--samples", help="Sample sheet: sample ID and group. Samples not "
                   "listed are left out. Without it, all samples form one group and "
                   "the GMFC term is 1.")
    g.add_argument("--group-column", help="Sample-sheet column that defines the groups "
                   "(default: a column named 'group', else the second column).")
    g.add_argument("--de", nargs="+", metavar="PATH", help="Differential-expression "
                   "result tables, one per contrast (files, folders or wildcards).")
    g.add_argument("--de-matrix", help="Alternative to --de: one wide table with gene "
                   "ID and one adjusted-p column per contrast.")
    g.add_argument("--padj-column", help="Name of the adjusted p-value column in --de "
                   "tables (auto-detected by default: padj, FDR, adj.P.Val, ...).")
    g.add_argument("--annotation", help="Gene names: GTF file or two-column table "
                   "(gene ID, gene name).")
    g.add_argument("--lengths", help="Two-column table (gene ID, length in bp) for "
                   "--normalize tpm, if the count matrix has no 'length' column.")
    g.add_argument("--exclude-ids", help="Text file with gene IDs or names to leave "
                   "out (one per line), e.g. multi-copy insertion-sequence genes.")
    g.add_argument("--exclude-regex", help="Regular expression; genes whose ID or "
                   "name matches are left out, e.g. '^ins[A-Z](-\\d+)?$'.")
    p = ap.add_argument_group("parameters")
    p.add_argument("--normalize", choices=["cpm", "tpm"], default="cpm",
                   help="How to derive abundances from --counts when --expr is absent.")
    p.add_argument("--min-expr", type=float, default=10.0,
                   help="Minimum abundance required in EVERY sample.")
    p.add_argument("--min-count", type=float, default=10.0,
                   help="Minimum raw count required in EVERY sample (needs --counts).")
    p.add_argument("--alpha", type=float, default=3.0,
                   help="Weight of the differential-expression penalty.")
    p.add_argument("--beta", type=float, default=5.0,
                   help="Exponent of the group-mean-fold-change penalty.")
    p.add_argument("--padj", type=float, default=0.05,
                   help="Adjusted p-value below which a gene counts as DE in a contrast.")
    p.add_argument("--pseudocount", type=float, default=1.0,
                   help="Added before log2 transformation for pairwise stability.")
    o = ap.add_argument_group("output")
    o.add_argument("--out", default="refgene_ranker_results", help="Output folder.")
    o.add_argument("--top-plot", type=int, default=15, help="Genes shown in the plots.")
    o.add_argument("--no-plots", action="store_true", help="Skip the PDF figure.")
    ap.add_argument("--version", action="version", version=__version__)
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not args.expr and not args.counts:
        sys.exit("ERROR: give --expr (normalized abundances), --counts (raw counts) or both.")
    if args.de and args.de_matrix:
        sys.exit("ERROR: use either --de or --de-matrix, not both.")
    os.makedirs(args.out, exist_ok=True)
    print(f"RefGene Ranker {__version__}\n")

    # ---- matrices -------------------------------------------------------
    counts = names = lengths = None
    if args.counts:
        counts, names, lengths = load_matrix(args.counts, "count")
        print(f"Counts:     {counts.shape[0]} genes x {counts.shape[1]} samples  ({args.counts})")
    if args.expr:
        expr, names_e, _ = load_matrix(args.expr, "expression")
        names = names_e if names_e is not None else names
        abundance_unit = "as supplied"
        print(f"Expression: {expr.shape[0]} genes x {expr.shape[1]} samples  ({args.expr})")
    else:
        if args.normalize == "tpm":
            if args.lengths:
                lt = read_table(args.lengths)
                lengths = to_numeric(lt.iloc[:, 1])
                lengths.index = lt.iloc[:, 0].astype(str).str.strip()
            if lengths is None:
                sys.exit("ERROR: --normalize tpm needs gene lengths: a 'length' column "
                         "in the count matrix or --lengths.")
            ln = lengths.reindex(counts.index)
            if ln.isna().any() or (ln <= 0).any():
                sys.exit("ERROR: missing or non-positive gene lengths for some genes.")
            rate = counts.div(ln, axis=0)
            expr = rate / rate.sum(axis=0) * 1e6
            abundance_unit = "TPM computed from counts"
        else:
            expr = counts / counts.sum(axis=0) * 1e6
            abundance_unit = "CPM computed from counts"
        print(f"Expression: {abundance_unit}")

    if counts is not None and args.expr:
        common_genes = expr.index.intersection(counts.index)
        if len(common_genes) == 0:
            sys.exit("ERROR: --expr and --counts share no gene IDs.")
        if len(common_genes) < len(expr.index):
            print(f"  NOTE: {len(expr.index) - len(common_genes)} genes are missing from "
                  f"the count matrix and were dropped.")
        missing = [s for s in expr.columns if s not in counts.columns]
        if missing:
            sys.exit(f"ERROR: samples missing from the count matrix: {', '.join(missing[:8])}")
        expr = expr.loc[common_genes]
        counts = counts.loc[common_genes, expr.columns]

    # ---- samples and groups --------------------------------------------
    if args.samples:
        groups, gcol = load_samples(args.samples, args.group_column)
        missing = [s for s in groups.index if s not in expr.columns]
        if missing:
            sys.exit(f"ERROR: samples in the sample sheet but not in the matrix: "
                     f"{', '.join(missing[:8])}{' ...' if len(missing) > 8 else ''}")
        dropped = [s for s in expr.columns if s not in groups.index]
        if dropped:
            print(f"  NOTE: {len(dropped)} matrix samples are not in the sample sheet "
                  f"and were left out.")
        expr = expr[groups.index]
        if counts is not None:
            counts = counts[groups.index]
    else:
        groups = pd.Series("all", index=expr.columns)
        gcol = None
        print("  NOTE: no sample sheet - all samples form one group, GMFC term = 1.")
    if expr.shape[1] < 3:
        sys.exit("ERROR: at least 3 samples are needed.")
    sizes = groups.value_counts(sort=False)
    print("Groups:     " + ", ".join(f"{g} (n={n})" for g, n in sizes.items()))
    small = [g for g, n in sizes.items() if n < 2]
    if small:
        print(f"  NOTE: groups with a single sample are ignored for GMFC: {', '.join(small)}")

    # ---- gene names -----------------------------------------------------
    id2name = load_annotation(args.annotation) if args.annotation else {}
    if names is not None:
        for gid, nm in names.items():
            id2name.setdefault(gid, nm)
    gene_name = pd.Series({g: id2name.get(g, "") for g in expr.index})

    # ---- exclusions -----------------------------------------------------
    n_input = len(expr)
    excl = pd.Series(False, index=expr.index)
    if args.exclude_ids:
        with open(args.exclude_ids, encoding="utf-8-sig") as fh:
            wanted = {ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")}
        excl |= expr.index.isin(wanted) | gene_name.isin(wanted).values
    if args.exclude_regex:
        rx = re.compile(args.exclude_regex)
        excl |= np.array([bool(rx.search(g)) or bool(rx.search(gene_name[g] or ""))
                          for g in expr.index])
    n_excluded = int(excl.sum())
    expr = expr[~excl.values]
    if counts is not None:
        counts = counts[~excl.values]

    # ---- expression filter ---------------------------------------------
    keep = (expr >= args.min_expr).all(axis=1)
    if counts is not None:
        keep &= (counts >= args.min_count).all(axis=1)
    filt = expr[keep]
    print(f"\nGenes:      {n_input} in table, {n_excluded} excluded by list/pattern, "
          f"{len(filt)} pass the expression filter")
    if len(filt) < 3:
        sys.exit("ERROR: fewer than 3 genes pass the expression filter. "
                 "Lower --min-expr / --min-count or check the input units.")

    # ---- differential expression ---------------------------------------
    de_info = []
    if args.de:
        paths = expand_paths(args.de)
        n_de, de_info = load_de_tables(paths, list(filt.index), args.padj, args.padj_column)
    elif args.de_matrix:
        n_de, de_info = load_de_matrix(args.de_matrix, list(filt.index), args.padj)
    else:
        n_de = pd.Series(0, index=filt.index, dtype=int)
        print("  NOTE: no differential-expression tables - DE penalty = 1 for all genes.")
    n_contrasts = len(de_info)
    if n_contrasts:
        print(f"Contrasts:  {n_contrasts}")
        for d in de_info:
            print(f"   {d['contrast']}: ID column '{d['gene_column']}', "
                  f"p column '{d['padj_column']}', {d['significant']} significant")

    # ---- ranking --------------------------------------------------------
    res, used_groups = rank_genes(filt, groups, n_de, n_contrasts,
                                  args.alpha, args.beta, args.pseudocount)
    res.insert(1, "gene_id", res.index)
    res.insert(2, "gene_name", [gene_name[g] for g in res.index])
    extra = [c for c in res.columns if c not in MAIN_COLUMNS]
    res = res[[c for c in MAIN_COLUMNS if c in res.columns] + extra].reset_index(drop=True)

    params = {
        "tool": f"RefGene Ranker {__version__}",
        "expression matrix": args.expr or f"{args.counts} ({abundance_unit})",
        "count matrix": args.counts or "not provided (count filter skipped)",
        "sample sheet": args.samples or "not provided",
        "group column": gcol or "-",
        "groups used for GMFC": ", ".join(map(str, used_groups)) or "none (GMFC = 1)",
        "samples": int(filt.shape[1]),
        "genes in table": n_input,
        "genes excluded by list/pattern": n_excluded,
        "genes retained": int(len(filt)),
        "min abundance in every sample": args.min_expr,
        "min raw count in every sample": args.min_count if counts is not None else "not applied",
        "alpha (DE penalty weight)": args.alpha,
        "beta (GMFC exponent)": args.beta,
        "adjusted p cutoff": args.padj,
        "DE contrasts (N)": n_contrasts,
        "log2 pseudocount": args.pseudocount,
        "exclude regex": args.exclude_regex or "-",
        "exclude list": args.exclude_ids or "-",
    }

    csv_path = os.path.join(args.out, "reference_gene_ranking.csv")
    res.to_csv(csv_path, index=False, float_format="%.6g")
    xlsx_path = os.path.join(args.out, "reference_gene_ranking.xlsx")
    write_excel(res, params, groups, de_info, xlsx_path)
    with open(os.path.join(args.out, "run_parameters.json"), "w") as fh:
        json.dump({"parameters": params, "contrasts": de_info}, fh, indent=2)
    print(f"\nWrote {csv_path}\nWrote {xlsx_path}")
    if not args.no_plots:
        pdf_path = os.path.join(args.out, "reference_gene_plots.pdf")
        if write_plots(res, filt, groups, pdf_path, args.top_plot):
            print(f"Wrote {pdf_path}")

    show = ["rank", "gene_id", "gene_name", "mean_expr", "CV", "pairwise_stability",
            "GMFC", "n_DE", "final_score"]
    print("\nTop candidates (lower final score = more stable):")
    with pd.option_context("display.width", 160, "display.float_format", "{:.3f}".format):
        print(res[show].head(15).to_string(index=False))
    print("\nValidate the top candidates by RT-qPCR (e.g. geNorm / NormFinder) "
          "before using them for normalization.")
    return res


if __name__ == "__main__":
    main()
