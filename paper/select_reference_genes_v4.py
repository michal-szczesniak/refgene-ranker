#!/usr/bin/env python3
"""
Analysis script used for the transcriptome-wide stability ranking reported in
the publication (see ../README.md). Archived as run, apart from repaired
character encoding in comments and report labels. It reads per-sample RSEM
output, the sample annotation embedded below and DESeq2 result tables.

For new datasets use ../refgene_ranker.py or the browser tool (../docs/),
which implement the same score on a single expression matrix.
"""
import os, sys, glob, re, argparse, warnings
import numpy as np
import pandas as pd
from collections import Counter

warnings.filterwarnings("ignore")

EXCLUDE_GENES = {
    "b3505","b0656","b2982","b0552","b2192",
    "b0259","b4711","b1331","b2030","b3218",
}

EXCLUDE_NAME_RE = re.compile(r"^ins[A-Z](-\d+)?$")

SAMPLE_META_RAW = """
3LL01	aBL_ALA,long,light,1
2SA03	aBL,short,aPDI_aBL,3
1SK04	RB,short,kontrola,4
2LK04	aBL,long,kontrola,4
4SP01	NMB,short,fotouczulacz,1
4SL03	NMB,short,light,3
2LA01	aBL,long,aPDI_aBL,1
1LP02	RB,long,fotouczulacz,2
5SP01	TMPyP,short,fotouczulacz,1
4LP02	NMB,long,fotouczulacz,2
4SP03	NMB,short,fotouczulacz,3
3SL02	aBL_ALA,short,light,2
3SP03	aBL_ALA,short,fotouczulacz,3
4SA01	NMB,short,aPDI_aBL,1
3SA02	aBL_ALA,short,aPDI_aBL,2
2SK01	aBL,short,kontrola,1
1SP03	RB,short,fotouczulacz,3
2SA01	aBL,short,aPDI_aBL,1
5LA03	TMPyP,long,aPDI_aBL,3
2LA05	aBL,long,aPDI_aBL,5
1SA03	RB,short,aPDI_aBL,3
5SA03	TMPyP,short,aPDI_aBL,3
2SA02	aBL,short,aPDI_aBL,2
1SA02	RB,short,aPDI_aBL,2
5SP02	TMPyP,short,fotouczulacz,2
4LP01	NMB,long,fotouczulacz,1
4SL01	NMB,short,light,1
3SA01	aBL_ALA,short,aPDI_aBL,1
1SK03	RB,short,kontrola,3
3LP02	aBL_ALA,long,fotouczulacz,2
1SL03	RB,short,light,3
1SK02	RB,short,kontrola,2
4LL02	NMB,long,light,2
2LA04	aBL,long,aPDI_aBL,4
2LK03	aBL,long,kontrola,3
4LP03	NMB,long,fotouczulacz,3
1SP02	RB,short,fotouczulacz,2
3LP01	aBL_ALA,long,fotouczulacz,1
1LP01	RB,long,fotouczulacz,1
1LK03	RB,long,kontrola,3
5LP02	TMPyP,long,fotouczulacz,2
1SP01	RB,short,fotouczulacz,1
4SA02	NMB,short,aPDI_aBL,2
1SL01	RB,short,light,1
3LA02	aBL_ALA,long,aPDI_aBL,2
1SL02	RB,short,light,2
1LA02	RB,long,aPDI_aBL,2
4SP02	NMB,short,fotouczulacz,2
2SK02	aBL,short,kontrola,2
5SA01	TMPyP,short,aPDI_aBL,1
1LL03	RB,long,light,3
3LL03	aBL_ALA,long,light,3
1SA01	RB,short,aPDI_aBL,1
4LA01	NMB,long,aPDI_aBL,1
4LL03	NMB,long,light,3
1LK04	RB,long,kontrola,4
1LL01	RB,long,light,1
3LA01	aBL_ALA,long,aPDI_aBL,1
2LK05	aBL,long,kontrola,5
3LL02	aBL_ALA,long,light,2
5LA02	TMPyP,long,aPDI_aBL,2
5LP01	TMPyP,long,fotouczulacz,1
2SK03	aBL,short,kontrola,3
3SA03	aBL_ALA,short,aPDI_aBL,3
4LL01	NMB,long,light,1
5SA02	TMPyP,short,aPDI_aBL,2
3LA04	aBL_ALA,long,aPDI_aBL,4
1LL02	RB,long,light,2
5LA01	TMPyP,long,aPDI_aBL,1
1LK06	RB,long,kontrola,6
1LA01	RB,long,aPDI_aBL,1
1LP03	RB,long,fotouczulacz,3
3LA03	aBL_ALA,long,aPDI_aBL,3
3SP01	aBL_ALA,short,fotouczulacz,1
1LA03	RB,long,aPDI_aBL,3
3SL03	aBL_ALA,short,light,3
5LP03	TMPyP,long,fotouczulacz,3
1LK05	RB,long,kontrola,5
3SP02	aBL_ALA,short,fotouczulacz,2
4LA02	NMB,long,aPDI_aBL,2
3SL01	aBL_ALA,short,light,1
5SP03	TMPyP,short,fotouczulacz,3
2LK02	aBL,long,kontrola,2
1SK01	RB,short,kontrola,1
4LA03	NMB,long,aPDI_aBL,3
3LP03	aBL_ALA,long,fotouczulacz,3
2LA02	aBL,long,aPDI_aBL,2
4SL02	NMB,short,light,2
4SA03	NMB,short,aPDI_aBL,3
""".strip()


def parse_sample_metadata():
    rows = []
    for line in SAMPLE_META_RAW.split("\n"):
        line = line.strip()
        if not line: continue
        sid, vals = line.split("\t")
        compound, duration, condition, rep = vals.split(",")
        rows.append(dict(sample_id=sid, compound=compound, duration=duration,
                         condition=condition, replicate=int(rep)))
    meta = pd.DataFrame(rows).set_index("sample_id")
    def classify(r):
        ctrl = r["condition"] == "kontrola"
        return f"{'Short' if r['duration']=='short' else 'Long'} {'control' if ctrl else 'treatment'}"
    meta["group"] = meta.apply(classify, axis=1)
    return meta


def parse_gtf_gene_names(gtf_path):
    id2name = {}
    pid = re.compile(r'gene_id "([^"]+)"')
    pnm = re.compile(r'gene_name "([^"]+)"')
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "gene": continue
            mi = pid.search(cols[8])
            mn = pnm.search(cols[8])
            if mi:
                id2name[mi.group(1)] = mn.group(1) if mn else mi.group(1)
    print(f"  GTF: {len(id2name)} gene mappings")
    return id2name


def load_de_gene_counts(deseq2_dir, padj_cutoff=0.05, duration_filter="all"):
    pattern = os.path.join(deseq2_dir, "*.xls")
    files = sorted(glob.glob(pattern))
    if not files:
        print(f"  WARNING: No DESeq2 .xls files in {deseq2_dir}")
        return {}, 0

    de_counts = Counter()
    files_used = 0
    for f in files:
        fname = os.path.basename(f)
        if duration_filter == "short" and "_long_" in fname: continue
        if duration_filter == "long" and "_short_" in fname: continue
        try:
            df = pd.read_csv(f, sep="\t")
        except Exception:
            continue
        if "padj" not in df.columns or "GeneID" not in df.columns:
            continue
        sig = df[df["padj"].notna() & (df["padj"] < padj_cutoff)]
        for gid in sig["GeneID"].dropna().astype(str):
            de_counts[gid] += 1
        files_used += 1

    n_de = sum(1 for v in de_counts.values() if v > 0)
    print(f"  DESeq2: {files_used} files (duration={duration_filter})")
    print(f"  Genes DE in >=1 comparison:  {n_de}")
    print(f"  Genes DE in >=5 comparisons: {sum(1 for v in de_counts.values() if v >= 5)}")
    return dict(de_counts), files_used


def load_rsem(rsem_dir, valid_samples, id2name=None):
    files = sorted(glob.glob(os.path.join(rsem_dir, "*.genes.results")))
    if not files: sys.exit(f"ERROR: No *.genes.results in {rsem_dir}")
    tpm_d, cnt_d, skipped = {}, {}, []
    for f in files:
        s = os.path.basename(f).replace(".genes.results", "")
        if s not in valid_samples:
            skipped.append(s); continue
        df = pd.read_csv(f, sep="\t").set_index("gene_id")
        tpm_d[s] = df["TPM"]
        cnt_d[s] = df["expected_count"]
    tpm = pd.DataFrame(tpm_d)
    cnt = pd.DataFrame(cnt_d)
    excl = {g for g in EXCLUDE_GENES if g in tpm.index}
    if id2name:
        excl |= {gid for gid in tpm.index
                 if EXCLUDE_NAME_RE.match(str(id2name.get(gid, "")))}
    excl = sorted(excl)
    tpm = tpm.drop(index=excl, errors="ignore")
    cnt = cnt.drop(index=excl, errors="ignore")
    print(f"  RSEM: {len(tpm.columns)} samples, {len(skipped)} skipped")
    print(f"  Removed {len(excl)} transposon/IS genes -> {len(tpm)} genes")
    return tpm, cnt


def filter_by_expression(tpm, cnt, min_tpm=10, min_count=10):
    mask = (tpm >= min_tpm).all(axis=1) & (cnt >= min_count).all(axis=1)
    filt = tpm[mask]
    print(f"\n-- Expression filter (TPM>={min_tpm}, count>={min_count} in ALL samples) --")
    print(f"   Passing: {len(filt)} / {len(tpm)}\n")
    return filt


def compute_cv(tpm):
    mu = tpm.mean(axis=1); sd = tpm.std(axis=1, ddof=1)
    return sd / mu, mu, sd

def compute_mfc(tpm):
    return tpm.max(axis=1) / tpm.min(axis=1).replace(0, np.nan)

def compute_genorm_m(tpm):
    log = np.log2(tpm.values + 1)
    ids = tpm.index.tolist(); n = len(ids)
    m = {}
    for i in range(n):
        diffs = log[i, :] - log
        sds = np.std(diffs, axis=1, ddof=1)
        m[ids[i]] = sds.sum() / (n - 1)
        if (i + 1) % 500 == 0:
            print(f"     geNorm: {i+1}/{n} genes...", flush=True)
    return pd.Series(m)

def compute_normfinder(tpm, meta):
    log_data = np.log2(tpm + 1)
    sg = meta.loc[meta.index.isin(log_data.columns), "group"]
    groups = sg.unique()
    gm_dict = {g: [s for s in sg[sg==g].index if s in log_data.columns] for g in groups}
    nf = {}
    for gene in log_data.index:
        expr = log_data.loc[gene]
        om = expr.mean()
        gms, gvs, gss = [], [], []
        for g in groups:
            mm = gm_dict[g]
            if len(mm) < 2: continue
            v = expr[mm]
            gms.append(v.mean()); gvs.append(v.var(ddof=1)); gss.append(len(mm))
        if len(gms) < 2:
            nf[gene] = expr.var(ddof=1); continue
        gms, gvs, gss = np.array(gms), np.array(gvs), np.array(gss)
        inter = max(np.var(gms - om, ddof=1) - np.average(gvs, weights=gss)/np.mean(gss), 0)
        nf[gene] = np.sqrt(inter + np.average(gvs, weights=gss))
    return pd.Series(nf)


def compute_group_mean_fc(tpm, meta):
    sg = meta.loc[meta.index.isin(tpm.columns), "group"]
    groups = sg.unique()
    group_masks = {g: [s for s in sg[sg == g].index if s in tpm.columns] for g in groups}
    # Remove empty groups
    group_masks = {g: m for g, m in group_masks.items() if len(m) >= 2}

    gmfc = {}
    for gene in tpm.index:
        g_means = [tpm.loc[gene, members].mean() for members in group_masks.values()]
        mn, mx = min(g_means), max(g_means)
        gmfc[gene] = mx / mn if mn > 0 else np.nan
    return pd.Series(gmfc)


def rank_all_genes(tpm, meta, de_counts, n_deseq, alpha=3.0, beta=3.0):
    print("-- Stability metrics --")
    cv, means, sds = compute_cv(tpm)
    mfc = compute_mfc(tpm)
    mfc_x_cv = mfc * cv
    gmfc = compute_group_mean_fc(tpm, meta)
    n_genes = len(cv)
    print(f"   CV, MFC, MFC*CV, GMFC for {n_genes} genes")

    print(f"   geNorm M for all {n_genes} genes...")
    m_vals = compute_genorm_m(tpm)
    print(f"   NormFinder for all {n_genes} genes...")
    nf_vals = compute_normfinder(tpm, meta)
    print(f"   Done\n")

    res = pd.DataFrame({
        "mean_TPM": means, "sd_TPM": sds, "CV": cv,
        "min_TPM": tpm.min(axis=1), "max_TPM": tpm.max(axis=1),
        "MFC": mfc, "MFC_x_CV": mfc_x_cv, "GMFC": gmfc,
    }, index=tpm.index)
    res.index.name = "gene_id"

    res["n_DE_comparisons"] = res.index.map(lambda x: de_counts.get(x, 0))
    n_files = max(n_deseq, 1)
    res["DE_fraction"] = res["n_DE_comparisons"] / n_files
    res["is_DE"] = res["n_DE_comparisons"] > 0
    res["M_value"] = m_vals
    res["NormFinder"] = nf_vals

    # Ranks among ALL genes (all have M_value and NormFinder)
    res["CV_rank"] = res["CV"].rank(method="min")
    res["MFC_x_CV_rank"] = res["MFC_x_CV"].rank(method="min")
    res["GMFC_rank"] = res["GMFC"].rank(method="min")
    res["M_rank"] = res["M_value"].rank(method="min")
    res["NormFinder_rank"] = res["NormFinder"].rank(method="min")

    res["composite_CV_M"] = np.sqrt(res["CV_rank"] * res["M_rank"])

    # Final score = composite × DE_penalty × GMFC^β
    # DE_penalty:  1 + α × n_DE/n_files  (penalizes DE status)
    # GMFC^β:      (max(group_mean) / min(group_mean))^β  (penalizes systematic shifts)
    # β=0 → ignore GMFC; β=1 → linear; β=3 → recommended
    # With β=3:  GMFC=1.05→×1.16  GMFC=1.10→×1.33  GMFC=1.20→×1.73  GMFC=1.30→×2.20
    res["DE_penalty"] = 1.0 + alpha * res["DE_fraction"]
    res["GMFC_penalty"] = res["GMFC"] ** beta
    res["penalized_score"] = res["composite_CV_M"] * res["DE_penalty"] * res["GMFC_penalty"]

    res = res.sort_values("penalized_score")
    res["final_rank"] = range(1, len(res) + 1)

    nde = (~res["is_DE"]).sum()
    de = res["is_DE"].sum()
    print(f"   Non-DE: {nde}  |  DE flagged: {de}  |  Total: {len(res)}")
    print(f"   DE penalty: alpha={alpha}, GMFC exponent: beta={beta}")
    print(f"   score = sqrt(CV_rank × M_rank) × (1 + {alpha} × n_DE/{n_files}) × GMFC^{beta}")
    return res


def add_gene_names(res, id2name):
    res = res.copy()
    res["gene_name"] = res.index.map(lambda x: id2name.get(x, ""))
    res["label"] = res.apply(
        lambda r: r["gene_name"] if r["gene_name"] and r["gene_name"] != r.name else r.name, axis=1)
    return res


def write_excel(res, path, n_deseq):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    wb = Workbook(); ws = wb.active; ws.title = "Reference Gene Candidates"
    cols = [
        ("gene_id","Gene ID",12), ("gene_name","Gene Name",14),
        ("final_rank","Rank",7), ("is_DE","Is DE?",8),
        ("n_DE_comparisons",f"DE in N/{n_deseq}",10),
        ("DE_fraction","DE frac",8),
        ("mean_TPM","Mean TPM",12), ("sd_TPM","SD TPM",10),
        ("min_TPM","Min TPM",10), ("max_TPM","Max TPM",10),
        ("CV","CV",10), ("CV_rank","CV Rank",10),
        ("MFC","MFC",10), ("MFC_x_CV","MFC x CV",10),
        ("MFC_x_CV_rank","MFCxCV Rank",12),
        ("GMFC","GMFC",10), ("GMFC_rank","GMFC Rank",10),
        ("M_value","geNorm M",10), ("M_rank","M Rank",10),
        ("composite_CV_M","sqrt(CVr x Mr)",14),
        ("NormFinder","NormFinder",12), ("NormFinder_rank","NF Rank",10),
        ("DE_penalty","DE penalty",10),
        ("GMFC_penalty","GMFC penalty",11),
        ("penalized_score","Final score",12),
    ]
    hf = Font(name="Arial",bold=True,size=10,color="FFFFFF")
    hfill = PatternFill("solid",fgColor="2166AC")
    ha = Alignment(horizontal="center",vertical="center",wrap_text=True)
    tb = Border(bottom=Side(style="thin",color="CCCCCC"),right=Side(style="thin",color="EEEEEE"))
    df_font = Font(name="Arial",size=9)
    f1 = PatternFill("solid",fgColor="C8E6C9")
    f10 = PatternFill("solid",fgColor="E8F5E9")
    f20 = PatternFill("solid",fgColor="FFFDE7")
    fde = PatternFill("solid",fgColor="FFEBEE")
    de_font = Font(name="Arial",size=9,bold=True,color="B71C1C")

    for ci,(key,label,w) in enumerate(cols,1):
        c = ws.cell(row=1,column=ci,value=label)
        c.font=hf; c.fill=hfill; c.alignment=ha
        ws.column_dimensions[get_column_letter(ci)].width=w
    ws.freeze_panes = "A2"

    for ri,(gid,row) in enumerate(res.iterrows(),2):
        is_de = bool(row.get("is_DE",False))
        rank = int(row["final_rank"])
        if is_de: fill = fde
        elif rank == 1: fill = f1
        elif rank <= 10: fill = f10
        elif rank <= 20: fill = f20
        else: fill = None

        for ci,(key,label,w) in enumerate(cols,1):
            if key == "gene_id": val = gid
            elif key == "is_DE": val = "YES" if is_de else "no"
            else: val = row.get(key,"")
            if isinstance(val,(float,np.floating)) and np.isnan(val): val = ""
            elif key in ("final_rank","CV_rank","MFC_x_CV_rank","M_rank","NormFinder_rank","GMFC_rank","n_DE_comparisons"):
                if val != "":
                    try: val = int(val)
                    except: pass
            c = ws.cell(row=ri,column=ci,value=val)
            c.font = de_font if (key=="is_DE" and is_de) else df_font
            c.border = tb
            if fill: c.fill = fill
            if key in ("CV","MFC_x_CV","M_value","NormFinder","composite_CV_M","penalized_score"):
                c.number_format = "0.0000"
            elif key in ("mean_TPM","sd_TPM","min_TPM","max_TPM","MFC","GMFC","DE_penalty","DE_fraction","GMFC_penalty"):
                c.number_format = "0.00"

    ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(res)+1}"
    wb.save(path)
    print(f"   Excel: {path} ({len(res)} genes)")


def plot_boxplots_pdf(res, tpm, meta, out_dir, n_top=20, dur="all"):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
        "font.size":9,"axes.linewidth":0.8,"figure.dpi":300,"pdf.fonttype":42,"ps.fonttype":42})
    n_top = min(n_top, len(res))
    if n_top == 0: print("  (no genes to plot)"); return
    genes = res.head(n_top).index.tolist()
    data = tpm.loc[genes]
    gc = {"Short control":"#2166ac","Long control":"#67a9cf",
          "Short treatment":"#b2182b","Long treatment":"#ef8a62"}
    sg = meta.loc[meta.index.isin(data.columns),"group"]
    present = [g for g in gc if g in sg.values]
    fw = max(12, n_top*0.65)
    fig, ax = plt.subplots(figsize=(fw, 6.5))
    pos = np.arange(1, n_top+1)
    bp = ax.boxplot([data.loc[g].values for g in genes], positions=pos, widths=0.55,
        patch_artist=True, showfliers=False, zorder=2,
        medianprops=dict(color="black",linewidth=1.2),
        whiskerprops=dict(color="grey",linewidth=0.8),
        capprops=dict(color="grey",linewidth=0.8),
        boxprops=dict(facecolor="#f0f0f0",edgecolor="grey",linewidth=0.8))
    for i, g in enumerate(genes):
        if res.loc[g, "is_DE"]:
            bp["boxes"][i].set_facecolor("#ffcdd2")
    rng = np.random.default_rng(42)
    for i, g in enumerate(genes):
        for s in data.columns:
            grp = sg.get(s)
            if grp is None: continue
            ax.scatter(pos[i]+rng.uniform(-0.18,0.18), data.loc[g,s],
                c=gc[grp], s=12, alpha=0.65, edgecolors="none", zorder=3, rasterized=True)
    xlabels = []
    for g in genes:
        nm = res.loc[g,"gene_name"]
        label = f"{nm} ({g})" if nm and nm != g else g
        nde = int(res.loc[g, "n_DE_comparisons"])
        if nde > 0: label += f" [DE:{nde}]"
        xlabels.append(label)
    ax.set_xticks(pos); ax.set_xticklabels(xlabels, rotation=55, ha="right", fontsize=7.5)
    ax.set_ylabel("TPM", fontsize=11)
    dur_str = {"all":"All Samples","short":"Short Exposure","long":"Long Exposure"}
    ax.set_title(f"Top {n_top} reference gene candidates (penalized score) - {dur_str.get(dur,dur)}",
        fontsize=12, fontweight="bold", pad=12)
    ax.set_xlim(0.3, n_top+0.7)
    for i, g in enumerate(genes):
        ax.text(pos[i], data.loc[g].max()*1.02, f"#{int(res.loc[g,'final_rank'])}",
            ha="center", va="bottom", fontsize=6, color="grey")
    leg = [Patch(facecolor=gc[g],edgecolor="none",label=g) for g in present]
    leg.append(Patch(facecolor="#ffcdd2",edgecolor="grey",linewidth=0.5,label="DE gene (box)"))
    ax.legend(handles=leg, loc="upper right", fontsize=7, framealpha=0.9, edgecolor="grey",
        title="Condition", title_fontsize=8)
    ax.yaxis.grid(True, linestyle="--", alpha=0.3, zorder=0); ax.set_axisbelow(True)
    plt.tight_layout()
    p = os.path.join(out_dir, "refgene_boxplots.pdf")
    fig.savefig(p, format="pdf", bbox_inches="tight"); plt.close(fig)
    print(f"   {p}")


def plot_overview_pdf(res, out_dir, n_top=20):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"sans-serif","font.size":9,"axes.linewidth":0.8,
        "figure.dpi":300,"pdf.fonttype":42,"ps.fonttype":42})
    nonde = res[~res["is_DE"]]; de = res[res["is_DE"]]
    n_top = min(n_top, len(nonde))
    top = nonde.head(n_top).index if n_top > 0 else pd.Index([])
    fig, axes = plt.subplots(1, 3, figsize=(21, 6))
    # A) CV vs TPM
    ax = axes[0]
    if len(de)>0:
        ax.scatter(np.log10(de["mean_TPM"]+1), de["CV"], alpha=0.08, s=6,
            c="#ffcdd2", rasterized=True, zorder=0, label="DE genes")
    ax.scatter(np.log10(nonde["mean_TPM"]+1), nonde["CV"], alpha=0.15, s=6,
        c="#ccc", rasterized=True, zorder=1, label="Non-DE")
    tm = nonde.index.isin(top)
    ax.scatter(np.log10(nonde.loc[tm,"mean_TPM"]+1), nonde.loc[tm,"CV"],
        alpha=0.9, s=35, c="#d7191c", zorder=5, label=f"Top {n_top}")
    for g in list(top)[:10]:
        ax.annotate(res.loc[g,"label"],(np.log10(res.loc[g,"mean_TPM"]+1),res.loc[g,"CV"]),
            fontsize=6, color="#d7191c", xytext=(5,3), textcoords="offset points")
    ax.set_xlabel("log10(mean TPM + 1)"); ax.set_ylabel("CV")
    ax.set_title("A) Expression vs CV", fontweight="bold")
    ax.legend(fontsize=7); ax.yaxis.grid(True,linestyle="--",alpha=0.3); ax.set_axisbelow(True)
    # B) CV rank vs M rank
    ax = axes[1]
    hm = nonde["M_rank"].notna()
    ax.scatter(nonde.loc[hm,"CV_rank"], nonde.loc[hm,"M_rank"], alpha=0.15, s=6,
        c="#ccc", rasterized=True, zorder=1)
    tmh = tm & hm
    if tmh.any():
        ax.scatter(nonde.loc[tmh,"CV_rank"], nonde.loc[tmh,"M_rank"],
            alpha=0.9, s=35, c="#d7191c", zorder=5, label=f"Top {n_top}")
        for g in nonde.loc[tmh].index[:10]:
            ax.annotate(res.loc[g,"label"],(nonde.loc[g,"CV_rank"],nonde.loc[g,"M_rank"]),
                fontsize=6, color="#d7191c", xytext=(5,3), textcoords="offset points")
    ax.set_xlabel("CV Rank"); ax.set_ylabel("geNorm M Rank")
    ax.set_title("B) CV Rank vs M Rank", fontweight="bold")
    ax.legend(fontsize=8); ax.yaxis.grid(True,linestyle="--",alpha=0.3); ax.set_axisbelow(True)
    # C) NormFinder vs composite
    ax = axes[2]
    hn = nonde["NormFinder_rank"].notna()
    ax.scatter(nonde.loc[hn,"composite_CV_M"], nonde.loc[hn,"NormFinder"], alpha=0.15, s=6,
        c="#ccc", rasterized=True, zorder=1)
    tnh = tm & hn
    if tnh.any():
        ax.scatter(nonde.loc[tnh,"composite_CV_M"], nonde.loc[tnh,"NormFinder"],
            alpha=0.9, s=35, c="#d7191c", zorder=5, label=f"Top {n_top}")
        for g in nonde.loc[tnh].index[:10]:
            ax.annotate(res.loc[g,"label"],(nonde.loc[g,"composite_CV_M"],nonde.loc[g,"NormFinder"]),
                fontsize=6, color="#d7191c", xytext=(5,3), textcoords="offset points")
    ax.set_xlabel("sqrt(CV_rank x M_rank)"); ax.set_ylabel("NormFinder stability")
    ax.set_title("C) Composite vs NormFinder", fontweight="bold")
    ax.legend(fontsize=8); ax.yaxis.grid(True,linestyle="--",alpha=0.3); ax.set_axisbelow(True)
    plt.tight_layout()
    p = os.path.join(out_dir, "refgene_overview.pdf")
    fig.savefig(p, format="pdf", bbox_inches="tight"); plt.close(fig)
    print(f"   {p}")


def generate_html_report(res, tpm, meta, output_path, duration, alpha, beta, n_deseq):
    """Generate a self-contained interactive HTML report."""
    import json

    # Prepare table data as list of dicts
    table_cols = [
        "final_rank","gene_name","mean_TPM","CV","MFC","MFC_x_CV","GMFC",
        "M_value","composite_CV_M","NormFinder",
        "n_DE_comparisons","DE_fraction","DE_penalty","GMFC_penalty","penalized_score",
        "sd_TPM","min_TPM","max_TPM","CV_rank","M_rank","NormFinder_rank","MFC_x_CV_rank","GMFC_rank"
    ]
    table_data = []
    for gid, row in res.iterrows():
        d = {"gene_id": gid}
        for c in table_cols:
            v = row.get(c, "")
            if isinstance(v, (float, np.floating)):
                d[c] = None if np.isnan(v) else round(float(v), 4)
            elif isinstance(v, (int, np.integer)):
                d[c] = int(v)
            elif isinstance(v, (bool, np.bool_)):
                d[c] = bool(v)
            else:
                d[c] = str(v) if v != "" else ""
        table_data.append(d)

    # Prepare TPM matrix for plotly (only genes in results)
    tpm_sub = tpm.loc[tpm.index.isin(res.index)]
    tpm_json = {}
    for gid in tpm_sub.index:
        tpm_json[gid] = {s: round(float(v), 2) for s, v in tpm_sub.loc[gid].items()}

    # Sample metadata
    meta_json = {}
    for sid, row in meta.iterrows():
        if sid in tpm.columns:
            meta_json[sid] = {"group": row["group"], "compound": row["compound"],
                              "condition": row["condition"], "duration": row["duration"]}

    dur_label = {"all":"All Samples","short":"Short Exposure","long":"Long Exposure"}.get(duration, duration)
    n_genes = len(res)
    n_nonde = int((~res["is_DE"]).sum())

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Reference Gene Candidates — {dur_label}</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<style>
@import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=Source+Sans+3:wght@300;400;600;700&display=swap');
*{{margin:0;padding:0;box-sizing:border-box}}
:root{{
  --bg:#f7f8fa;--surface:#ffffff;--surface2:#f0f1f5;--surface3:#e4e6ed;
  --text:#1e2130;--text2:#6b7085;--accent:#2563eb;--accent2:#1d4ed8;
  --green:#16a34a;--red:#dc2626;--yellow:#ca8a04;--orange:#ea580c;
  --border:#d8dae3;
}}
body{{font-family:'Source Sans 3',system-ui,sans-serif;background:var(--bg);color:var(--text);line-height:1.5}}
.header{{background:linear-gradient(135deg,#eef1f8 0%,#f7f8fa 100%);
  border-bottom:1px solid var(--border);padding:28px 32px 24px}}
.header h1{{font-size:22px;font-weight:700;letter-spacing:-0.3px;margin-bottom:4px}}
.header .sub{{color:var(--text2);font-size:13px;font-family:'IBM Plex Mono',monospace}}
.stats{{display:flex;gap:24px;margin-top:16px;flex-wrap:wrap}}
.stat{{background:var(--surface);border:1px solid var(--border);border-radius:8px;padding:12px 18px;min-width:120px}}
.stat .val{{font-size:20px;font-weight:700;color:var(--accent);font-family:'IBM Plex Mono',monospace}}
.stat .lbl{{font-size:11px;color:var(--text2);text-transform:uppercase;letter-spacing:0.8px;margin-top:2px}}
.controls{{padding:16px 32px;display:flex;gap:12px;align-items:center;flex-wrap:wrap;
  background:var(--surface);border-bottom:1px solid var(--border)}}
.search{{background:var(--surface2);border:1px solid var(--border);border-radius:6px;
  padding:8px 14px;color:var(--text);font-size:14px;width:280px;outline:none;
  font-family:'IBM Plex Mono',monospace}}
.search:focus{{border-color:var(--accent)}}
.search::placeholder{{color:var(--text2)}}
.toggle{{background:var(--surface2);border:1px solid var(--border);border-radius:6px;
  padding:8px 14px;color:var(--text2);font-size:13px;cursor:pointer;transition:all .15s}}
.toggle:hover,.toggle.active{{background:var(--accent2);color:#fff;border-color:var(--accent2)}}
.info-text{{color:var(--text2);font-size:12px;margin-left:auto;font-family:'IBM Plex Mono',monospace}}
.table-wrap{{overflow-x:auto;padding:0 16px 32px}}
table{{width:100%;border-collapse:collapse;font-size:13px;margin-top:0}}
thead{{position:sticky;top:0;z-index:10}}
th{{background:#eceef3;color:var(--text2);font-weight:600;font-size:11px;
  text-transform:uppercase;letter-spacing:0.6px;padding:10px 10px;text-align:left;
  border-bottom:2px solid var(--accent);cursor:pointer;user-select:none;white-space:nowrap}}
th:hover{{color:var(--accent)}}
th .arrow{{font-size:10px;margin-left:3px;opacity:0.4}}
th.sorted .arrow{{opacity:1;color:var(--accent)}}
td{{padding:8px 10px;border-bottom:1px solid var(--border);font-family:'IBM Plex Mono',monospace;
  font-size:12px;white-space:nowrap}}
tr{{cursor:pointer;transition:background .1s}}
tr:hover{{background:var(--surface2)}}
tr.de-row{{background:rgba(220,38,38,0.05)}}
tr.de-row:hover{{background:rgba(220,38,38,0.10)}}
tr.top10{{background:rgba(22,163,74,0.05)}}
tr.top10:hover{{background:rgba(22,163,74,0.10)}}
.de-badge{{background:var(--red);color:#fff;font-size:10px;padding:1px 6px;border-radius:3px;font-weight:600}}
.ok-badge{{color:var(--green);font-size:11px}}
.rank-cell{{font-weight:700;color:var(--accent)}}
/* Modal */
.modal-overlay{{display:none;position:fixed;inset:0;background:rgba(0,0,0,0.35);z-index:1000;
  backdrop-filter:blur(4px);justify-content:center;align-items:center}}
.modal-overlay.open{{display:flex}}
.modal{{background:var(--surface);border:1px solid var(--border);border-radius:12px;
  width:min(95vw,960px);max-height:90vh;overflow-y:auto;box-shadow:0 25px 60px rgba(0,0,0,0.18)}}
.modal-head{{display:flex;justify-content:space-between;align-items:center;
  padding:20px 24px;border-bottom:1px solid var(--border)}}
.modal-head h2{{font-size:18px;font-weight:700}}
.modal-head .close{{background:none;border:none;color:var(--text2);font-size:24px;
  cursor:pointer;padding:4px 8px;border-radius:4px}}
.modal-head .close:hover{{color:var(--text);background:var(--surface3)}}
.modal-body{{padding:20px 24px}}
.modal-stats{{display:flex;gap:16px;flex-wrap:wrap;margin-bottom:16px}}
.modal-stat{{background:var(--surface2);border-radius:6px;padding:8px 14px;font-size:12px}}
.modal-stat .mv{{font-weight:700;color:var(--accent);font-family:'IBM Plex Mono',monospace}}
#plotDiv{{width:100%;height:420px}}
</style>
</head>
<body>

<div class="header">
  <h1>Reference gene candidates</h1>
  <div class="sub">E. coli K12 — {dur_label} — α={alpha}, β={beta} — {n_deseq} DESeq2 comparisons</div>
  <div class="stats">
    <div class="stat"><div class="val">{n_genes}</div><div class="lbl">Total genes</div></div>
    <div class="stat"><div class="val">{n_nonde}</div><div class="lbl">Non-DE</div></div>
    <div class="stat"><div class="val">{n_genes - n_nonde}</div><div class="lbl">DE flagged</div></div>
    <div class="stat"><div class="val">{len(tpm.columns)}</div><div class="lbl">Samples</div></div>
  </div>
</div>

<div class="controls">
  <input type="text" class="search" id="searchBox" placeholder="Search gene ID or name...">
  <button class="toggle" id="toggleDE" onclick="toggleDEFilter()">Hide DE genes</button>
  <button class="toggle" id="toggleCols" onclick="toggleExtraCols()">Show all columns</button>
  <span class="info-text" id="rowCount">{n_genes} genes</span>
</div>

<div class="table-wrap">
<table id="geneTable">
<thead><tr id="headerRow"></tr></thead>
<tbody id="tableBody"></tbody>
</table>
</div>

<div class="modal-overlay" id="modalOverlay" onclick="closeModal(event)">
<div class="modal" onclick="event.stopPropagation()">
  <div class="modal-head">
    <h2 id="modalTitle">Gene</h2>
    <button class="close" onclick="closeModal()">&times;</button>
  </div>
  <div class="modal-body">
    <div class="modal-stats" id="modalStats"></div>
    <div id="plotDiv"></div>
  </div>
</div>
</div>

<script>
const DATA = {json.dumps(table_data)};
const TPM = {json.dumps(tpm_json)};
const META = {json.dumps(meta_json)};

const mainCols = [
  {{k:"final_rank",l:"Rank",fmt:"int"}},
  {{k:"gene_id",l:"Gene ID",fmt:"str"}},
  {{k:"gene_name",l:"Gene Name",fmt:"str"}},
  {{k:"mean_TPM",l:"Mean TPM",fmt:"f2"}},
  {{k:"CV",l:"CV",fmt:"f4"}},
  {{k:"MFC",l:"MFC",fmt:"f2"}},
  {{k:"MFC_x_CV",l:"MFC×CV",fmt:"f4"}},
  {{k:"GMFC",l:"GMFC",fmt:"f2"}},
  {{k:"M_value",l:"geNorm M",fmt:"f4"}},
  {{k:"NormFinder",l:"NormFinder",fmt:"f4"}},
  {{k:"composite_CV_M",l:"√(CVr×Mr)",fmt:"f2"}},
  {{k:"n_DE_comparisons",l:"DE N/{n_deseq}",fmt:"int"}},
  {{k:"DE_penalty",l:"DE pen.",fmt:"f2"}},
  {{k:"GMFC_penalty",l:"GMFC pen.",fmt:"f2"}},
  {{k:"penalized_score",l:"Final score",fmt:"f2"}},
];
const extraCols = [
  {{k:"sd_TPM",l:"SD TPM",fmt:"f2"}},
  {{k:"min_TPM",l:"Min TPM",fmt:"f2"}},
  {{k:"max_TPM",l:"Max TPM",fmt:"f2"}},
  {{k:"CV_rank",l:"CV Rank",fmt:"int"}},
  {{k:"MFC_x_CV_rank",l:"MFC×CV Rank",fmt:"int"}},
  {{k:"GMFC_rank",l:"GMFC Rank",fmt:"int"}},
  {{k:"M_rank",l:"M Rank",fmt:"int"}},
  {{k:"NormFinder_rank",l:"NF Rank",fmt:"int"}},
  {{k:"DE_fraction",l:"DE frac",fmt:"f2"}},
];

let showExtra = false;
let hideDe = false;
let sortCol = "penalized_score";
let sortAsc = true;

function getCols() {{ return showExtra ? mainCols.concat(extraCols) : mainCols; }}

function fmtVal(v, fmt) {{
  if (v === null || v === undefined || v === "") return '<span style="color:var(--text2)">—</span>';
  if (fmt === "int") return Math.round(v).toString();
  if (fmt === "f2") return Number(v).toFixed(2);
  if (fmt === "f4") return Number(v).toFixed(4);
  return String(v);
}}

function buildHeader() {{
  const cols = getCols();
  const tr = document.getElementById("headerRow");
  tr.innerHTML = "";
  cols.forEach(c => {{
    const th = document.createElement("th");
    const isSorted = sortCol === c.k;
    th.className = isSorted ? "sorted" : "";
    const arrow = isSorted ? (sortAsc ? "▲" : "▼") : "▲";
    th.innerHTML = c.l + ' <span class="arrow">' + arrow + '</span>';
    th.onclick = () => {{ sortCol = c.k; if(isSorted) sortAsc = !sortAsc; else sortAsc = true; render(); }};
    tr.appendChild(th);
  }});
}}

function render() {{
  const q = document.getElementById("searchBox").value.toLowerCase();
  let rows = DATA.filter(d => {{
    if (hideDe && d.n_DE_comparisons > 0) return false;
    if (q) {{
      return d.gene_id.toLowerCase().includes(q) || (d.gene_name || "").toLowerCase().includes(q);
    }}
    return true;
  }});
  rows.sort((a, b) => {{
    let va = a[sortCol], vb = b[sortCol];
    if (va === null || va === "") va = 1e9;
    if (vb === null || vb === "") vb = 1e9;
    if (typeof va === "string") return sortAsc ? va.localeCompare(vb) : vb.localeCompare(va);
    return sortAsc ? va - vb : vb - va;
  }});

  const cols = getCols();
  const tbody = document.getElementById("tableBody");
  tbody.innerHTML = "";
  rows.forEach(d => {{
    const tr = document.createElement("tr");
    const isDe = d.n_DE_comparisons > 0;
    const isTop = d.final_rank <= 10 && !isDe;
    if (isDe) tr.className = "de-row";
    else if (isTop) tr.className = "top10";
    tr.onclick = () => openModal(d.gene_id);

    cols.forEach(c => {{
      const td = document.createElement("td");
      if (c.k === "final_rank") {{
        td.className = "rank-cell";
        td.textContent = d.final_rank;
      }} else if (c.k === "n_DE_comparisons") {{
        if (d.n_DE_comparisons > 0) {{
          td.innerHTML = '<span class="de-badge">' + d.n_DE_comparisons + '</span>';
        }} else {{
          td.innerHTML = '<span class="ok-badge">✓</span>';
        }}
      }} else {{
        td.innerHTML = fmtVal(d[c.k], c.fmt);
      }}
      tr.appendChild(td);
    }});
    tbody.appendChild(tr);
  }});
  document.getElementById("rowCount").textContent = rows.length + " genes";
  buildHeader();
}}

function toggleDEFilter() {{
  hideDe = !hideDe;
  document.getElementById("toggleDE").classList.toggle("active", hideDe);
  document.getElementById("toggleDE").textContent = hideDe ? "Show DE genes" : "Hide DE genes";
  render();
}}

function toggleExtraCols() {{
  showExtra = !showExtra;
  document.getElementById("toggleCols").classList.toggle("active", showExtra);
  document.getElementById("toggleCols").textContent = showExtra ? "Hide extra columns" : "Show all columns";
  render();
}}

document.getElementById("searchBox").addEventListener("input", render);

// ── Modal + Plotly boxplot ──────────────────────────────────────────────

const GROUP_COLORS = {{
  "Short control":"#2166ac","Long control":"#67a9cf",
  "Short treatment":"#d73027","Long treatment":"#fc8d59"
}};
const GROUP_ORDER = ["Short control","Long control","Short treatment","Long treatment"];

function openModal(geneId) {{
  const d = DATA.find(r => r.gene_id === geneId);
  if (!d) return;
  const nm = d.gene_name && d.gene_name !== geneId ? d.gene_name + " (" + geneId + ")" : geneId;
  document.getElementById("modalTitle").textContent = nm;

  // Stats
  const st = document.getElementById("modalStats");
  const items = [
    ["Rank", d.final_rank], ["Mean TPM", d.mean_TPM?.toFixed(1)],
    ["CV", d.CV?.toFixed(4)], ["MFC", d.MFC?.toFixed(2)],
    ["GMFC", d.GMFC?.toFixed(2)],
    ["geNorm M", d.M_value?.toFixed(4)], ["NormFinder", d.NormFinder?.toFixed(4)],
    ["DE in", d.n_DE_comparisons + "/{n_deseq}"], ["Score", d.penalized_score?.toFixed(2)]
  ];
  st.innerHTML = items.map(([l,v]) =>
    '<div class="modal-stat">' + l + ': <span class="mv">' + (v ?? "—") + '</span></div>'
  ).join("");

  // Plotly
  const tpmRow = TPM[geneId];
  if (!tpmRow) return;

  const traces = [];
  GROUP_ORDER.forEach(grp => {{
    const samples = Object.keys(META).filter(s => META[s].group === grp && tpmRow[s] !== undefined);
    if (samples.length === 0) return;
    const vals = samples.map(s => tpmRow[s]);
    const labels = samples.map(s => s + " (" + META[s].compound + ", " + META[s].condition + ")");

    traces.push({{
      type: "box",
      y: vals,
      name: grp,
      marker: {{ color: GROUP_COLORS[grp], size: 5 }},
      boxpoints: "all",
      jitter: 0.4,
      pointpos: 0,
      text: labels,
      hovertemplate: "%{{text}}<br>TPM: %{{y:.1f}}<extra></extra>",
      line: {{ width: 1.5 }},
      fillcolor: GROUP_COLORS[grp] + "30",
    }});
  }});

  const layout = {{
    paper_bgcolor: "#ffffff",
    plot_bgcolor: "#f7f8fa",
    font: {{ family: "IBM Plex Mono, monospace", color: "#1e2130", size: 11 }},
    title: {{ text: "Expression of " + nm + " across conditions", font: {{ size: 14 }} }},
    yaxis: {{ title: "TPM", gridcolor: "#e4e6ed", zerolinecolor: "#d8dae3" }},
    xaxis: {{ gridcolor: "#e4e6ed" }},
    showlegend: true,
    legend: {{ orientation: "h", y: -0.15, x: 0.5, xanchor: "center",
              font: {{ size: 11 }} }},
    margin: {{ t: 50, b: 80, l: 60, r: 20 }},
  }};

  Plotly.newPlot("plotDiv", traces, layout, {{ responsive: true, displayModeBar: true,
    modeBarButtonsToRemove: ["lasso2d","select2d"] }});

  document.getElementById("modalOverlay").classList.add("open");
  document.body.style.overflow = "hidden";
}}

function closeModal(e) {{
  if (e && e.target !== document.getElementById("modalOverlay")) return;
  document.getElementById("modalOverlay").classList.remove("open");
  document.body.style.overflow = "";
  Plotly.purge("plotDiv");
}}

document.addEventListener("keydown", e => {{ if (e.key === "Escape") closeModal(); }});

// Initial render
render();
</script>
</body>
</html>"""

    with open(output_path, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"   HTML: {output_path} ({n_genes} genes)")


def main():
    ap = argparse.ArgumentParser(description="Reference gene selection v4")
    ap.add_argument("rsem_dir")
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--deseq2-dir", required=True)
    ap.add_argument("--padj", type=float, default=0.05)
    ap.add_argument("--duration", choices=["all","short","long"], default="all")
    ap.add_argument("--alpha", type=float, default=3.0,
                    help="DE penalty weight (default: 3)")
    ap.add_argument("--beta", type=float, default=3.0,
                    help="GMFC exponent. score = composite × DE_pen × GMFC^beta. "
                         "0=ignore GMFC, 1=linear (v4 default), 3=recommended, 5=harsh")
    ap.add_argument("--min-tpm", type=float, default=10)
    ap.add_argument("--min-count", type=float, default=10)
    ap.add_argument("--top-report", type=int, default=50)
    ap.add_argument("--output-dir", default=None)
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    if args.output_dir is None:
        args.output_dir = os.path.join(args.rsem_dir, "refgene_v4")
    os.makedirs(args.output_dir, exist_ok=True)

    meta = parse_sample_metadata()
    if args.duration != "all":
        meta = meta[meta["duration"] == args.duration]
    valid = set(meta.index)

    print("="*120)
    print(f"  REFERENCE GENE SELECTION v4  |  duration={args.duration}  |  padj<{args.padj}  |  alpha={args.alpha}  |  beta={args.beta}")
    print("="*120)
    gc = meta["group"].value_counts()
    for g in ["Short control","Long control","Short treatment","Long treatment"]:
        if gc.get(g,0) > 0: print(f"    {g}: {gc[g]} samples")
    print()

    print("-- GTF --")
    id2name = parse_gtf_gene_names(args.gtf)
    print("\n-- DESeq2 --")
    de_counts, n_deseq = load_de_gene_counts(args.deseq2_dir, args.padj, args.duration)
    print("\n-- RSEM --")
    tpm, cnt = load_rsem(args.rsem_dir, valid, id2name)
    filt = filter_by_expression(tpm, cnt, args.min_tpm, args.min_count)
    if len(filt) == 0: sys.exit("ERROR: No genes passed expression filters.")

    res = rank_all_genes(filt, meta, de_counts, n_deseq, args.alpha, args.beta)
    res = add_gene_names(res, id2name)

    nonde = res[~res["is_DE"]]
    display = ["final_rank","gene_name","mean_TPM","CV","MFC","MFC_x_CV","GMFC",
               "M_value","composite_CV_M","NormFinder",
               "n_DE_comparisons","DE_penalty","GMFC_penalty","penalized_score"]
    pd.set_option("display.width",200); pd.set_option("display.max_colwidth",20)
    pd.set_option("display.float_format", lambda x: f"{x:.4f}" if abs(x)<100 else f"{x:.1f}")

    n_show = min(args.top_report, len(res))
    print(f"\n{'='*120}")
    print(f"  TOP {n_show} CANDIDATES by penalized score  (alpha={args.alpha}, non-DE: {len(nonde)}, DE: {len(res)-len(nonde)})")
    print(f"{'='*120}")
    print(res.head(n_show)[display].to_string())
    print()

    sfx = f"_{args.duration}" if args.duration != "all" else ""
    csv_p = os.path.join(args.output_dir, f"reference_gene_candidates{sfx}.csv")
    res.to_csv(csv_p, float_format="%.4f")
    print(f"   CSV: {csv_p} ({len(res)} genes)")
    xlsx_p = os.path.join(args.output_dir, f"reference_gene_candidates{sfx}.xlsx")
    write_excel(res, xlsx_p, n_deseq)

    if not args.no_plots:
        print("\n-- Plots --")
        plot_boxplots_pdf(res, tpm, meta, args.output_dir, n_top=20, dur=args.duration)
        plot_overview_pdf(res, args.output_dir, n_top=20)

    # HTML interactive report
    html_p = os.path.join(args.output_dir, f"reference_gene_report{sfx}.html")
    generate_html_report(res, tpm, meta, html_p, args.duration, args.alpha, args.beta, n_deseq)

    print(f"\n{'='*120}")
    print("  SUMMARY")
    print(f"{'='*120}")
    for i,(g,r) in enumerate(res.head(10).iterrows(),1):
        nm = f" ({r['gene_name']})" if r["gene_name"] and r["gene_name"]!=g else ""
        nf = f"  NF={r['NormFinder']:.4f}" if pd.notna(r['NormFinder']) else ""
        de_str = f"  DE={int(r['n_DE_comparisons'])}/{n_deseq}" if r['n_DE_comparisons']>0 else ""
        print(f"  {i:2d}. {g}{nm:14s}  CV={r['CV']:.4f}  MFC={r['MFC']:.2f}  "
              f"GMFC={r['GMFC']:.2f}  M={r['M_value']:.4f}{nf}  score={r['penalized_score']:.2f}{de_str}")
    print(f"\n  Duration: {args.duration}  |  Samples: {len(tpm.columns)}  |  alpha={args.alpha}  |  beta={args.beta}")
    print(f"  Expression filter passed: {len(filt)}")
    print(f"  Non-DE: {len(nonde)}  |  DE flagged: {len(res)-len(nonde)}  |  Total in output: {len(res)}")
    print(f"  Output: {args.output_dir}\n")

if __name__ == "__main__":
    main()
