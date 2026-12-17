#!/usr/bin/env python3
"""
Generate the SIMULATED example dataset shipped with RefGene Ranker.

Nothing here is measured data. Counts are drawn from a gamma-Poisson model
for 600 synthetic genes in 16 samples (4 controls, 3 treatments x 4), and the
"differential expression" tables are Welch t-tests on log2 CPM with
Benjamini-Hochberg adjustment, formatted like DESeq2 output so that the
input parser can be tried out.

    python example/make_example_data.py
"""

import os

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261207)

conditions = ["control", "treatA", "treatB", "treatC"]
samples = [f"{c}_{i}" for c in conditions for i in range(1, 5)]
cond_of = {s: s.rsplit("_", 1)[0] for s in samples}

n_stable, n_resp, n_noisy, n_low, n_is = 320, 150, 75, 49, 6
n = n_stable + n_resp + n_noisy + n_low + n_is
ids = [f"SYN{i:04d}" for i in range(1, n + 1)]
names = [f"syn{chr(65 + (i // 26) % 26)}{chr(65 + i % 26)}{i % 7}" for i in range(n)]
kind = (["stable"] * n_stable + ["responsive"] * n_resp + ["noisy"] * n_noisy +
        ["low"] * n_low + ["IS"] * n_is)
for k in range(n_is):
    names[n - n_is + k] = f"insX-{k + 1}"

length = rng.integers(300, 3000, n)
base = np.exp(rng.normal(4.6, 1.1, n))            # expression rate per kb
base[np.array(kind) == "low"] = np.exp(rng.normal(0.8, 0.6, n_low))
base[np.array(kind) == "IS"] = 60.0
bcv = np.where(np.array(kind) == "noisy", rng.uniform(0.45, 0.9, n), rng.uniform(0.08, 0.25, n))
bcv[np.array(kind) == "IS"] = 0.0

# treatment effects (log2 fold change vs control) for responsive genes
lfc = {c: np.zeros(n) for c in conditions}
resp = np.where(np.array(kind) == "responsive")[0]
for c in conditions[1:]:
    hit = rng.random(len(resp)) < 0.6
    lfc[c][resp[hit]] = rng.choice([-1, 1], hit.sum()) * rng.uniform(0.6, 3.0, hit.sum())
# stable genes carry small, treatment-wide shifts
shift = rng.normal(0, 0.12, n)
for c in conditions[1:]:
    lfc[c][np.array(kind) == "stable"] += shift[np.array(kind) == "stable"]

depth = rng.uniform(0.7, 1.4, len(samples)) * 6e6
counts = np.zeros((n, len(samples)), dtype=int)
for j, s in enumerate(samples):
    mu = base * (length / 1000.0) * 2.0 ** lfc[cond_of[s]]
    shape = np.where(bcv > 0, 1.0 / np.maximum(bcv, 1e-9) ** 2, 1e9)
    lam = np.where(bcv > 0, rng.gamma(shape, mu / shape), mu)
    lam = lam / lam.sum() * depth[j]
    counts[:, j] = rng.poisson(lam)
is_rows = np.where(np.array(kind) == "IS")[0]
counts[is_rows, :] = counts[is_rows[0], :]        # multi-mapping artefact: identical rows

cnt = pd.DataFrame(counts, index=ids, columns=samples)
cnt.index.name = "gene_id"
out = cnt.copy()
out.insert(0, "length", length)
out.insert(0, "gene_name", names)
out.to_csv(os.path.join(HERE, "example_counts.tsv"), sep="\t")

rate = cnt.div(length, axis=0)
tpm = rate / rate.sum(axis=0) * 1e6
t = tpm.round(3)
t.insert(0, "gene_name", names)
t.to_csv(os.path.join(HERE, "example_tpm.tsv"), sep="\t")

sheet = pd.DataFrame({"sample": samples,
                      "group": ["control" if cond_of[s] == "control" else "treated" for s in samples],
                      "condition": [cond_of[s] for s in samples]})
sheet.to_csv(os.path.join(HERE, "example_samples.tsv"), sep="\t", index=False)

with open(os.path.join(HERE, "example_exclude_ids.txt"), "w") as fh:
    fh.write("# simulated multi-copy insertion-sequence genes\n")
    fh.write("\n".join(ids[i] for i in is_rows) + "\n")

cpm = np.log2(cnt / cnt.sum(axis=0) * 1e6 + 1)
os.makedirs(os.path.join(HERE, "de"), exist_ok=True)
ctrl = [s for s in samples if cond_of[s] == "control"]
for c in conditions[1:]:
    trt = [s for s in samples if cond_of[s] == c]
    tstat, p = stats.ttest_ind(cpm[trt], cpm[ctrl], axis=1, equal_var=False)
    p = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(p)
    adj = np.empty(n)
    adj[order] = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    de = pd.DataFrame({
        "gene_name": names, "GeneID": ids,
        "baseMean": cnt[trt + ctrl].mean(axis=1).round(2).values,
        "log2FoldChange": (cpm[trt].mean(axis=1) - cpm[ctrl].mean(axis=1)).round(4).values,
        "pvalue": p, "padj": np.minimum(adj, 1.0)})
    de = de.sort_values("pvalue")
    de.to_csv(os.path.join(HERE, "de", f"{c}_vs_control.tsv"), sep="\t", index=False,
              float_format="%.4g")
    print(c, "significant:", int((de["padj"] < 0.05).sum()))
print("genes:", n, "samples:", len(samples))
