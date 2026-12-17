"""Compare two ranking tables produced by refgene_ranker.py and/or the browser core."""
import sys
import numpy as np
import pandas as pd

a = pd.read_csv(sys.argv[1]).set_index("gene_id")
b = pd.read_csv(sys.argv[2]).set_index("gene_id")
assert set(a.index) == set(b.index), "different gene sets"
b = b.loc[a.index]
worst = 0.0
for col in ["CV", "pairwise_stability", "rank_score", "GMFC", "GMFC_penalty", "DE_penalty",
            "final_score", "group_aware_SD", "mean_expr"]:
    x, y = a[col].astype(float).values, b[col].astype(float).values
    rel = np.nanmax(np.abs(x - y) / np.maximum(np.abs(x), 1e-12))
    worst = max(worst, rel)
    print(f"  {col:20s} max relative difference {rel:.1e}")
for col in ["rank", "CV_rank", "pairwise_rank", "n_DE"]:
    same = (a[col].values == b[col].values).all()
    print(f"  {col:20s} identical: {same}")
    assert same, f"{col} differs"
assert worst < 1e-4, "numeric columns differ"
print(f"OK - {len(a)} genes, identical ranks")
