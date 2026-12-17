#!/usr/bin/env python3
"""
Merge per-sample RSEM output (*.genes.results) into the two tables that
refgene_ranker.py and the browser tool take as input:

    <out>_tpm.tsv              TPM, genes x samples
    <out>_expected_count.tsv   expected counts, genes x samples

Usage
-----
    python scripts/rsem_to_matrix.py /path/to/rsem_dir --out mydata \\
        [--samples samples.tsv] [--gtf annotation.gtf]

--samples  keep only the samples listed in the first column of this table
--gtf      add a gene_name column taken from the GTF 'gene' records
"""

import argparse
import glob
import os
import re
import sys

import pandas as pd


def gtf_names(path):
    pid, pnm = re.compile(r'gene_id "([^"]+)"'), re.compile(r'gene_name "([^"]+)"')
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            mi, mn = pid.search(cols[8]), pnm.search(cols[8])
            if mi and mn:
                out[mi.group(1)] = mn.group(1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rsem_dir")
    ap.add_argument("--out", default="rsem", help="Output prefix.")
    ap.add_argument("--samples", help="Table whose first column lists the samples to keep.")
    ap.add_argument("--gtf", help="GTF file for gene names.")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.rsem_dir, "*.genes.results")))
    if not files:
        sys.exit(f"ERROR: no *.genes.results files in {args.rsem_dir}")
    wanted = None
    if args.samples:
        sheet = pd.read_csv(args.samples, sep=None, engine="python", dtype=str)
        wanted = list(sheet.iloc[:, 0].str.strip())

    tpm, cnt = {}, {}
    for f in files:
        sample = os.path.basename(f)[:-len(".genes.results")]
        if wanted is not None and sample not in wanted:
            continue
        df = pd.read_csv(f, sep="\t").set_index("gene_id")
        tpm[sample], cnt[sample] = df["TPM"], df["expected_count"]
    if not tpm:
        sys.exit("ERROR: none of the requested samples were found.")
    if wanted is not None:
        missing = [s for s in wanted if s not in tpm]
        if missing:
            sys.exit(f"ERROR: no RSEM file for: {', '.join(missing)}")
        order = wanted
    else:
        order = sorted(tpm)

    names = gtf_names(args.gtf) if args.gtf else None
    for label, data in (("tpm", tpm), ("expected_count", cnt)):
        mat = pd.DataFrame(data)[order]
        mat.index.name = "gene_id"
        if names is not None:
            mat.insert(0, "gene_name", [names.get(g, "") for g in mat.index])
        path = f"{args.out}_{label}.tsv"
        mat.to_csv(path, sep="\t")
        print(f"Wrote {path}  ({mat.shape[0]} genes x {len(order)} samples)")


if __name__ == "__main__":
    main()
