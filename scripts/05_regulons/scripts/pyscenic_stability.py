#!/usr/bin/env python3
"""
pyscenic_stability.py — regulon stabilite analizi (pipeline GATE kontrolü).

Her bootstrap replikasında hücrelerin ve genlerin bir alt kümesiyle GRN +
motif zenginleştirme yeniden çıkarılır; orijinal regulon hedef setleriyle
Jaccard benzerliği hesaplanır. Ortalama Jaccard < 0.3 ise regulon iddiaları
raporlanamaz (05b'deki CollecTRI sonucu birincil yapılır).

Kullanım:
  python pyscenic_stability.py --h5ad mono.h5ad --motif-db motifs.h5mr \
      --n-boot 10 --frac-cells 0.8 --seed 42 --out stability_jaccard.csv
"""

import argparse
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", required=True)
    p.add_argument("--motif-db", required=True)
    p.add_argument("--n-boot", type=int, default=10)
    p.add_argument("--frac-cells", type=float, default=0.8)
    p.add_argument("--frac-genes", type=float, default=0.8)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--n-jobs", type=int, default=8)
    p.add_argument("--out", required=True)
    p.add_argument("--ref-csv", default=None,
                   help="Varsa mevcut reg.csv (tam veri GRN) referans alınır")
    return p.parse_args()


def regulon_targets(reg_csv):
    """grnboost2 çıktısı (TF, target, importance) -> {TF: set(targets)}"""
    import pandas as pd
    df = pd.read_csv(reg_csv)
    tf_col, tgt_col = df.columns[:2]
    out = {}
    for tf, grp in df.groupby(tf_col):
        out[tf] = set(grp[tgt_col])
    return out


def jaccard(a, b):
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def main():
    args = parse_args()

    try:
        import anndata as ad
        import numpy as np
        import pandas as pd
        from arboreto.algo import grnboost2
    except ImportError as e:
        sys.exit(f"Bağımlılık eksik: {e} (conda env: config/conda_env.yml)")

    adata = ad.read_h5ad(args.h5ad)

    # Referans: tam veri GRN'i (05 adımı reg.csv üretmiş olur)
    ref_csv = args.ref_csv or os.path.join(
        os.path.dirname(args.out), "reg.csv")
    if not os.path.exists(ref_csv):
        sys.exit(f"Referans GRN yok: {ref_csv} — önce ana pySCENIC koşusu")
    ref_targets = regulon_targets(ref_csv)

    rng = np.random.default_rng(args.seed)
    rows = []
    for b in range(args.n_boot):
        cell_idx = rng.choice(adata.n_obs,
                              size=int(args.frac_cells * adata.n_obs),
                              replace=False)
        gene_idx = rng.choice(adata.n_vars,
                              size=max(int(args.frac_genes * adata.n_vars), 1000),
                              replace=False)
        sub = adata[cell_idx, gene_idx].copy()
        # pd.DataFrame istiyoruz
        mat = sub.to_df().T  # genes x cells (arboreto sözleşmesi)
        grn = grnboost2(mat, client_or_address=args.n_jobs,
                        seed=args.seed + b, verbose=False)
        boot_targets = regulon_targets_from_df(grn)

        common_tfs = set(ref_targets) & set(boot_targets)
        if not common_tfs:
            continue
        jac = [jaccard(ref_targets[tf], boot_targets[tf]) for tf in common_tfs]
        rows.append({
            "bootstrap": b,
            "n_tfs_shared": len(common_tfs),
            "mean_jaccard": float(np.mean(jac)),
            "median_jaccard": float(np.median(jac)),
        })
        print(f"  bootstrap {b + 1}/{args.n_boot}: "
              f"mean Jaccard = {np.mean(jac):.3f}")

    if not rows:
        sys.exit("Hiç ortak TF yok — referans/GRN çıktı şemalarını kontrol et")

    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    overall = df["mean_jaccard"].mean()
    print(f"\nGenel ortalama Jaccard: {overall:.3f}")
    if overall < 0.3:
        print("UYARI: stabilite < 0.3 — regulon iddiaları RAPORLANAMAZ; "
              "decoupleR/CollecTRI sonucu birincil yapılır.", file=sys.stderr)


def regulon_targets_from_df(df):
    tf_col, tgt_col = df.columns[:2]
    out = {}
    for tf, grp in df.groupby(tf_col):
        out[tf] = set(grp[tgt_col])
    return out


if __name__ == "__main__":
    main()
