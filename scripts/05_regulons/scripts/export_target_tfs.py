#!/usr/bin/env python3
"""
export_target_tfs.py — pySCENIC AUC matrisinden hedef TF regulon aktivitelerini
seçip hücre x TF CSV olarak dışa aktarır. 05b_decoupleR.R'in çapraz doğrulama
girdisidir.

Kullanım:
  python export_target_tfs.py --auc auc_regulons.loom \
      --tfs HIF1A,STAT3,CEBPB,IRF7,NFKB1,CIITA --out target_tf_activity.csv
"""

import argparse
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--auc", required=True, help="AUCell çıktısı (.loom)")
    p.add_argument("--tfs", required=True,
                   help="Virgülle ayrılmış hedef TF listesi")
    p.add_argument("--out", required=True)
    p.add_argument("--exact", action="store_true",
                   help="Regulon adı 'TF(...)' ise sadece tam TF adıyla eşleştir")
    return p.parse_args()


def main():
    args = parse_args()

    try:
        import loompy
        import numpy as np
        import pandas as pd
    except ImportError as e:
        sys.exit(f"Bağımlılık eksik: {e} (conda env: config/conda_env.yml)")

    focus = [t.strip().upper() for t in args.tfs.split(",") if t.strip()]

    with loompy.connect(args.auc, validate=False) as ds:
        reg_names = list(ds.ra.Regulons)  # regulon adları
        cell_names = list(ds.ca.CellID)

        # Regulon -> TF adı: "STAT3(+)" / "STAT3" / "STAT3(+) motifs"
        selected = {}
        for name in reg_names:
            base = name.split("(")[0].split()[0].upper()
            if base in focus:
                # Birden fazla varyant varsa ilkini al (veya ortalama)
                selected.setdefault(base, []).append(name)

        if not selected:
            sys.exit(f"Hedef TF için regulon bulunamadı. Mevcut örnekler: "
                     f"{reg_names[:10]}")

        auc_matrix = ds.ra.AUC  # regulons x cells
        rows = {}
        for tf, names in selected.items():
            idx = [reg_names.index(n) for n in names]
            rows[tf] = np.vstack([auc_matrix[i] for i in idx]).mean(axis=0)

    out = pd.DataFrame(rows, index=pd.Index(cell_names, name="cell"))
    out.to_csv(args.out)
    print(f"Yazıldı: {args.out}  ({out.shape[0]} hücre x "
          f"{out.shape[1]} TF: {', '.join(out.columns)})")
    missing = set(focus) - set(out.columns)
    if missing:
        print(f"Eksik TF regulonları: {', '.join(sorted(missing))}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
