#!/usr/bin/env python3
"""00_scp548_ingest.py — SCP548 monosit alt kümesini seyrek matrise çevirir.

SCP548 (Reyes 2020) ifade matrisi gen × hücre CSV'si olarak gelir (~14 GB açık
metin); makinenin belleğine sığmaz. Bu script matrisi gen blokları hâlinde
okur, yalnız `reyes_monocytes_scored.csv` içindeki monosit sütunlarını tutar ve
seyrek MatrixMarket (.mtx) + gen/hücre adları yazar. Değerler zaten
log-normalize olduğu için yeniden normalizasyon yapılmaz.

Girdiler (varsayılan, --data-dir ile değiştirilir):
  SCP548/expression/scp_gex_matrix.csv.gz
  reyes_monocytes_scored.csv                (kullanılacak hücrelerin listesi)
Çıktı (--out):
  matrix.mtx, genes.tsv, cells.tsv
Sonraki adım: 00_scp548_object.R bunları Seurat nesnesine çevirir.

Kullanım:
  python 00_scp548_ingest.py --data-dir ~/Downloads/AG-SEPSIS/data/discovery_scRNA \
      --out /tmp/scp548_sparse
Not: pandas + scipy gerekir (sistem python'unda yok; bir venv'e
`pip install numpy pandas scipy` ile kurulabilir).
"""

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

ap = argparse.ArgumentParser()
ap.add_argument("--data-dir", default=os.path.expanduser(
    "~/Downloads/AG-SEPSIS/data/discovery_scRNA"))
ap.add_argument("--out", default="/tmp/scp548_sparse")
ap.add_argument("--chunk", type=int, default=400, help="gen bloğu boyu")
a = ap.parse_args()

mtx_path = os.path.join(a.data_dir, "SCP548/expression/scp_gex_matrix.csv.gz")
cells_csv = os.path.join(a.data_dir, "reyes_monocytes_scored.csv")
os.makedirs(a.out, exist_ok=True)

cells = pd.read_csv(cells_csv, usecols=["cell_id"])["cell_id"].tolist()
header = pd.read_csv(mtx_path, nrows=0).columns
if header[0] != "GENE":
    sys.exit("beklenen ilk sütun 'GENE', bulunan: %r" % header[0])
pos = {c: i for i, c in enumerate(header)}
missing = [c for c in cells if c not in pos]
if missing:
    sys.exit("%d hücre matriste yok (ör. %s)" % (len(missing), missing[:3]))
cols = [pos[c] for c in cells]

blocks, genes, starts = [], [], time.time()
reader = pd.read_csv(mtx_path, chunksize=a.chunk)
for k, ch in enumerate(reader, 1):
    g = ch.iloc[:, 0].astype(str).tolist()
    ch = ch.iloc[:, 1:].astype(np.float32)
    ch.columns = header[1:]
    sub = ch.iloc[:, [pos[c] - 1 for c in cells]].to_numpy(dtype=np.float32)
    blocks.append(sparse.csr_matrix(sub))
    genes += g
    print("blok %2d | %6d gen | %5.0fs | nnz %d" % (
        k, len(genes), time.time() - starts, sum(b.nnz for b in blocks)), flush=True)

X = sparse.vstack(blocks, format="csr")
del blocks
assert X.shape[0] == len(genes), (X.shape, len(genes))
print("matris: %d gen x %d hücre | nnz %d (%.1f%%) | %.1f MB" % (
    X.shape[0], X.shape[1], X.nnz, 100 * X.nnz / (X.shape[0] * X.shape[1]),
    (X.data.nbytes + X.indices.nbytes + X.indptr.nbytes) / 1e6))

mmwrite(os.path.join(a.out, "matrix.mtx"), X.T.tocoo())
with open(os.path.join(a.out, "genes.tsv"), "w") as f:
    f.write("\n".join(genes) + "\n")
with open(os.path.join(a.out, "cells.tsv"), "w") as f:
    f.write("\n".join(cells) + "\n")
print("yazıldı:", a.out)
