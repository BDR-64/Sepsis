#!/usr/bin/env bash
# =============================================================================
# run_pyscenic.sh — pySCENIC regulon çıkarımı + subsampling stabilitesi
# GATE benzeri kontrol: regulonlar bootstrap'te tutarlı mı?
# =============================================================================
# Gereksinim: conda env (config/conda_env.yml): pyscenic, anndata, scanpy
# Girdi: monocytes_scored.rds -> h5ad'e çevrilmiş ifade matrisi (05a dönüşüm)
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${IIRS_DATA:-data}"
OUT="$DATA_DIR/regulons"
mkdir -p "$OUT"

# Motif DB'ler (biocytoogen; ilk çalıştırmada indirilir):
#   resources/motifs-v10nr_clust-nr.h5mr  (human, hg38)
#   resources/hg38_10kbp_up_10kbp_down_full_v10_clust.genes_vs_motifs.rankings.feather
MOTIF_DB="resources/motifs-v10nr_clust-nr.h5mr"
TF_DB="resources/human_TFs.txt"
NRANKS="$OUT/region_ranks.feather"

# --- 0: h5ad dönüşümü (R tarafında yapılır; kontrol edilir) ------------------
H5AD="$DATA_DIR/monocytes_scored.h5ad"
[ -f "$H5AD" ] || { echo "Önce R tarafında h5ad çıktısını üret (03 sonunda export)"; exit 1; }

# --- 1: region rankings (tek çalıştırma) ------------------------------------
if [ ! -f "$NRANKS" ]; then
  pyscenic grn \
    -i "$H5AD" \
    -o "$OUT/reg.csv" \
    --method grnboost2 \
    --workers 8 \
    --seed 42
  pyscenic ctx \
    "$OUT/reg.csv" \
    "$MOTIF_DB" \
    --annotations feather \
    -o "$NRANKS" \
    --num_workers 8 \
    --mask_dropouts
fi

# --- 2: ana regulon aktivite matrisi ----------------------------------------
pyscenic aucell \
  "$H5AD" \
  "$NRANKS" \
  -o "$OUT/auc_regulons.loom" \
  --num_workers 8

# --- 3: SUBSAMPLING STABİLİTESİ (zorunlu) -----------------------------------
# 10x bootstrap: her replikada %80 hücre + %80 gen, regulon setleri yeniden
# çıkarılır. Regulon stabilitesi = hedef setlerin ortalama Jaccard benzerliği.
# Düşük stabilite (<0.3): regulon iddiaları raporlanamaz, sadece
# decoupleR/CollecTRI sonucu kullanılır.
if [ "${STABILITY:-1}" = "1" ]; then
  python "$SCRIPT_DIR/scripts/pyscenic_stability.py" \
    --h5ad "$H5AD" \
    --motif-db "$MOTIF_DB" \
    --n-boot 10 \
    --frac-cells 0.8 \
    --seed 42 \
    --out "$OUT/stability_jaccard.csv"
fi

# --- 4: Hedef TF'lerin raporlanması -----------------------------------------
# HIF1A, STAT3, CEBPB, IRF7, NFKB1, CIITA regulonları ayrıca export edilir:
python "$SCRIPT_DIR/scripts/export_target_tfs.py" \
  --auc "$OUT/auc_regulons.loom" \
  --tfs HIF1A,STAT3,CEBPB,IRF7,NFKB1,CIITA \
  --out "$OUT/target_tf_activity.csv"

echo "pySCENIC tamam. Sonraki: Rscript 05_regulons/05b_decoupleR.R"
