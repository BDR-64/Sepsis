# GSE216009 testleri — 4 kritik bağlantının sonuçları

**Veri:** GSE216009 [WB_ECG], Nat Immunol 2023 (PMID 37095375) whole-blood sepsis atlası,
BD Rhapsody, 272,993 RNA+ hücre, `GSE216009_rhapsody_wholeblood_sobj.rds.gz` (GEO'dan 2026-10-28 indirildi).
**Kural:** mevcut projeye dokunulmadı; tüm çıktılar bu klasörün `results/` altındadır.
**Skorlama:** makaleyle aynı — donmuş 23-gen panel (`protocols/frozen_gene_sets.json`, salt-okunur okundu),
per-gene z-standardizasyonu + ortalama (z-mean); hücre-tipi etiketleri RDS'in `fine_annot`/`broad_annot`
kolonlarından; hasta = `sample_id`; SRS = `SRS_comparison`.
**Çalıştırma:** `Rscript 01_panel_tests.R` → EXIT=0 (179 sn). Tekrar: aynı komut, deterministik (set.seed(42)).

## Test #1 — Transkript seyreltme: TAM DESTEK

- Kompozisyon-ağırlıklı (pseudo-bulk) panel sinyalinin **%91.3'ü nötrofillerden**, yalnızca
  **%5.6'sı monositlerden** geliyor (`pseudo_bulk_contribution.csv`).
- 23 genin **21'inde** nötrofil/monosit ortalama ifade oranı > 0.5 (`gene_neutrophil_vs_monocyte.csv`);
  eşik altındaki 2 gen **PFKP (0.36)** ve **HAVCR2 (0.06)**. Ayrı bir sıkılık tanımıyla (her iki
  kompartımanda da ≥%10 pozitif hücre) **15/23 gen çift-kompartıman (paylaşılmış miyeloid)**;
  8 gen tek taraflı: SLC2A1, PFKP, ALDOA, CLEC5A, CD274, HAVCR2, IL10, TGFB1.
- **Yorum:** tüm kan bulk'ında bir IIRS skoru, hücre başına ifadeden çok **kompozisyona** bağlı ve bu
  kompozisyonun ~91'i nötrofil. Makalenin §3.8/§4.4–4.5'te "test edilmemiş tek açıklama" dediği
  transcript-level dilution, burada doğrudan kantifiye edilmiş durumda.

## Test #2 — IL1R2/MS1 çakışması: TAM DESTEK

- IL1R2 en yüksek ifade: **IL1R2+_immature_neutrophils (%85.8 pozitif, ort. 2.84)** ve
  Cycling_neutrophil_progenitors (%86.9) — hücre tipinin adını taşıyan program
  (`il1r2_by_celltype.csv`).
- Monositlerde IL1R2 pozitifliği yalnızca **%18.7** (nötrofillerin genelinde %51.9).
- MS1 gen seti: nötrofillerin **%99.97'si ≥1 MS1 geni** taşıyor; hücre başına ortalamada
  nötrofiller **4.99** MS1 geni, monositler **3.47** tane (`ms1_gene_share_neutrophils.csv`).
- **Yorum:** tüm kanda "MS1 benzeri" bir sinyal, SRS1'de genişleyen olgunlaşmamış nötrofillerden
  önemli ölçüde gelebilir; bu, makalenin MS1'e karşı ortogonalite iddiasını zayıflatan değil,
  **kaynak-atfını netleştiren** bir bulgu (discussion'da savunma hattı).

## Test #3 — SRS endotip üzerinde hasta-düzeyi replikasyon: DESTEK (sınırı ile)

Hasta düzeyi (n=26 akut sepsis: SRS1=16, non_SRS1=10; Wilcoxon, `srs1_vs_nonSRS1_patient_level.csv`,
hasta bazlı ham veri `patient_scores.csv`):

| Metrik | SRS1 medyan | non_SRS1 medyan | p |
|---|---|---|---|
| Monosit panel skoru (z-mean) | 0.180 | 0.066 | **0.0467** |
| Nötrofil fraksiyonu | 0.918 | 0.890 | **0.0041** |
| Monosit fraksiyonu | 0.032 | 0.068 | 0.097 |

- Nötrofil fraksiyonu bulgusu makalelerinin kendi Sonucu'nun replikasyonu (analiz hattı için
  pozitif kontrol çalıştı); monosit panel skoru SRS1'de **daha yüksek** (p=0.047, nominal).
- **Yorum:** sonucu-estratifiyeli üçüncü kohortta panel, kötü-endotiple ilişkili — ama bu
  **endotip, mortalite değil**; GSE216009'da 28-gün mortalite alanı yok. p sınırı ve 3 metrik için
  düzeltme yapılmadı; betimsel rapor edilmeli.

## Kapsam/dürüstlük notları

- 4. bağlantı (Nat Immunol alıntısı/tepsim) veri testi değil — yayın işlemidir; bu dosya dışında.
- `sample_id` ile konvalesan örnekler ayrı kimlik taşıyor olabilir (Sepsis_conv=9 hasta sayımı);
  akut sepsis SRS karşılaştırması etkilenmez.
- Protein (ADT) kolonları nesnede mevcut ama testler RNA katmanına dayanıyor.
- Çıktı listesi: `celltype_panel_{mean,pct}_expr.csv`, `pseudo_bulk_contribution.csv`,
  `gene_neutrophil_vs_monocyte.csv`, `il1r2_by_celltype.csv`, `ms1_gene_share_neutrophils.csv`,
  `patient_scores.csv`, `srs1_vs_nonSRS1_patient_level.csv`, `meta_columns.txt`.
