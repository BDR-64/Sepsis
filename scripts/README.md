# IIRS 2.0 — Analiz Pipeline'ı

CIITA-merkezli, iki-eksenli hipotez için tam analiz iskeleti.
Kodlar **çalışır kalitede** başlangıç noktasıdır; dataset yolları ve
parametreler `config/` altından kontrol edilir.

## Hiyerarşi

```
pipeline/
├── README.md                      # bu dosya
├── config/
│   └── gene_sets.yaml             # tüm modüller + referans imzalar
├── 00_scp548_ingest.py           # SCP548 gen x hücre CSV'sini akışlı olarak seyrek matrise çevirir
├── 00_scp548_object.R            # seyrek matris -> SCP548 monosit Seurat nesnesi (11'in girdisi)
├── 01_download_qc.R               # GEO indirme + QC + çift hücre filtreleme
├── 02_monocyte_recluster.R        # monosit alt-kümeleme + artifact kontrolü
├── 03_score_iirs.R                # UCell tabanlı eksen skorları (IIRS-R)
├── 04_axis_checks.R               # GATE 1-2: bağımsızlık, artifakt, MS1 H2H
├── 05_regulons/
│   ├── run_pyscenic.sh             # pySCENIC (ctx + aucell), subsampling
│   └── 05b_decoupleR.R            # CollecTRI TF aktivitesi (çapraz doğrulama)
├── 06_bulk_validation.R           # deconvolution-düzeltilmiş prognoz analizi (GATE 4)
├── 07_trajectory.R                # slingshot pseudotime (acil miyelopoie alternatifi)
├── 08_transient_tsne.R            # sabit tSNE üzerinde T0→T6 geçici-durum
├── 09_bulk_bootstrap.R            # Table 6 nokta tahminleri + bootstrap GA/kalibrasyon
├── 10_donor_level_tf.R            # donör düzeyi TF aktivitesi + LODO (keşifsel)
├── 11_scp548_donor_level.R       # SCP548 donör düzeyi orthogonality (LODO/güvenilirlik/null)
├── build_docx.py                  # submission DOCX'ini HTML master'ından üretir (pandoc + python-docx)
└── check_page_parity.py           # PDF ve DOCX sayfa sayılarını ölçüp karşılaştırır
```

## Veri girdileri

| Dataset | Rol | Kaynak |
|---|---|---|
| GSE167363 (Qiu 2021) | Pilot / tek hasta-trajektori (T0→T6) | GEO, 10x counts |
| İkinci scRNA kohort (WP2-shortlist'ten) | **Asıl keşif** | GEO/dbGaP/SCP |
| GSE65682 (Scicluna 2017) | Bulk validasyon (U219, whole blood) | GEO |
| GSE54514 (Parnell 2013) | Bulk validasyon (Illumina, longitudinal) | GEO |

### WP2 kısa listesi (tarama tarihi: 2026-10-13)

| # | Aday | Büyüklük | Etiketler | Not |
|---|---|---|---|---|
| 1 | **GSE216009** (whole-blood multiome) | 39 kişi, 273k hücre | SRS1 "poor-outcome" endotipi; hasta-bazlı mortalite alanı **doğrulanmalı** | En büyük bağımsız aday; nötrofil-merkezli, monosit ikincil |
| 2 | **SCP548** (Reyes 2020, Nat Med) | 29 sepsis + 36 kontrol, PBMC | Klinik kohort grupları; mortalite etiketi **doğrulanmalı** | Monosit-merkezli keşif için en güçlü PBMC seti |
| 3 | GSE151263 (Jiang 2020, JCI Insight) | 7 sepsis, PBMC | Sepsis±ARDS (mortalite değil) | Küçük; ikincil doğrulama için |

Seçim kuralı: hasta-bazlı mortalite/outcome alanı GEO-SCP metadata'sında
doğrulanmadan kohort resmen işlenmez (01'e `datasets` kaydı eklenir).

> ⚠️ GSE167363'te n=2 non-survivor var; bu kohortta **hiçbir** Outcome-istatistiği
> çıkarımsal değildir. Betimleyici raporlanır. Klinik tablo (Qiu 2021 Table 1)
> 01'deki `sample_annot` içinde curate edildi: NSES=P34 (erken, <30 gün),
> P50 (geç, 1 gün), P25/S2/S3 sağlayıcı, HC1/HC2 kontrol.

## Öldürme kapıları (kill gates)

| Kapı | Nerede | Koşul | Eylem |
|---|---|---|---|
| **GATE 1** | `04_axis_checks.R` | eksen skorları `nCount`/`nFeature` ile \|r\| > 0.8 veya T/NK neg kontrolünde de "IIRS^hi" | **Proje durur** — skor artifakttır |
| **GATE 2** | `04_axis_checks.R` | IIRS-R, MS1 skorunun ≥ %80 varyansını açıklıyor | Çerçeve "MS1 immünmetabolik alt yapısı"na indirgenir |
| **GATE 3** | `04` sonrası manuel | Uygun ikinci scRNA kohortu yok / eksenler replike olmuyor | "Pilot" makale ya da bırak |
| **GATE 4** | `06_bulk_validation.R` | Deconvolution sonrası mortalite ilişkisi çöküyor | Şeffaf negatif sonuç; iddia küçültülür |

## Sıralı çalıştırma

```bash
Rscript 01_download_qc.R       # ~30-60 dk
Rscript 02_monocyte_recluster.R
Rscript 03_score_iirs.R
Rscript 04_axis_checks.R       # GATE 1 ve 2 BURADA karar verir
bash   05_regulons/run_pyscenic.sh
Rscript 05_regulons/05b_decoupleR.R
Rscript 06_bulk_validation.R   # GATE 4
Rscript 07_trajectory.R        # acil miyelopoie alternatifi (03 çıktısını kullanır)
Rscript 08_transient_tsne.R    # geçici-durum doğrulaması (sabit tSNE, T0→T6)
Rscript 09_bulk_bootstrap.R    # Table 6 tek fit + 2.000 bootstrap GA (GSE65682)
Rscript 10_donor_level_tf.R    # donör düzeyi TF ρ + LODO (GSE167363, keşifsel)
Rscript 11_scp548_donor_level.R # SCP548 donör düzeyi yeniden analiz (LODO, güvenilirlik, null)
```

## Bağımlılıklar

R: Seurat (v5), harmony, UCell, scDblFinder, clustree, edgeR, limma,
   singscore, decoupleR, EPIC, survival, pROC, lme4, GEOquery, slingshot
Python: pyscenic, anndata, scanpy
Conda: `conda env create -f pipeline/config/conda_env.yml`

## Smoke test (sentetik veri)

Gerçek veri indirmeden pipeline'ın uçtan uca çalıştığını doğrular:

```bash
# 1) Sentetik 10x benzeri veri üret (seed=42; 6 hasta, 5 hücre tipi,
#    monositlerde bağımsız IP-high / meta-high efektler)
Rscript tests/make_synthetic.R smoke_test/data

# 2) 01→04'ü sentetik veriyle çalıştır (GEO indirmesi atlanır)
cd pipeline
IIRS_ONLY=SYNTH IIRS_DATA="$PWD/../smoke_test/data" Rscript 01_download_qc.R
IIRS_ONLY=SYNTH IIRS_DATA="$PWD/../smoke_test/data" Rscript 02_monocyte_recluster.R
IIRS_ONLY=SYNTH IIRS_DATA="$PWD/../smoke_test/data" Rscript 03_score_iirs.R
IIRS_ONLY=SYNTH IIRS_DATA="$PWD/../smoke_test/data" Rscript 04_axis_checks.R
```

Beklenen yer-gerçekliği (03 çıktısı): IP-high monosit oranı %55 olan
hastalarda IIRS-R > 0.5, %15 olanlarda < 0, kontrollerde < −0.8.

Bilinen sınırlar:
- Sentetik evren 1500 gen olduğu için AddModuleScore control.size kademeli
  düşürülür (03 bunu otomatik yapar); gerçek veride bu düşüşe gerek kalmaz.
- 02'de bootstrap-ARI hesabı düzeltildi: referans etiketler `colnames(sub)`
  sırasında alınır (eski kodda `sample()` sırasıyla alınıp `table()` pozisyonel
  eşleşmiyordu → ARI her koşulda ~0 çıkıyordu). Gerçek veride (GSE167363)
  düzeltme sonrası mean ARI ≈ 0.86 (10 replik, 0.5 eşiği üstü, overclustering yok).
- 05 (pySCENIC) ve 06 (bulk) smoke testin parçası değildir: 05 conda ortamı ve
  motif DB gerektirir, 06 gerçek bulk dataset indirir.

## Gerçek veri çalıştırması (GSE167363 pilot, 2026-10-14)

```bash
cd pipeline
IIRS_ONLY=GSE167363 IIRS_DATA="…/smoke_test/real_data" Rscript 01_download_qc.R
# … 02, 03, 04 aynı ortam değişkenleriyle
```

Doğrulanan sonuçlar (seed=42):
- 01: GEO indirme + 12 örnek → 7 hasta (HC1/HC2, P25, S2, S3, NSES, P50;
  hasta başına T0+T6); QC sonrası 52.550 hücre (medyan 4.458 UMI / 1.222 gen)
- 02: 14.841 monosit, 12 küme; bootstrap mean ARI ≈ 0.86 (stabil);
  tek-hasta kümeleri 10, 11 → supplementary (sunum dışı)
- 03: hasta özeti `iirs_patient_summary.csv` — kontrol IIRS_R = −0.72/−0.53,
  non-survivor'lar NSES +0.46 / P50 +0.24 (yönlü olarak beklenen sıra)
- 04: **GATE 1 PASS** (|r| ≤ 0.14, T/NK neg kontrol TRUE),
  **GATE 2 PASS** (MS1 varyansı 0.35 < 0.8; r(S_Imm,S_Meta) = 0.15)

> ⚠️ Bu kohortta hasta=batch=outcome confound — outcome-istatistiği YAPILMAZ
> (README "Veri girdileri" notu); sayılar betimleyicidir, keşif kohortu
> WP2-shortlist'ten seçilecektir.

## GSE65682 bulk validasyon çalıştırması (2026-10-15)

```bash
cd pipeline
IIRS_DATA="…/smoke_test/real_data" Rscript 06_bulk_validation.R   # GATE 4
```

Doğrulanan sonuçlar (seed=42, tam log temiz EXIT:0):
- İndirme: GSE65682 series matrix (GPL13667/U219); 802 örnekten 479'unda
  28-gün mortalite etiketi (olay oranı 0.238; 365 sağ / 114 ölü)
- EPIC referansı: `tests/make_epic_reference.R` → 23.013 gen × 7 hücre tipi
  (GSE167363 monosit + nötrofil/B/T/NK/DC/platelet; tip-bazlı sigGenes=90).
  Ölçek düzeltmesi: NNLS doğrusallığı lineer ölçekte geçerli — bulk `2^RMA`,
  referans `expm1` ile lineerleştirildi (log ölçeğinde Monocytes ≈ 3e-8
  sahte-artifaktı böyle giderildi)
- Kompozisyon modeli (mono, tek başına): beta = −2.04 — nötrofili/lenfopeni
  mortalitenin bilinen güçlü belirleyicisi (EPIC ~100 örnekte kısmi
  non-convergence uyarısı; fraksiyonlar yine de [0,1] toplamlı)
- IIRS ~ mortalite: beta = 3.67 (p = 0.32) → mono düzeltilmiş: beta = 2.78
  (p = 0.46); **kayıp %24 → GATE 4 PASS** (eşik %50)
- Nested-CV AUC: IIRS 0.55 | HLA-DRA 0.58; Cox (28g, mono düzeltilmiş):
  HR = 8.29 (p = 0.52, n = 479)
- GSE54514 (ikincil, longitudinal): 54 hasta / 163 örnek; lmer
  `iirs ~ day_num + (1|pid)`: day beta = −0.011 (t = −3.56); day-1
  Kruskal–Wallis p = 0.81 (gruplar arası fark yok; random-effect varyansı
  0 → singular fit, hasta-içi değişim tahmini sınırlı)

Yorum: GATE 4 PASS yalnızca "ilişki kompozisyonla çökmüyor" demektir —
ilişkinin kendisi baştan anlamsız (p = 0.32, AUC ≈ 0.55). Sonuç dürüst
negatiftir: bu bulk kohortta IIRS'nin mortalite bilgisi yoktur; kompozisyon
ikiğişi onu daha da küçültmez (doğru yönde, %24).

## 07 Trajectory — acil miyelopoie alternatifi (2026-10-15)

Test edilen alternatif hipotez: IIRS = acil miyelopoieztan olgunlaşmamış monosit
zinciri (CD34⁺ → VSIG4⁺ → MS1 → IIRS), bağımsız regülasyon durumu değil.
Araç: slingshot (harmony embedding, kök = en immatür küme: VCAN/FCN1 medyanı
maksimum olan).

```bash
Rscript 07_trajectory.R   # çıktılar: IIRS_DATA/trajectory/
```

Doğrulanan sonuçlar (seed=42, GSE167363 pilotu, 14.841 monosit; EXIT:0):
- Kök küme 3 (immature medyan 2.32); slingshot 7 lineage buldu
- **T1 zincir DESTEKLENMEDİ**: hasta-bazlı medyan rho(PT,·) — MS1 **−0.39**
  (0/7 hastada pozitif), IIRS_R **−0.197** (0/7), S100A8 −0.506, RETN −0.259,
  VCAN −0.27. Pseudotime, immatür→IIRS yönünde değil **TERS yönünde** ilerliyor
  (klasik→non-klasik olgunlaşma eksenini yeniden üretiyor); küme-medyan
  rho(PT, IIRS_R) = −0.224
- **T2 IIRS geçici/orta durum**: IIRS_R_hi oranı PT çeyreklerinde
  0.071 → 0.201 → 0.205 → **0.165** (son çeyrekte düşüş — terminal değil);
  IIRS_R_hi hücreler 7 lineage'e de yayılmış (666/619/108/199/124/650/20)
- **T3 sürücüler sonunda aktive olmuyor**: PT10/PT1-9 ifade oranı JUN 0.80,
  EGR1 0.41, EPAS1 0.52, HIF1A 0.76 — tümü <1 (son dilimde düşüş)
- **T4 artifakt**: rho(PT, nCount) = 0.347 (orta; PT'nin bir kısmı kütüphane
  derinliğiyle kuple), rho(PT, UCell_stress) ≈ 0.01 (dissosiyasyon stresi yok)

Sonuç: zincir hipotezi bu pilotta desteklenmiyor — IIRS-hi hücreler olgunlaşma
yolunun **ortasında** (geçici durum), terminal dalda değil; HSPC halkası test
edilemedi (CD34 %0.1 — PBMC'de beklenen sınır). Çıkarım betimleyicidir (n=2
non-survivor kohort); hücre-bazlı sayılar raporlanmaz.

## 08 Geçici-durum doğrulaması — sabit tSNE, hasta-içi T0→T6 (2026-10-15)

07'nin "IIRS geçici durum" bulgusunu zaman serisiyle doğrular: tek hesaplanmış
sabit tSNE haritası (harmony, seed=42) üzerinde 5 eşli sepsis hastasının
T0→T6 değişimini izler (`IIRS_DATA/transient/`).

Doğrulanan sonuçlar (seed=42, EXIT:0):
- **TT-a**: IIRS-hi işgali **tüm 5 hastada düştü** (NSES %41.8→26.6,
  P25 %63.6→47.9, P50 %25.8→10.1, S2 %19.9→9.4, S3 %11.8→5.8; medyan Δ
  = −15.2 puan); medyan IIRS_R de tümünde düştü (medyan Δ = −0.205).
  MS1 medyanı ~sabit (Δ = +0.006) → IIRS ekseni zaman içinde MS1'den
  **bağımsız** hareket ediyor (kontroller T0'da zaten %1–4)
- **TT-b**: işgal sıralaması hastalar arası korunuyor (T0-vs-T6 korelasyon
  = 1.0) → hasta-içi "set-point" stabil, durumun kendisi değil
- **TT-c**: IIRS-hi merkez-sapması tüm-hücre kaymasına göre 1.1–3.2 kat
  fazla → T6'daki IIRS-hi bölgesi, T0'daki harita bölgesi değil
- **TT-d**: rho(IIRS_R, MS1) ~0.23–0.72 (S100A8/9 panel örtüşmesi kaynaklı);
  Δrho medyanı ≈0.01 → kopuş yapısı zamanla sabit

Sonuç: IIRS-hi durumu 6 saatte popülasyon düzeyinde yaygın şekilde terk ediliyor
— 07 ile tutarlı biçimde **geçici**.

07+08 bulguları manuskripte işlendi: `AG-SEPSIS/manuscript_draft.html` içine
Results **3.9** (Trajectory and Transient-State Analysis; Figür 8+9), Methods
2.9-2.10 ve Discussion **4.7** eklendi. Figürler
`tests/make_manuscript_figures.R` ile üretiliyor (IIRS_MANUSCRIPT_DIR hedefi).
PDF üretimi: `weasyprint manuscript_draft.html AG-SEPSIS_Manuscript_Draft.pdf`
(makinede `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/opt/glib/lib` gerekir;
aksi halde libgobject-2.0 bulunamıyor). 27 sayfa; 3.9 → s.18, Figür 8 → s.18,
Figür 9 → s.19, 4.7 → s.22. SINIR: T0/T6 kütüphane batch'i hasta-içi
timepoint ile kuple; MS1'in sabit kalması teknik kayma olasılığını azaltır ama
eklemez. Bireysel hücre takibi imkânsız (destrüktif örnekleme); n=5 betimleyici.

## 09–10 Hakem yanıtı: Table 6 tek-fit bootstrap + donör düzeyi TF (2026-11-18)

Hakem itirazı: Table 6'nın nokta tahminleri ile bootstrap güven aralıkları farklı
fitlerden geliyordu (nokta tahminleri önceki koşudan, GA'lar ham series
matrix'ten yeniden türetilen skorlardan). 09 bunu tek fite indirger; 10 hücre
düzeyi TF sıralamasının donör düzeyinde ne kadar tuttuğunu test eder.

```bash
cd pipeline
Rscript 09_bulk_bootstrap.R    # ~1-2 dk (2.000 resample)
Rscript 10_donor_level_tf.R    # ~2-4 dk (Seurat + decoupleR::run_ulm)
```

Girdiler: `IIRS_DATA/raw/GSE65682_series_matrix.txt.gz` + `GPL13667.soft.gz`,
`IIRS_DATA/monocytes_scored.rds` (03 çıktısı). CollecTRI ağı
`IIRS_DATA/collectri_omnipath.tsv` içinde yoksa OmniPath REST'ten indirilir
(`IIRS_COLLECTRI` ile yol değiştirilebilir).

09 çıktıları (`ms_preview/results/tables/`):
- `gse65682_table6_point_estimates.csv` — Table 6'nın tüm nokta tahminleri
  (tek fit): AUC 0.639/0.639, ΔAUC +0.0002 (DeLong p=0.813), IDI +0.00004
  (p=0.99), Cox HR 0.959 (p=0.907), log-rank p=0.899, R²=0.653 (34.7% ortogonal)
- `gse65682_bootstrap_ci.csv` — nokta + SE + %95 persentil GA (2.000 resample)
- `gse65682_calibration_deciles.csv` — kalibrasyon onluk dilimleri (in-sample;
  yalnız betimleyici, eğim tanım gereği 1)
- `gse65682_calibration_deciles_oob.csv` — Figure 6B'nin kaynağı: her hastanın
  öngörüsü, dışarıda bırakıldığı resample'ların ortalaması; dilimler bu OOB
  ortalamaları üzerinden (Table 6 kalibrasyon satırlarıyla aynı temel). Kolonlar:
  `dec`, `observed`, `expected`, `n`, `mean_oob_reps`
- `gse65682_diagnostics.csv` — VIF (rezidü modeli 2.02; tam model maks 1.67)
  ve GAM kontrolü (r=0.9843, ΔR²=+0.0118, edf 2.8/3.5)
- `refit479_sensitivity.csv` — standardizasyon+rezidü 479 içinde (R²=0.616,
  38.4% korunmuş; ΔAUC +0.00002, HR 0.980)

09 şekilleri (`ms_preview/results/figures/`) — aynı fitten, elle düzenleme yok:
- `gse65682_roc_mortality.png` — **Figure 6**, iki panel (2600×1300 px):
  (A) ROC, base vs full + IIRS_resid, eksen ters 1→0, AUC'lar panel içinde;
  (B) **OOB** kalibrasyon onluk dilimleri, `gse65682_calibration_deciles_oob.csv`'den
  doğrudan okunur — hasta öngörüsü dışarıda bırakıldığı resample'ların ortalaması,
  dilimler bu ortalamalar üzerinden kurulur; gözlenen vs ortalama OOB öngörülen
  mortalite, 95% binom GA, nokta boyu dilim n'i, gri köşegen mükemmel kalibrasyon.
  Böylece panel, Table 6'daki OOB eğim/kesisim ile aynı temelde; in-sample
  dilimler yalnız betimleyici olduğu için ayrı CSV'de (`..._deciles.csv`) durur
  ve şekilde kullanılmaz.
- `gse65682_kaplan_meier_survival.png` — **Figure 7** (2000×1800 px): medyan
  IIRS_resid ile iki grup KM; paneldeki HR tek değişkenli grup tahminidir,
  log-rank p aynı fitin `survdiff` çıktısıdır.

**Yeniden türetme sınırı:** U219/GPL13667 2009 annotasyonunda SLC2A3, S100A9 ve
CIITA yok → panel 21/23 gen (tüm panellerde 35/38) ile skorlanır; PKM2 → PKM
eşlenir. Bu yüzden R² 0.653 (yayınlanan 0.662), AUC 0.639 (0.638) çıkar.

10 çıktıları: `gse167363_donor_level_tf.csv` (TF başına ρ, p, FDR, LODO
min/max, işaret kararlılığı, n=7 donör) ve `gse167363_lodo_stability.csv`
(sıra Spearman'ı + top-10 korunumu: 0.1–0.7). Sonuç: hiçbir TF FDR'den geçmez
(min FDR 0.70); Table 4'ün ilk sırası donör düzeyinde korunmaz (EPAS1 ρ=0.857,
p=0.024 nominal). Analiz **keşifseldir**, çıkarım birimi 7 donördür.

## 11 SCP548 donör düzeyi orthogonality (2026-11-22)

### Girdi nesnesi (00_scp548_ingest.py + 00_scp548_object.R)

SCP548 portalda gen × hücre CSV'si olarak gelir (~14 GB açık metin) ve belleğe
sığmaz; önce bloklar hâlinde seyrek matrise çevrilir, sonra Seurat nesnesi
kurulur (data katmanı log-normalize, `donor = donor_id`, `group = Cohort`):

```bash
python pipeline/00_scp548_ingest.py --out /tmp/scp548_sparse   # pandas + scipy
Rscript pipeline/00_scp548_object.R /tmp/scp548_sparse \
  ~/Downloads/AG-SEPSIS/data/discovery_scRNA/scp548_monocytes.rds
```

Nesne: 22.858 gen × 58.557 monosit, 65 donör (29 sepsis + 36 kontrol).
Kalıcı kopya `~/Downloads/AG-SEPSIS/data/discovery_scRNA/scp548_monocytes.rds`.

Seurat 5 gen adında `_` kabul etmediği için adlar tek noktada sanitize edilir
(`RP11-442N24__B.1` → `RP11-442N24--B.1` vb., 6 gen) ve `gene_name_map.csv`
özgün→saklanan eşlemesini korur. `00_scp548_object.R` ayrıca `counts` ve `data`
katmanlarının satır hizasını `stopifnot` ile denetler: düzeltme öncesinde
Seurat'ın kendi yeniden adlandırması `data` katmanını 22.852 satırda bırakıyordu.
Panel genlerinin hiçbiri etkilenmez, 11'in çıktıları değişmez.

### Doğrulama (uçtan uca)

`submission/scripts/00_scp548_ingest.py` paketten çıktığı hâliyle bir kez uçtan
uca koşuldu (`--out /tmp/scp548_validate`, 1.358 s): 22.858 × 58.557, nnz
53.899.665 (%4.0). Üç çıktı dosyası önceki ingest'le **md5 düzeyinde aynı**;
`00_scp548_object.R` ile kurulan nesneyle 20.000 rastgele hücre-gen çifti
karşılaştırıldı (maks |fark| = 0), gen/hücre adları ve katman hizası eşleşti.

Bağımsız ikinci kontrol: `matrix.mtx`'ten rastgele 40 dolu giriş + 10 sıfır
çifti seçildi ve değerler doğrudan ham `scp_gex_matrix.csv.gz` satır/sütunlarından
okundu (ingest'in pandas yolundan bağımsız). 50/50 değer eşleşti; ham metin 2
ondalıkla yazıldığı için tolerans 0.006. Yani ingest değerleri kaydırmıyor ya da
yanlış hücreye bağlamıyor.

### Analiz

Hücre düzeyinde kurulan ortogonallik iddiası (OLS artığı tanım gereği
regresörlerine Pearson-ortogonaldır ve çıkarım birimi hücredir) donör düzeyinde
yeniden kurulur. Girdi: `IIRS_SCP548_RDS` ile verilen SCP548 monosit Seurat
nesnesi; sütun adları `IIRS_DONOR_COL` (varsayılan `donor`), `IIRS_GROUP_COL`
(varsayılan `group`) ve sepsis etiketi `IIRS_SEPSIS_PATTERN` (varsayılan
`sepsis|septic`) ile verilir.

```bash
cd pipeline
IIRS_SCP548_RDS=/yol/scp548_monocytes.rds Rscript 11_scp548_donor_level.R
IIRS_SELFTEST=1 Rscript 11_scp548_donor_level.R   # veri yokken kod yolu testi
```

Skorlama dondurulmuş panellerle per-gen z-ortalamasıdır; per-gen z lineer
olduğu için donör ortalaması gen × donör ortalama ifadesinden kapalı biçimde
hesaplanır (hücre başına dense matris yok).

Sınamalar ve karar ölçütleri:

| Sınama | Metrik | Ölçüt |
|---|---|---|
| in-sample | donör R²(IIRS ~ MHC-II + MS1), sıra-tabanlı kısmi ρ | kısmi ρ < 0.40 |
| dış örneklem | leave-one-donor-out R² | ≤ 0.80 (üst sınır; ⇔ ≥%20 ortogonal, GATE 2/3 tabanı) |
| güvenilirlik | split-half r (B tekrar), Spearman-Brown | r ≥ 0.60 |
| null (eşleştirilmiş — **birincil**) | 1.000 rastgele 23-gen seti; her set IIRS ile aynı sayıda MS1 geni paylaşır | gözlenen ≤ 95. persentil (p ≥ 0.05) |
| null (ortak gen dışı — duyarlılık) | IIRS∩MS1 genleri iki panelden de çıkarılır, 20-gen eşleşmesiz setler | gözlenen ≤ 95. persentil (p ≥ 0.05) |
| sepsis-only | aynı üç metrik yalnız sepsis donörlerinde | yön tutarlı |

Birincil null **gen örtüşmesine eşleştirilmiş** olandır: ölçütü taşıyan sınama
budur. Ortak-gen-dışı varyant bir duyarlılık sınamasıdır ve panelleri küçültür
(IIRS 23→20, MS1 12→9 gen), dolayısıyla oradaki LODO R² kaybının bir kısmı
mekaniktir (daha az regresör). Bu yüzden iki varyantın R²'leri doğrudan
karşılaştırılmaz; her gözlenen değer kendi null dağılımına karşı okunur.

Çıktılar (`ms_preview/results/tables/`): `scp548_donor_level_reanalysis.csv`
(uzun biçim: metrik, değer, ölçüt, karar) ve `scp548_donor_level_lodo_folds.csv`
(donör başına gözlenen/öngörülen/artık). `IIRS_SELFTEST=1` çıktıları
`selftest_gse167363_` önekiyle yazar, böylece gerçek SCP548 sonucuyla karışmaz.
Genel karar konsolda tek satır olarak yazılır: donör düzeyinde orthogonality
ayakta kalır ⇔ beş ölçütün tümü PASS.

### Gerçek koşu (SCP548, 2026-11-22)

```bash
IIRS_SCP548_RDS=~/Downloads/AG-SEPSIS/data/discovery_scRNA/scp548_monocytes.rds \
  IIRS_SEPSIS_PATTERN='Bac-SEP|ICU-SEP|Int-URO|^URO$' \
  Rscript pipeline/11_scp548_donor_level.R
```

`Leuk-UTI` non-septiktir; sepsis deseni ona uymamalı (aksi hâlde 48 donör sepsis
sayılır). `donor_clean` yerine `donor_id` kullanılır: `donor_clean` farklı
kohortlarda aynı kimliği taşıyor (P18 hem Control hem Leuk-UTI).

| Ölçüt | Değer | Karar |
|---|---|---|
| donör R²(IIRS ~ MHC-II + MS1), in-sample | 0.727 | — |
| LODO dış örneklem R² (≤ 0.80) | 0.697 | PASS |
| kısmi ρ (< 0.40) | 0.289 | PASS |
| split-half r (≥ 0.60) | 0.999 | PASS |
| null p, eşleştirilmiş — birincil (≥ 0.05) | 0.005 (ort. 0.442; 95. pct 0.607) | FAIL |
| null p, ortak gen dışında — duyarlılık (≥ 0.05) | 0.136 (ort. 0.357; 95. pct 0.493) | PASS |
| LODO R² ortak genler dışında (≤ 0.80; IIRS 23→20, MS1 12→9 gen) | 0.449 | PASS |
| null p, eşleşmesiz (yalnız referans) | 0.001 (ort. 0.352; 95. pct 0.467) | yanlı — kullanılmaz |
| sepsis-only yön tutarlılığı | R² 0.636 / ρ 0.113 / LODO 0.542 | PASS |

**Genel: donör düzeyinde orthogonality ayakta kalmaz**, ancak gerekçe artık
paylaşılan S100 genlerinden arındırılmıştır. IIRS ile MS1 üç geni paylaşır
(S100A8/A9/A12); eşleşmesiz null hiç MS1 geni taşımadığı için yanlıydı ve
gözlenen farkı olduğundan büyük gösteriyordu. Gen örtüşmesine eşleştirilmiş
null'da gözlenen 0.697, null 95. persentilini (0.607) hâlâ aşıyor (p = 0.005):
ortak S100 payı hesaba katıldığında bile panel, eşleştirilmiş rastgele
setlerden daha MS1-benzeri. Bu yüzden ölçütü taşıyan sınama — **birincil
sınama** — eşleştirilmiş null'dır ve FAIL'dir.

Paylaşılan genler iki panelden de çıkarıldığında gözlenen LODO R² 0.449'a iner
ve kendi null'ının 95. persentilini (0.493) aşmaz (p = 0.136); yani
S100 genleri çıktığında panel artık eşleşmesiz rastgele setlerden ayırt
edilemiyor. Bu düşüşün bir kısmı **mekaniktir**: üç ortak gen çıkarken
regresör paneli de 12'den 9 gene iniyor (IIRS tarafı 23→20), daha az regresör
R²'yi tanım gereği aşağı çeker. Bu nedenle 0.697 ile 0.449 doğrudan
karşılaştırılmaz ve aradaki ~0.25 R² tümüyle "ortak S100 genlerinin payı"
diye okunamaz; her iki değer kendi null dağılımına (0.607 ve 0.493) karşı
değerlendirilir. Ölçüt iki null'ın ikisinde de p ≥ 0.05 olduğu için
(eşleştirilmiş birincil null FAIL, ortak-gen-dışı duyarlılık null PASS) null
sınaması FAIL'dir. LODO ≤ 0.80 tabanı ise her varyantta sağlanıyor
(0.697 / 0.449); ortak genler dışında kalan %55 pay da %20 ortogonal varyans
tabanının üzerinde.

Donör ortalamaları neredeyse gürültüsüz (split-half 0.999) olduğu için bu fark
ölçüm hatası değil: donöre toplandığında MS1+MHC-II payı hücre düzeyindeki
%23'ten %73'e çıkıyor (ortak genler dışında %55). Makale bu analizi iddia
etmiyor; metne eklenirse iddia değil sınırlama olarak eklenmeli.

## Sayfa paralitesi denetimi (PDF ↔ DOCX)

`check_page_parity.py` iki çıktının sayfa sayısını ölçer ve eşit değilse
sıfırdan farklı kodla çıkar: PDF sayfaları doğrudan `/Type /Page` nesnelerinden,
DOCX sayfaları Word'ün kendi dizgisinden (`compute statistics`) alınır; Word
ölçümü DOCX'in SHA-256'sı **ve Word sürümü** ile önbelleğe yazılır, böylece bir
Word güncellemesi eski sayfa sayısını taze gibi gösteremez. Sürüm, Word
başlatılmadan uygulama paketinin `Info.plist`'inden okunur; paket bulunamazsa
önbellek kullanılmaz ve her koşu yeniden ölçer. `--refresh` önbelleği atlar. Word zaten açıksa belge o oturumda açılıp kaydedilmeden kapatılır
(ikinci bir Word örneği başlatılmaz); script Word'ü yalnız kendisi başlattıysa ve
açık belge kalmadıysa kapatır.
Çıkış kodları: 0 eşit, 1 farklı, 2 ölçülemedi.

```bash
python pipeline/check_page_parity.py            # varsayılan submission/ dosyaları
python pipeline/check_page_parity.py --refresh  # Word'de yeniden ölç
```

Paralite üç kuralla üretiliyor: Introduction'ın abstract'ı izlemesi (`.abstract-box h2,
#introduction` ve `build_docx.py`'deki `NO_BREAK_H2`), Supplementary Table S2 başlığının
tablosuyla kalması (`.keep`) ve Supplementary Table S3'ün kendi sayfasında başlaması
(`#table-s3`). `h3 { break-after: avoid }` kuralı silinerek test edildi (2026-11-22):
sayfa sayısı 44'te kaldı ama "Supplementary Figure S3" başlığı 40. sayfanın dibinde,
figüründen ayrı kaldı — bu yüzden kural korunuyor.

## Raporlama zorunlulukları

- Tüm seed'ler `config/gene_sets.yaml`'da sabit (`seed: 42`)
- Her skor 3 yöntemde duyarlılık: UCell (birincil), AUCell, AddModuleScore
- Hücre bazlı istatistik YASAK; tüm çıkarım hasta/örnek birimindedir
