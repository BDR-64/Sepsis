# AG-SEPSIS — analysis code, frozen protocol and result tables

Code and result tables for the manuscript *An Immunoparalytic Immunometabolic
Regulatory State (IIRS) in Human Sepsis Monocytes* (Abdullah Açıkgöz,
Hakan Leblebicioğlu, Abdulkerim Bedir).

* **Pre-registration (OSF, retrospective):** <https://osf.io/ezkga/> — DOI
  `10.17605/OSF.IO/EZKGA` (registered 29 December 2026; the internal
  pre-analysis freeze of protocol v1.0 is dated 12 October 2026).
* **Code repository (GitHub):** <https://github.com/BDR-64/Sepsis>
* **Archived release (Zenodo, v1.0.0):** DOI `10.5281/zenodo.25841302` — <https://doi.org/10.5281/zenodo.25841302> (concept DOI for all versions: `10.5281/zenodo.25841301`).
* **Manuscript:** `AG-SEPSIS_Manuscript.pdf` / `.docx` / `.html` in this folder.

## What is in this repository

| Path | What it is |
|---|---|
| `AG-SEPSIS_Manuscript.pdf`, `.docx`, `.html` | The manuscript (52 pages; HTML is the source, PDF and DOCX are generated from it). |
| `protocols/pre_registration_osf.md` | Locked analysis protocol v1.0 (12 October 2026): hypotheses H0–H4, gene panels, residual model, thresholds. |
| `protocols/frozen_gene_sets.json` | Machine-readable frozen gene panels and score definitions. |
| `scripts/` | Analysis pipeline as run: `00_scp548_ingest.py` and `00_scp548_object.R` (SCP548 matrix to Seurat object), `01_download_qc.R` … `11_scp548_donor_level.R`, `05_regulons/`, `config/`, `tests/`, plus `build_docx.py`, `check_page_parity.py` and `README.md` (detailed pipeline notes, in Turkish). |
| `gse216009/` | External whole-blood atlas analysis: `01_panel_tests.R`, `02_make_figure.R`, `03_dilution_within_study.R`, `RESULTS.md`, and 11 result tables under `results/`. |
| `tables/` | 28 result tables (CSV) behind the numbered tables, gates and diagnostics, including the claim-level consistency audit (`manuscript_consistency_audit.csv`, 107/107 claims pass). |
| `figures/` | The 10 main figures and 3 supplementary figures (PNG); `FIGURES.md` maps every file to its caption and source path. |
| `MANIFEST.sha256` | SHA-256 of every file in this repository. Verify with `shasum -a 256 -c MANIFEST.sha256`. |

## Data

No raw or derived expression data are stored here. All cohorts are public:

| Cohort | Role | Accession |
|---|---|---|
| SCP548 (Reyes et al., *Nat Med* 2020) | Discovery, single-cell PBMC | Broad Single Cell Portal, SCP548 |
| GSE167363 (Qiu et al. 2021) | Single-cell validation | GEO, GSE167363 |
| GSE65682 (Dutch MARS consortium) | External bulk validation | GEO, GSE65682 |
| GSE216009 (BD Rhapsody whole-blood atlas) | Dilution, cell-type and ambient-RNA analyses | GEO, GSE216009 |

The scripts read the downloaded data from local paths. The following environment
variables override the defaults: `IIRS_DATA`, `IIRS_COLLECTRI`, `IIRS_PROJECT`,
`IIRS_SCP548_RDS`. The decoded GSE216009 Seurat object (~1.2 GB) is not included;
download it from GEO (GSE216009) to reproduce the `gse216009/` results.

## Reproducing the analysis

Software versions are listed in Section 2.12 of the manuscript (R 4.6.1;
Seurat 5.5.1; UCell 2.16; decoupleR 2.9.7; harmony 2.0.5; slingshot 2.20;
EPIC 1.1.7; mgcv 1.9.4; car 3.1.5; pROC 1.19.1; survival 3.8.6; singscore 1.32;
AUCell 1.34; ggplot2 4.0.3). The pySCENIC environment is in
`scripts/config/conda_env.yml`.

Run order (from the folder that holds `scripts/`):

```bash
Rscript scripts/01_download_qc.R
Rscript scripts/02_monocyte_recluster.R
Rscript scripts/03_score_iirs.R
Rscript scripts/04_axis_checks.R
bash    scripts/05_regulons/run_pyscenic.sh
Rscript scripts/05_regulons/05b_decoupleR.R
Rscript scripts/06_bulk_validation.R
Rscript scripts/07_trajectory.R
Rscript scripts/08_transient_tsne.R
Rscript scripts/09_bulk_bootstrap.R
Rscript scripts/10_donor_level_tf.R
Rscript scripts/11_scp548_donor_level.R
```

`scripts/README.md` documents inputs, outputs and overrides for every script.
The GSE216009 analysis (`gse216009/`) runs separately; see
`gse216009/RESULTS.md`.

## Scope notes

* The locked protocol (v1.0) covers the pre-specified tests. Post-hoc analyses
  and implementation deviations — the kill-gate addenda, trajectory and
  transient-state analyses, and the GSE216009 dilution panel — are listed in
  Supplementary Table S8 of the manuscript and were not part of the frozen
  protocol.
* The manuscript refers to `pipeline/06_bulk_validation.R`; in this repository
  the file is `scripts/06_bulk_validation.R`.
* Result tables are distributed as CSV; figures are PNG files exported from the
  analysis scripts.

## License

* Code (`scripts/`, R/Python/shell scripts under `gse216009/`): MIT License —
  see `LICENSES/MIT.txt`.
* Tables, figures, protocol and manuscript: CC-BY-4.0 — see
  `LICENSES/CC-BY-4.0.txt`.
* The split is stated in `LICENSE`.

## Citation

Cite the manuscript and this archived release. Citation metadata is in
`CITATION.cff`.
