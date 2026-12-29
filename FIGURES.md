# Figure manifest - AG-SEPSIS manuscript

Figure files are renamed for a consistent submission order. `Source path` is what the
master file `ms_preview/manuscript_draft.html` uses; the copy in this folder points at
`figures/<name>` instead.

| Label | File in `figures/` | Source path | Caption (start) |
|---|---|---|---|
| Figure 1 | `Figure_01.png` | `results/figures/reyes_iirs_vs_ms1_orthogonality.png` | Orthogonality of IIRSresid against MS1 score in the SCP548 discovery cohort (per-gene z-mean scores, Section 2 |
| Figure 2 | `Figure_02.png` | `results/figures/iirs_vs_ms1_orthogonality.png` | Orthogonality validation in the GSE167363 cohort (AddModuleScore scores; Section 2.5). After residual modeling |
| Figure 3 | `Figure_06.png` | `results/figures/gse65682_roc_mortality.png` | Discrimination and calibration in the GSE65682 bulk cohort, from the same fit as Table 3. (A) ROC curves for 28-day mortality: base model (blue, AUC 0.639) vs full model with IIRSresid (red, AUC 0.639; dAUC=+0.0002, DeLong p=0.812). (B) Calibration by decile of out-of-bag predicted risk (`results/tables/gse65682_calibration_deciles_oob.csv`): observed vs mean predicted 28-day mortality with 95% normal-approximation (Wald) binomial intervals, on the same out-of-sample basis as the calibration rows of Table 6. |
| Figure 4 | `Figure_10.png` | `results/figures/gse216009_dilution_il1r2.png` | Cell-type-resolved audit of the frozen 23-gene panel in the independent whole-blood atlas GSE21600921 (272,993 |
| Figure S1 | `Figure_S1.png` | `results/figures/reyes_cohort_and_state_distributions.png` | Distribution of module scores across clinical cohorts and monocyte sub-states in the SCP548 discovery dataset. |
| Figure S2 | `Figure_S2.png` | `results/figures/module_scores_by_condition.png` | Box plots of the two residual-model outputs — IIRSresid (left) and the MHC-II score (right) — across clinical  |
| Figure S3 | `Figure_S3.png` | `results/figures/gse65682_scores_by_endotype.png` | Distribution of IIRSresid across the four MARS sepsis endotypes (Mars1–Mars4) in the GSE65682 bulk validation  |
| Figure S4 | `Figure_03.png` | `results/figures/patient_level_iirs_outcome.png` | Patient-level IIRSR scores (mean per patient) by 28-day outcome in GSE167363, ordered by score. The highest-sc |
| Figure S5 | `Figure_04.png` | `results/figures/regulon_tf_correlation_volcano.png` | Volcano plot of transcription factor activity correlations with IIRSresid in GSE167363 (n=1,800 stratified-sam |
| Figure S6 | `Figure_05.png` | `results/figures/top_tfs_by_sepsis_outcome.png` | Regulon activity (ULM) of the top-eight empirical IIRS driver transcription factors (Table 2: JUN, BMAL1, EPAS |
| Figure S7 | `Figure_07.png` | `results/figures/gse65682_kaplan_meier_survival.png` | Kaplan–Meier survival curves stratified by median IIRSresid (high vs low; two groups) in the GSE65682 cohort. No significant difference between groups (log-rank p=0.899); the panel's HR is the univariable group estimate. |
| Figure S8 | `Figure_08.png` | `results/figures/iirs_trajectory_transient_state.png` | Trajectory analysis of the IIRS. A: Harmony-corrected embedding colored by slingshot pseudotime, rooted in the |
| Figure S9 | `Figure_09.png` | `results/figures/iirs_transient_t0_t6.png` | Within-patient time-course of the IIRS on a fixed map. A: IIRS-high fraction at 0 h and 6 h for each of the fi |
