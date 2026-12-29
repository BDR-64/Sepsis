# Study Pre-Registration Protocol: An Immunoparalytic Immunometabolic Regulatory State (IIRS) in Human Sepsis Monocytes

**Registry:** Open Science Framework (OSF) Pre-Registration  
**Version:** 1.0 (Locked / Pre-Analysis Freeze)  
**Date:** October 12, 2026  
**Primary Question:** In human HLA-DR-low sepsis monocytes, does an orthogonal immunometabolic-alarmin residual program exist that remains unexplainable by MHC-II loss, the MS1 state, and clinical severity, and does it independently predict mortality?

---

## 1. Hypotheses & Falsification Matrix

- **$H_0$ (Primary Null Expectation):** The immunometabolic-alarmin signal in HLA-DR-low sepsis monocytes is entirely collinear with the previously established MS1 monocyte phenotype (Reyes et al., *Nature Medicine* 2020), MHC-II/CIITA downregulation, and overall illness severity (SOFA). There is no independent orthogonal variance ($\text{IIRS}_{\text{resid}}$), and no incremental prognostic benefit ($\Delta\text{AUC} \le 0.03$ or $|\text{partial}\ \rho_{\text{MS1}}| \ge 0.40$). The IIRS concept is rejected.
- **$H_1$ (Simple CIITA Epistasis):** Any metabolic-alarmin variance is strictly downstream of *CIITA*/MHC-II loss ($\rho_{\text{IIRS, CIITA}} < -0.6$) with no independent regulon driver.
- **$H_2$ (Clinically Inert Epiphenomenon):** Orthogonal variance exists ($|\text{partial}\ \rho_{\text{MS1}}| < 0.40$), but it bears no independent association with 28-day mortality ($p > 0.05$).
- **$H_3$ (MS1 Sub-Variant / Collinear):** The residual score correlates with mortality, but remains tightly linked to MS1 ($|\text{partial}\ \rho_{\text{MS1}}| \ge 0.40$), meaning it is a sub-facet of MS1 rather than a novel autonomous state.
- **$H_4$ (True Autonomous IIRS State):** $\text{IIRS}_{\text{resid}}$ demonstrates statistical orthogonality ($|\text{partial}\ \rho_{\text{MS1}}| < 0.40$), is driven by CIITA-independent regulons (e.g. *HIF1A*, *CEBPB*, *RELB*), and confers significant incremental prognostic accuracy ($\Delta\text{AUC} > 0.03$, $p < 0.05$) in predicting 28-day sepsis mortality across discovery and external validation cohorts.

---

## 2. Pre-Frozen Gene Panels

Circularity rule: No genes may be added or removed based on exploratory inspection of the discovery cohort. All panels are frozen as documented below:

1. **MHC-II Panel (`MHCII_score`):**
   *HLA-DRA, HLA-DRB1, HLA-DRB5, HLA-DQA1, HLA-DQB1, HLA-DPA1, HLA-DPB1, CD74, CIITA*
2. **MS1 Panel (`MS1_score`):**
   *RETN, ALPL, CD177, ANXA3, ARG1, IL1R2, S100A12, S100A8, S100A9, MMP8, LCN2, PADI4*
3. **Glycolysis Panel (`GLYC_score`):**
   *SLC2A1, SLC2A3, HK2, PFKP, ALDOA, GAPDH, PGK1, PKM, LDHA, HIF1A*
4. **Alarmin Panel (`ALARM_score`):**
   *S100A8, S100A9, S100A12, HMGB1, NAMPT, IL1B, CLEC5A*
5. **Negative Immune Regulation (`NEGREG_score`):**
   *CD274, HAVCR2, IL10, TGFB1, SOCS3, TNFAIP3*

**Composite Raw Score:**
$$\text{IIRS}_{\text{raw}} = \text{Score}(\text{GLYC} \cup \text{ALARM} \cup \text{NEGREG})$$

---

## 3. Mathematical Residual Formulation

To isolate the unconfounded signal, the raw composite score is regressed against known drivers:

$$\text{IIRS}_{\text{raw}, i} = \beta_0 + \beta_1 \cdot \text{MHCII}_i + \beta_2 \cdot \text{MS1}_i + \beta_3 \cdot \text{SOFA}_i + \epsilon_i$$

The residual is defined as:
$$\text{IIRS}_{\text{resid}, i} = \epsilon_i = \text{IIRS}_{\text{raw}, i} - \widehat{\text{IIRS}}_{\text{raw}, i}$$

Non-linear deviations will be tested via Generalized Additive Models (GAM / cubic regression splines):
$$\text{IIRS}_{\text{raw}, i} = s(\text{MHCII}_i) + s(\text{MS1}_i) + s(\text{SOFA}_i) + \epsilon_i$$

---

## 4. Pre-specified Analytical Thresholds

| Metric | Target / Decision Threshold |
|---|---|
| Partial Spearman Correlation with MS1 | $|\text{partial}\ \rho(\text{IIRS}_{\text{resid}}, \text{MS1} \mid \text{MHCII}, \text{SOFA})| < 0.40$ |
| Multicollinearity (VIF) | $\text{VIF} < 2.5$ for all predictors in full model |
| Incremental Area Under the Curve ($\Delta\text{AUC}$) | $\Delta\text{AUC} > 0.03$ (DeLong test $p < 0.05$) |
| Integrated Discrimination Improvement (IDI) | $\text{IDI} > 0.02$ ($p < 0.05$) |
| Permutation Test (1,000 random gene sets) | Empirical $p_{\text{perm}} < 0.01$ |
| Primary Endpoint | 28-day all-cause mortality |
