# Methods: `SchurBilinearExVivoDRP` & Cross-Study $R^2_{\text{norm}}$ Assay-Shift Decomposition

This technical note accompanies [`README.md`](../README.md) and documents the unified model architecture, the two-stage evaluation air-gap, the algebraic $R^2_{\text{norm}}$ assay-offset decomposition (`p3`), and the Tanimoto chemical-distance stratification across `CTRPv2`, `GDSC2`, `BeatAML2`, and `PDX_Bruna` (`drevalpy==1.6.0`, Zenodo data record `23159774`).

## 1. Two-Stage Evaluation Air-Gap

1. **In-Domain Development (`CTRPv2`, $N = 398,334$ pairs, $829$ cell lines, $495$ drugs):** All model design, feature engineering, and hyperparameter selection were performed exclusively on `CTRPv2` (`10`-fold `LCO`, `LTO`, and `LDO`).
2. **Pre-Registration Freeze:** Model code, preprocessing, and hyperparameters were frozen on `2026-10-29T16:54:12Z` (`preregistration_lock.json`) before reading any external response matrix (`GDSC2`, `BeatAML2`, `PDX_Bruna`).
3. **Single-Pass External Evaluation:** The frozen model was evaluated once across `BeatAML2`, `PDX_Bruna`, and `GDSC2` without post-hoc re-fitting or hyperparameter changes.

## 2. Inductive Bilinear Residual Architecture (`SchurBilinearExVivoDRP`)

1. **Single-Sample Inductive Expression Standardization:** Raw gene expression is transformed strictly within each individual sample via a van der Waerden rank-normal map $\Phi^{-1}(\mathrm{rank}(x_i)/(G+1))$, combined with log-z standardization, 11 PROGENy pathway scores, and 256 BIONIC PPI embeddings. Because standardization uses only the genes of a single sample (`single_row_inductive_max_diff = 0.0`), it removes affine platform shifts between `CTRPv2` RNA-seq, `GDSC2` Affymetrix microarrays, and `BeatAML2` clinical RNA-seq without leaking test-cohort statistics.
2. **Exact Residualization Against `NaiveMeanEffectsPredictor`:** On every training fold, responses are decomposed into the exact training `NaiveMeanEffectsPredictor` additive baseline ($\mu_0 + a_c + b_d$) plus a biological interaction residual $R_{c,d} = y_{c,d} - n_{c,d}^{\text{train}}$.
3. **Coupled Cell-Line and Multi-View Chemical Kernels:**
   - **Known drugs (`LCO`, `LTO`, cross-study, ex-vivo):** Per-drug spectral Ridge and a shared low-rank bilinear/GBDT head predict $R_{c,d}$ from the cell-line representation, weighted by a lineage-similarity kernel over training tissues.
   - **Unseen drugs (`LDO`):** A multi-view chemical kernel ridge head combines 2048-bit Morgan ($r=2$) Tanimoto similarity, ChemBERTa embeddings, and MolGNet graph embeddings to transfer cell-line sensitivity profiles across chemical space.
   - **Empirical-Bayes Shrinkage Gate:** Attenuates residual predictions back toward the naive baseline when a test cell line or compound has low similarity to the training support.

## 3. Algebraic Derivation: Why Uncalibrated External $R^2_{\text{norm}}$ Collapses (`p3`)

In `drevalpy`'s `_normalize_metrics_by_mean_effects`, normalized $R^2$ is defined as:

$$R^2_{\text{norm}}(y, \hat{y}; n) = 1 - \frac{\sum_{i=1}^N (y_i - \hat{y}_i)^2}{\sum_{i=1}^N \big((y_i - n_i) - \overline{(y - n)}\big)^2}$$

The numerator $\mathrm{SS}_{\text{res}}$ is **uncentered**, whereas the denominator $\mathrm{SS}_{\text{tot}}$ centers the naive residual $y_i - n_i$ on the test split. When transferring from `CTRPv2` (CellTiter-Glo luminescence) to an external study with a systematic assay or viability offset $\Delta_{\text{assay}} = \overline{y_{\text{test}} - n_{\text{CTRPv2}}} \ne 0$, any uncalibrated predictor incurs an additive bias $N \cdot \Delta^2$ in the numerator that is subtracted out of the denominator.

Consequently, **even `NaiveMeanEffectsPredictor` evaluated against itself ($\hat{y} = n$) yields strictly negative $R^2_{\text{norm}}$ on every external cohort**:
- **`BeatAML2`:** $R^2_{\text{norm}}(y, n; n) = -0.07339 \pm 0.00203$ ($\Delta_{\text{assay}} = -0.3547$, offset bias $= 6.84\%$ of $\mathrm{SS}_{\text{tot}}$).
- **`GDSC2`:** $R^2_{\text{norm}}(y, n; n) = -0.17305 \pm 0.00289$ ($\Delta_{\text{assay}} = -0.8804$, offset bias $= 42.33\%$ of $\mathrm{SS}_{\text{tot}}$).
- **`PDX_Bruna`:** $R^2_{\text{norm}}(y, n; n) = -0.21289 \pm 0.01246$ ($\Delta_{\text{assay}} = -0.5789$, offset bias $= 17.51\%$ of $\mathrm{SS}_{\text{tot}}$).

## 4. Factor-by-Factor External Decomposition & Tanimoto Stratification

### A. Ex-Vivo Transfer (`BeatAML2` & `PDX_Bruna`, PR #984)
- **Cohort sizes:** `BeatAML2` ($19,823$ feature-valid pairs across $484$ primary AML patient samples and $154$ drugs: $79$ shared, $75$ unseen); `PDX_Bruna` ($1,046$ pairs across $25$ breast cancer PDX models and $100$ drugs: $49$ shared, $51$ unseen).
- **Raw uncalibrated shared vs. unseen drugs on `BeatAML2`:** Shared drugs ($79/154$, $11,901$ pairs/split) reach $R^2_{\text{norm}} = +0.01186 \pm 0.00550$ (`10/10` splits $> 0$, $\text{Pearson}_{\text{norm}} = +0.18519 \pm 0.01202$, $\text{Spearman}_{\text{norm}} = +0.31011 \pm 0.02152$), compared to $-0.48996 \pm 0.01551$ on the $75$ unseen drugs ($N = 7,922$).
- **Strictly unlabeled `p3` decomposition (`0` ex-vivo $y_{\text{true}}$ touches):** Estimated solely from `CTRPv2` training splits and unlabeled ex-vivo features/plate bounds:
  - **(i) Assay concentration-window Fixed-Effect (`FE`) shift:** Dominant single factor on both cohorts: $+0.01286 \pm 0.00444$ (`10/10 > 0`, $\Delta\text{MSE} = -1.5013$) on all $19,823$ `BeatAML2` rows; $-0.02490 \pm 0.01705$ ($\Delta\text{MSE} = -4.1895$) on `PDX_Bruna`.
  - **(iii) Drug-overlap prior:** $-0.00075 \pm 0.00590$ ($\Delta\text{MSE} = -1.3121$) on `BeatAML2`.
  - **(ii) Expression-platform shift:** $-0.22024 \pm 0.01500$ ($\Delta\text{MSE} = -1.9630$) on `PDX_Bruna`.
  - **Combined `(i) + (iii) + (ii)`:** Lifts all-drug $R^2_{\text{norm}}$ to $+0.05710 \pm 0.00305$ (`10/10 > 0`, $\text{Pearson}_{\text{norm}} = +0.24186$) on `BeatAML2` and $+0.10159 \pm 0.00598$ (`10/10 > 0`, $\text{Pearson}_{\text{norm}} = +0.35691$) on `PDX_Bruna`.

### B. Cross-Study Transfer (`CTRPv2 -> GDSC2`, PR #835)
- **Cohort size:** $40,292.4 \pm 389.4$ cell-line-disjoint test pairs/split ($47,296$ total shared-drug pairs across $509$ cell lines and $118$ shared drugs).
- **Raw metrics vs. same-environment `RandomForest`:** $\text{Pearson}_{\text{norm}} = +0.13294 \pm 0.01253$ (vs. `RF` `+0.08796`), $\text{Spearman}_{\text{norm}} = +0.17419 \pm 0.00773$ (vs. `RF` `+0.11258`), $\text{MSE} = 6.38104 \pm 0.11786$ (vs. `RF` `7.35283`, though trailing the live leaderboard `5.092`), and within-drug cross-cell-line $\text{Pearson} = +0.35148$ ($2.40\times$ `RF` `+0.14620`, $1.30\times$ `RawPlatformKRR` `+0.27102`).
- **Isolated `p3` mechanisms (official $\mathrm{SS}_{\text{tot}}$ fixed):**
  - **(i-a) Label-free in-window prediction restriction ($\ln d_{\min} \le \hat{y} \le \ln d_{\max}$, $19,118.6$ rows/split, `0` GDSC2 labels):** Lifts $R^2_{\text{norm}}$ by $+0.46402$ to $+0.03945 \pm 0.01189$ ($\text{Pearson}_{\text{norm}} = +0.36026$, $\text{MSE} = 2.63072$, `-58.77%`).
  - **(iii-a) 1-parameter additive assay-offset calibration (all $40,292.4$ rows/split):** Lifts $R^2_{\text{norm}}$ by $+0.42333$ to $-0.00124 \pm 0.00758$ (`99.71%` of gap to `0` closed; $+0.00885 \pm 0.00760$ for 2-param OLS; $+0.01781 \pm 0.00353$ for 2-param affine residual).
  - **(ii-a) Cell-line overlap restriction:** Closes only $+0.01346$ (`3.17%`).

### C. Chemical-Distance Stratification on Leave-Drug-Out (`CTRPv2 LDO`, PR #837)
Filtering test compounds by maximum 2048-bit Morgan ($r=2$) Tanimoto similarity $T_{\max}$ to any training drug shows that transfer degrades steadily with scaffold distance:
- All unseen drugs: $+0.06006 \pm 0.06930$ (`seed 42`, $\text{Pearson}_{\text{norm}} = +0.34663$, $9/10$ splits $> 0$) / $+0.06857 \pm 0.06323$ (`seed 1337`, $\text{Pearson}_{\text{norm}} = +0.35272$, $9/10$ splits $> 0$).
- $T_{\max} \le 0.85$: $+0.06012$ (`seed 42`) / $+0.06843$ (`seed 1337`).
- $T_{\max} \le 0.70$: $+0.04113$ (`seed 42`) / $+0.05700$ (`seed 1337`).
- $T_{\max} \le 0.50$ (distant scaffolds): $+0.00235$ (`seed 42`) / $+0.00015$ (`seed 1337`).
