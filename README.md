# Bilinear Residual Modeling and Assay-Shift Decomposition on the DrEval Drug Response Benchmark

Companion documentation for four [`elder-plinius/V3R1T4S`](https://github.com/elder-plinius/V3R1T4S) submissions evaluating cell-line, tissue, chemical, cross-study, and ex-vivo drug-response generalization on the **DrEval** benchmark (`drevalpy==1.6.0`, Zenodo data record `23159774`).

## Limitations First

1. **Distant chemical scaffolds collapse near zero:** On `CTRPv2` Leave-Drug-Out (`LDO`), unseen drugs with maximum 2048-bit Morgan ($r=2$) Tanimoto similarity $T_{\max} \le 0.50$ drop to `R^2_norm = +0.00235` (`seed 42`) and `+0.00015` (`seed 1337`). Positive `LDO` signal concentrates in moderate-similarity scaffolds ($T_{\max} \le 0.70$: `+0.04113` / `+0.05700`).
2. **`GDSC2` raw MSE trails the published leaderboard:** On `CTRPv2 -> GDSC2` ([PR #835](https://github.com/elder-plinius/V3R1T4S/pull/835)), raw `MSE = 6.38104 +/- 0.11786` beats same-environment `RandomForest` (`7.35283`) but trails the live DrEval leaderboard (`5.092`).
3. **High across-split dispersion on `LDO`:** On `CTRPv2` `LDO` ([PR #837](https://github.com/elder-plinius/V3R1T4S/pull/837)), fold standard deviation (`0.06930`) exceeds the mean (`+0.06006`, `seed 42`; `+0.06857 +/- 0.06323` on `seed 1337`).
4. **Main contribution is the `p3` assay-offset decomposition:** Uncalibrated all-drug external `R^2_norm` remains negative on `BeatAML2`, `PDX_Bruna`, and `GDSC2` unless plate concentration windows or additive assay shifts are modeled; the primary contribution here is isolating why uncentered-vs-centered `R^2_norm` collapses across studies.

---

## In Plain Language

When drug-response models trained on cancer cell lines (`CTRPv2`) are tested on unseen drugs, unseen tissues, another lab screen (`GDSC2`), primary patient AML blasts (`BeatAML2`), or breast cancer xenografts (`PDX_Bruna`), normalized accuracy (`R^2_norm`) frequently drops below zero even when within-drug cell ranking stays positive.

We evaluated a single bilinear residual model (`SchurBilinearExVivoDRP`) frozen on `CTRPv2` inner 10-fold CV before reading any external response matrix. Strictly single-sample rank-normal gene standardization (`single_row_inductive_max_diff = 0.0`) and separation of biological residuals from plate concentration-window offsets clarify where transfer holds (`LCO`, `LTO`, moderate-distance `LDO`, shared-drug `BeatAML2`) and why uncalibrated external `R^2_norm` turns negative.

---

## Summary of the Four Submissions

All four targets were evaluated under `drevalpy==1.6.0` (10-fold CV). Full prediction CSV bundles and verification scripts are hosted in the linked `V3R1T4S` Pull Requests; local writeups live in [`submissions/`](./submissions/).

| Target & Task | V3R1T4S PR | Local Writeup | Key Results (`drevalpy==1.6.0`, 10-Fold CV) |
| :--- | :--- | :--- | :--- |
| **`dreval-ldo-beat-naive-mean-effects`**<br>Leave-Drug-Out (`CTRPv2`, `495` drugs) | [PR #837](https://github.com/elder-plinius/V3R1T4S/pull/837) | [`README.md`](./submissions/dreval-ldo-beat-naive-mean-effects/README.md) | `R^2_norm = +0.06006 +/- 0.06930` (`seed 42`, `9/10 > 0`, `Pearson_norm = +0.34663`) and `+0.06857 +/- 0.06323` (`seed 1337`) vs. `MultiOmicsNN` (`+0.02347`) and `RF` (`+0.01022`); `+0.00235` / `+0.00015` at `Tanimoto <= 0.50`. |
| **`dreval-lco-ctrpv2-normalized-r2`**<br>Leave-Cell-Line & Tissue-Out (`CTRPv2`) | [PR #836](https://github.com/elder-plinius/V3R1T4S/pull/836) | [`README.md`](./submissions/dreval-lco-ctrpv2-normalized-r2/README.md) | **LCO:** `R^2_norm = +0.17153 +/- 0.03581` (`Pearson_norm = +0.41460`) vs. `EnsembleMF` (`0.12694`) and `RF` (`-1.61938`). **LTO:** `R^2_norm = +0.13506 +/- 0.05483` (`10/10 > 0`; Blood `+0.17243`, Breast `+0.12955`) vs. `MultiOmicsElasticNet` (`0.07279`). |
| **`dreval-exvivo-beataml2-pdx-transfer`**<br>Ex-Vivo (`BeatAML2`, `PDX_Bruna`) | [PR #984](https://github.com/elder-plinius/V3R1T4S/pull/984)<br>*(replaces [#834](https://github.com/elder-plinius/V3R1T4S/pull/834))* | [`README.md`](./submissions/dreval-exvivo-beataml2-pdx-transfer/README.md) | `BeatAML2` `79/154` shared drugs raw `R^2_norm = +0.01186 +/- 0.00550` (`10/10 > 0`, vs. `-0.48996` on `75` unseen). Unlabeled `p3` `(i)+(iii)+(ii)` (`0` target labels) lifts all-drug `R^2_norm` to `+0.05710 +/- 0.00305` (`BeatAML2`) and `+0.10159 +/- 0.00598` (`PDX_Bruna`), `10/10 > 0`. |
| **`dreval-cross-study-ctrpv2-to-gdsc2`**<br>Cross-Study (`CTRPv2 -> GDSC2`) | [PR #835](https://github.com/elder-plinius/V3R1T4S/pull/835) | [`README.md`](./submissions/dreval-cross-study-ctrpv2-to-gdsc2/README.md) | `Pearson_norm = +0.13294 +/- 0.01253` (vs. `RF` `+0.08796`), within-drug ranking `+0.35148` (`2.40x` `RF`), raw `MSE = 6.38104`. Label-free `p3 (i-a)` in-window restriction lifts `R^2_norm` to `+0.03945 +/- 0.01189` (`+0.46402`); 1-param offset `(iii-a)` reaches `-0.00124 +/- 0.00758` (`99.71%` gap to `0`). |

---

## Why External $R^2_{\text{norm}}$ Collapses (3-Line Takeaway)

In `drevalpy`'s `_normalize_metrics_by_mean_effects`, the numerator $\mathrm{SS}_{\text{res}} = \sum (y_i - \hat{y}_i)^2$ is **uncentered**, while the denominator $\mathrm{SS}_{\text{tot}} = \sum ((y_i - n_i) - \overline{y - n})^2$ **centers** the naive residual on the test split.
Any systematic assay offset $\Delta_{\text{assay}} = \overline{y_{\text{test}} - n_{\text{CTRPv2}}} \ne 0$ adds $N \cdot \Delta^2$ to the numerator while subtracting it from the denominator.
Even `NaiveMeanEffectsPredictor` evaluated against itself ($\hat{y} = n$) therefore scores strictly negative on every external cohort (`BeatAML2`: `-0.07339`, `GDSC2`: `-0.17305`, `PDX_Bruna`: `-0.21289`).

See [`docs/METHODS.md`](./docs/METHODS.md) for the `SchurBilinearExVivoDRP` architecture, air-gap protocol, full derivation, and factor-by-factor `p3` breakdown.

---

## How to Reproduce

Each submission directory provides step-by-step commands to verify stored summaries and re-score predictions against official `drevalpy` Zenodo response files:

- **LDO (`PR #837`):** [`submissions/dreval-ldo-beat-naive-mean-effects/RUN_IT_YOURSELF.md`](./submissions/dreval-ldo-beat-naive-mean-effects/RUN_IT_YOURSELF.md)
- **LCO & LTO (`PR #836`):** [`submissions/dreval-lco-ctrpv2-normalized-r2/RUN_IT_YOURSELF.md`](./submissions/dreval-lco-ctrpv2-normalized-r2/RUN_IT_YOURSELF.md)
- **Ex-Vivo (`PR #984`):** [`submissions/dreval-exvivo-beataml2-pdx-transfer/RUN_IT_YOURSELF.md`](./submissions/dreval-exvivo-beataml2-pdx-transfer/RUN_IT_YOURSELF.md)
- **Cross-Study `GDSC2` (`PR #835`):** [`submissions/dreval-cross-study-ctrpv2-to-gdsc2/RUN_IT_YOURSELF.md`](./submissions/dreval-cross-study-ctrpv2-to-gdsc2/RUN_IT_YOURSELF.md)

Each folder contains `README.md`, `HOW_WE_FOUND_IT.md`, `RUN_IT_YOURSELF.md`, `null_test.md` (`500`-permutation null $p = 0.001996$ and Tanimoto stratification), `the-record-we-beat/record.md`, `how-we-built-it/PREREG.md`, and `panel/` notes.

---

## Acknowledgments

Thanks to **[Pliny (`@elder-plinius`)](https://github.com/elder-plinius)** for maintaining **[`elder-plinius/V3R1T4S`](https://github.com/elder-plinius/V3R1T4S)**, and to the **DrEval / `drevalpy` authors** (J. Bernett, P. Iversen, M. List, D. B. Blumenthal, K. Baum, *et al.*, *Nature Communications* 2026, [doi:10.1038/s41467-026-69813-8](https://doi.org/10.1038/s41467-026-69813-8); [dr-eval.github.io](https://dr-eval.github.io/); Zenodo [`10.5281/zenodo.17294726`](https://doi.org/10.5281/zenodo.17294726)).

Independent computational benchmark note: [`github.com/mizopl/we-star`](https://github.com/mizopl/we-star)

<table>
  <tr>
    <td align="center" width="38%">
      <a href="./assets/we_star_constellation_dark.svg">
        <picture>
          <source media="(prefers-color-scheme: dark)" srcset="./assets/we_star_constellation_dark.svg">
          <source media="(prefers-color-scheme: light)" srcset="./assets/we_star_constellation_light.svg">
          <img alt="Obsidian vault constellation" src="./assets/we_star_constellation_light.svg" width="200">
        </picture>
      </a>
    </td>
    <td align="center" width="62%">
      <a href="./assets/we_star_tree_teaser_dark.svg">
        <picture>
          <source media="(prefers-color-scheme: dark)" srcset="./assets/we_star_tree_teaser_dark.svg">
          <source media="(prefers-color-scheme: light)" srcset="./assets/we_star_tree_teaser_light.svg">
          <img alt="we-star reasoning-tree excerpt" src="./assets/we_star_tree_teaser_light.svg" width="380">
        </picture>
      </a>
    </td>
  </tr>
</table>
