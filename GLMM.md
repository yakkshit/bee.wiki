### 1. Hazard Ratio Forest Plot (`95% CI Uncertainty`) — Bug Found & Fixed

You were right: **the labels in Cox Regression and `Hazard Ratio Forest Plot (95% CI Uncertainty)` were being overwritten/hardcoded instead of coming strictly from `key` (or filename).**

#### Why It Happened
1. **Unconditional heuristic remapping in Cox Regression:** [cox_regression.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/survival/cox_regression.py#L148-L202) passed `survival_df[group_col]` through `clean_cohort_name()` and `get_cohort_code()` without reading the dataset's `key` column.
2. **False substring matching & identifier mangling in `clean_cohort_name`:** In [cohort_manager.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/cohort_manager.py#L144-L234), `"5" in s_clean_lower and "2" in s_clean_lower` matched date/batch digits like `FM_261204_05A` (`2` in `261204`, `5` in `05A`), turning all 8 `FM_261204_05A`–`05H` datasets into hardcoded **`5% Acetone 2 µL`**, while other stems (e.g. `FM_261203_04A`) were converted to `'Fm 261203 04A'` via `.title()`. Any CSV `key` containing those substrings was similarly overwritten.
3. **Missing `key` propagation into survival DataFrames:** [tab_multi.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_multi.py#L341-L348) and [tab_survival.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_survival.py#L46-L76) did not pass `'key'` cleanly to `survival_df` (and `tab_survival.py` used raw `fname` and `'Blinded'` when visiting Tab 3 directly).

#### What Was Fixed
- **[cohort_manager.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/cohort_manager.py#L163-L239):**
  - Preserves non-empty CSV `key` values verbatim inside `clean_cohort_name()` and `get_cohort_code()`.
  - Updated 5% / 10% acetone matching to require explicit solvent/concentration cues (`%`, `pct`, `acetone`, `ul`/`um`) instead of bare digits, and stopped `.title()` mangling of clean file stems while keeping the 4 standard agreed cohort mappings intact.
- **[cox_regression.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/survival/cox_regression.py#L15-L45) & [forest_plot.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/survival/forest_plot.py#L28):**
  - Added `_resolve_cox_labels(survival_df, group_col, raw_c_name)` so **Code Name** and Forest Plot y-axis labels (`Covariate`) take the exact CSV `key` first, then non-blinded `cohort_code` / agreed short codes (`COHORT_CODE_NAMES`), and otherwise preserve the raw identifier verbatim.
- **[tab_multi.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_multi.py#L261-L265), [L341-L349](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_multi.py#L341-L349), [L1130-L1139](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_multi.py#L1130-L1139) & [tab_survival.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/tab_survival.py#L46-L70):** Propagates `'key'` onto `individual_bees` / `survival_df` and uses `key` (or clean filename stem) instead of `'Blinded'` / raw `.csv` filename.

#### Verification
- Compiled all modules via `./.venv_run/bin/python -m py_compile` (exit code `0`).
- Verified against all 16 CSVs in `/Users/yakkshit/Downloads/temp/BEES H/10-12-2026/*.csv` (where `key` is empty), key-filled test DataFrames (`"5_2_Rep1"`, `"Control_25C"`, `"10%_Dose_X"`, `"H261118"`, `"My_Custom_Key"`), and the 4 default agreed cohorts:
  - End-to-end `CoxPHFitter` + `_resolve_cox_labels` produced exact labels `['FM_261203_04A (Reference Baseline)', 'FM_261203_04B', 'FM_261203_04C', 'FM_261203_04D']` with zero false `5% Acetone 2 µL` matches, and preserved every filled `key` verbatim.

---

### 2. What is $\beta$ (`beta`) in GLMM?

In [glmm_stats.py](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L215-L254), **$\beta$** is the **fixed-effect regression coefficient** measuring how much a predictor (`Treatment[t]`, `Condition[tp]`, or `Interaction[t × tp]`) shifts the outcome **compared to the reference baseline** (`ref_treat`, `ref_temp`), while accounting for random batch variation ($u_i$).

Its exact meaning and units depend on which of the 3 GLMMs you are reading:

| GLMM Model in App | Link Function | Column in App | Meaning of $\beta$ | $\beta = 0$ (Dashed Line) | $\beta > 0$ vs. $\beta < 0$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1. Food Consumption LMM** ([`fit_gaussian_lmm_consumption`](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L257-L366)) | Identity: $y = X\beta + u_i + \varepsilon$ | `Estimate (β)` | Mean change in intake (**$\mu\text{L}/\text{bee}/\text{day}$**) vs. reference | No difference in intake | **$\beta > 0$**: eats more ($+\beta\ \mu\text{L}$/day)<br>**$\beta < 0$**: eats less |
| **2. Mortality Rate Binomial GLMM** ([`fit_binomial_glmm_mortality`](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L369-L447)) | Logit: $\operatorname{logit}(P(\text{Dead})) = X\beta + u_i$ | `Log-Odds (β)` & `Odds Ratio (e^β)` | Change in **log-odds of death** vs. reference ($e^\beta = \text{OR}$) | Odds Ratio $e^0 = 1$ (no mortality change) | **$\beta > 0$** ($\text{OR}>1$): higher mortality odds<br>**$\beta < 0$** ($\text{OR}<1$): lower mortality odds |
| **3. Survival Frailty Cox GLMM** ([`fit_survival_frailty_cox`](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L450-L499)) | Log-hazard: $h(t)=h_0(t)e^{X\beta}$ | `Log-Hazard (β)` & `Hazard Ratio (HR)` | Change in **log mortality hazard rate** over time vs. reference ($e^\beta = \text{HR}$) | Hazard Ratio $e^0 = 1$ (same survival speed) | **$\beta > 0$** ($\text{HR}>1$): faster mortality / shorter survival<br>**$\beta < 0$** ($\text{HR}<1$): slower mortality / protective |

In the GLMM Forest Plots ([`generate_single_glmm_forest_plot`](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L559-L602) / [`generate_glmm_forest_plot`](file:///Users/yakkshit/Downloads/project/hiwi2/p1/new/modules/core/glmm_stats.py#L605-L660)), horizontal error bars show **$\beta \pm 1.96 \times \text{SE}$** ($95\%\text{ CI}$): if the error bar does not cross `0`, the effect is statistically significant (`*` $p<0.05$, `**` $p<0.01$, `***` $p<0.001$).