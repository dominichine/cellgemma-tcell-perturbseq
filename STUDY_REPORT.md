# STUDY_REPORT.md — Study 1 Final Report: Zero-Shot Evaluation of CellGemma (`google/cellgemma-e4b`) on Primary Human CD4⁺ T-Cell Perturb-seq (`GSE314342`)

**Status**: Study 1 complete and finalized (**\$7.8725 / \$15.00** total reconciled Modal spend across all 10 runs; **\$7.13** under budget; zero active Modal apps; all 25 offline tests passing; Gate 1 and Gate 2 independent Codex audits complete in [REVIEW.md](REVIEW.md)).

---

## Plain-English Guide for Dom

### 1. Purpose of Study 1
We tested whether frozen **CellGemma** (`google/cellgemma-e4b`, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`), trained primarily on immortalized human cell lines (Jurkat, K562, HepG2, and immortalized normal epithelial RPE-1) plus cytokine-stimulated blood cells, transfers zero-shot (after disjoint development-set prompt calibration) to predict CRISPRi knockdown responses across **220 locked held-out genes** (`214` scorable, `639 / 660` pairs) in **primary human CD4⁺ T cells** across resting (`Rest`), 8-hour TCR-stimulated (`Stim8hr`), and 48-hour TCR-stimulated (`Stim48hr`) states from the strictly post-cutoff *Cell* 2026 Marson/Pritchard/Satpathy atlas (`GSE314342`).

### 2. What actually happened (five crisp, independently verified findings)
- **Total spend**: **\$7.87** across the entire study (**\$1.57** Phases 1–2D, **\$6.30** Phase 3 L40S inference for all `10,560` prompts across both arms, **\$0.004** Phase 4A unblinding extraction, **\$0.00** across both Codex audits) — nearly **half** of your \$15.00 cap.
- **Finding 1 — Processed 10x Flex input triggers severe output collapse, and a 326-gene 10x-3' unprobed-reference intervention rescues Stage-1 output structure and recovery:**
  - The processed 18,129-gene `GWCD4i` input omits `1,268` Parse-minus-Flex knowledge-graph genes, including `100` `RPL*`/`RPS*`-prefixed symbols as well as `EEF1A1`, `GAPDH`, `PTMA`, and `PABPC1`. On native processed Flex inputs (`raw_flex`), CellGemma collapsed to zero-down (`+GENE`-only) lists in **`4,038 / 5,280` prompts (`76.5%`)**, hit on-target `-TARGET` in only **`151 / 5,112` scored prompts (`2.95%`)**, and achieved near-zero downstream concordance (`all: -0.0024`; `active >= 20 DE: +0.0425`, `49.9%` sign accuracy).
  - Appending `326` strictly positive unprobed genes (`91` `RPL*`/`RPS*`-prefixed) from a scale-aligned 10x 3' poly-A reference (`flex_rescue_10x3p` — retaining 100% of native measured values and relative ranks before top-1,000 truncation, displacing `178.92` native genes in `Source:` and `175.54` in `Mean Global`) cut zero-down collapse **10.5× (`4,038 → 385` of `5,280` prompts; `76.5% → 7.3%`)**, lifted `-TARGET` recall **4.8× (`151 → 726` of `5,112` prompts; `2.95% → 14.20%`)**, and raised active-regulator downstream recovery by **`+0.175` pooled signed z (`+0.0425 → +0.2176`, 5.12×; `+3.94` percentage points directional accuracy `49.9% → 53.9%`; gene-clustered $p = 0.00020$)**. Because the intervention adds all 326 positive genes simultaneously and changes both `Source:` and `Mean Global prediction:`, this experiment establishes the effect of the full unprobed reference rather than isolating ribosomal genes alone.
- **Finding 2 — Even after full 10x-3' rescue, two simple empirical baselines still beat CellGemma substantially:**
  - **Direct Nadig Jurkat Perturb-seq lookup (`B2`)** beats rescued CellGemma by **`+0.216` pooled z (`+0.2761` vs. `+0.0604`, 4.57×)** across the exact `49` paired scorable genes (`145` pairs; `B2` wins `37 / 49` genes, gene-clustered $p = 0.0020$; active S1 subset `n = 57` pairs / `25` genes: `+0.6010` [`59.4%` sign accuracy] vs. `+0.1917`, descriptive gene-clustered $p = 0.0588$). Even for genes present in the Nadig Jurkat roster, looking up empirical Jurkat t-statistics transfers to primary human CD4⁺ T cells far better than CellGemma's Stage-1 predictions.
  - **A constant state-specific average knockdown vector (`B4`)** estimated from just the `19` scorable development genes (`57` rows) beats rescued CellGemma across the full evaluation set (**`+0.1999` vs. `+0.0492`**, $\Delta = -0.1503$, $p = 4.0 \times 10^{-8}$) and on active regulators (**`+0.5043` vs. `+0.2176`**, $\Delta = -0.2311$, $p = 0.0011$; `61.8%` vs. `53.9%` sign accuracy). Only in `S2b` (`outside Jurkat/K562 rosters`, $p = 0.833$, 95% CI `[-0.192, +0.152]`) and `S4` ($p = 0.173$) did `B4` not show a statistically significant edge (leaving equivalence unresolved).
  - Rescued CellGemma did outperform our locked **all-negative** `B1 STRING-KG` lookup on active pairs (`+0.2176` vs. `-0.2240`, $p = 7.9 \times 10^{-5}$; all genes $p = 0.177$), though Codex's post-hoc sensitivity showed that reversing every `B1` sign ties rescued CellGemma (`+0.2240` vs. `+0.2176`, $p = 0.465$), so outperforming arbitrary graph information remains open without the omitted coexpression-signed STRING comparator.
- **Finding 3 — Modest state-associated concordance appears in `S2`, but target-label shuffling shows gene-specific state rewiring is unproven:**
  - Across all `212` complete genes (`65` inert in all 3 states; `79` inert throughout or in `S4`), matched-vs.-swapped state advantage is null (`+0.0081`, $p = 0.379$).
  - On **active-in-any-state (`n = 85`, `+0.0339`, one-sided $p = 0.034$)** and **canonical T-cell regulators (`S2`, `n = 82`, `+0.0431`, one-sided $p = 0.0028$, `67.1%` positive, leave-one-out range `+0.0315`–`+0.0477`)**, matched states outscored swapped states on average.
  - **Crucial Gate 2 specificity check (Codex)**: Keeping each gene's 3-state prediction triplet intact and permuting *which target gene* it belongs to across 50,000 shuffles still preserved most of the `S2` gain (null mean **`+0.0338`**, 95% range `[+0.0118, +0.0561]`, permutation $p = 0.206$), and target-blind `B4` state means scored `+0.1060`. Moreover, `Pred Stim8hr` scored highest against *all three* observed S2 states, both `Source:` and `Mean Global prediction:` vary across states, and stimulation-gain ranking failed (`Spearman ρ = -0.070` at 8 h, `-0.003` at 48 h). Thus the data support modest state-associated concordance in `S2`, **not** proven gene-specific state adaptation.
- **Finding 4 — Residual list length poorly separates active from inert perturbations and shows weak abstention on low-expression controls:**
  - Measured non-target residual gene count failed to separate active from inert knockdowns (`AUROC = 0.518` Rest, `0.482` Stim8hr, `0.569` Stim48hr).
  - On low-expression `S4` controls (`0 / 624` scored prompts containing the target in `Source:` top-1,000; max baseline control expression `0.000008`–`0.009592` log1p; `56 / 78` pairs inert, `14` intermediate, `8` active), `flex_rescue_10x3p` still emitted **`520.5`–`549.9` measured non-target genes on strictly inert `S4` pairs** (`516.5`–`565.4` across all `S4` pairs; `730`–`786` deduplicated total genes; `1,504`–`1,627` mean output tokens), versus `567.4`–`648.1` for expressed `S2` regulators (`S2 vs S4 AUROC = 0.61–0.70`). Because Stage-1 tokens are residuals relative to the supplied Jurkat global prior and `4,385 / 5,280` rescue prompts (`83.0%`) hit the `2,048`-token cap, this reflects uncalibrated residual-list length and weak abstention rather than calibrated biological DEG counts.
- **Finding 5 — Notable individual wins vs. a reproducible Type I IFN directional inversion:**
  - Selected highlights beating `B4` in specific states include `BCL10` Stim8hr (`+3.459`, `92%` sign accuracy vs. `B4 +2.972`) and `MALT1` Stim48hr (outside Jurkat/K562 rosters: `+2.128`, `85%` vs. `B4 +1.456`), while `IRF4` Stim48hr (`+1.110` vs. `B4 +1.099`) did not pass the on-target QC filter.
  - Conversely, across all **6 QC-verified `STAT2` and `IFNAR2` knockdown pairs**, rescued CellGemma scored strongly negative (`STAT2`: `-1.976` Rest, `-2.317` Stim8hr, `-1.539` Stim48hr, `11%–26%` acc; `IFNAR2`: `-1.209`, `-1.065`, `-0.938`, `23%–32%` acc), ranking `IFI44L`, `MX1`, `IFI6`, and `XAF1` in the positive top-100 opposite all `24 / 24` observed negative signs (`obs z = -11.37` to `-2.40`). The same positive ISG output scored `+1.548` (`73%`) on resting `IRF2` (an IFN repressor), but `-0.255` and `-0.075` on stimulated `IRF2`. While one plausible hypothesis is polarity confusion with Type I IFN stimulation signatures from training, this study establishes the reproducible directional mismatch without proving its training cause.

### 3. Practical Takeaway & Study Closeout
- **Bottom line**: Frozen `google/cellgemma-e4b` is **not ready** as a standalone zero-shot oracle for primary human CD4⁺ T-cell perturbations: processed 10x Flex inputs cause severe output collapse without unprobed-reference rescue, empirical Jurkat lookup (`B2`) and dev-set mean (`B4`) baselines still win overall after rescue, residual-list length does not distinguish active from inert targets, gene-specific state switching remains unproven, and Type I IFN activator knockdowns exhibit reproducible directional inversions. At the same time, the 10x-3' rescue effect (`+0.175` active z-score gain, collapse `76.5% → 7.3%`) and strong targeted predictions (`BCL10`, `MALT1`) highlight concrete engineering levers (assay-aware training, abstention calibration, and knockdown-vs.-stimulation polarity checks) for future cell foundation models.

---

## 1. Cryptographic Provenance & Reconciled Modal Spend

All pre-unblinding locks were committed to Git strictly before opening held-out evaluation outcomes (verified independently in [REVIEW.md](REVIEW.md)):

| Artifact / Stage | Commit / App ID | Verified SHA-256 | Scope / Coverage | Reconciled Cost |
| :--- | :--- | :--- | :--- | :---: |
| Locked 240-Gene Panel ([study1_prereveal_panel_lock.json](results/study1_prereveal_panel_lock.json)) | `42edcd1` (Dec 30 23:49 UTC) | `dba38ac5a8525f7c…` | `20` dev / `220` eval (`0/41` historical overlap) | — |
| Phases 1 + 1B + 2 + 2C + 2D (8 Modal apps) | [study1_final_modal_billing.json](results/study1_final_modal_billing.json) | — | NTC audit, `keep_min_cells` QC, dev-20 calib & rescue | **\$1.5682** |
| Pre-Unblinding Baselines Lock ([phase3_baselines_lock.json](results/phase3_baselines_lock.json)) | `d61226c` (Dec 31 00:33 UTC) | `40ff19ea968dc49b…` | `B1` (`220`), `B2` (`51/52` S1; `OGT` missing), `B4` (`19` dev genes / `57` rows) | \$0.0000 |
| Phase 3 Locked Eval Predictions ([phase3_eval_predictions_lock.json](results/phase3_eval_predictions_lock.json)) | `6b00213` / `ap-OEbDGT4obsaNpZ7hBPjDHk` | `48a39c017bbd041a…` | `10,560` gens (`220 × 3 × 8 × 2`), exact `2/2/2/2` donor balance, `2.34 hr` | **\$6.3004** |
| Phase 4A Post-Lock Unblinding ([phase4_unblinding_audit.json](results/phase4_unblinding_audit.json)) | `a191659` / `ap-5S3gHf1S7W6fjVMgGWfnhd` | `5d52f6698e7d1541…` | `639 / 660` pairs (`96.8%`, `214` genes), `0` non-finite DESeq2 values | **\$0.0039** |
| **Total Study 1 Reconciled Spend** | **10 apps total, 0 active** | — | **\$7.1275 remaining under \$15.00 cap** | **\$7.8725** |

*(Provenance note logged per `D005`: During Phase 2, 5 `obs` summary columns were read into remote container RAM 10 lines before filtering to dev rows and discarding all other rows; zero held-out values were exported, inspected, or used, the extractor was fixed in `9258b17` and verified by Codex's retired `xfail` test, and Dom accepted retaining the fixed locked panel. In Phase 4A, the remote extractor rehashed the on-volume predictions file and checked count and panel SHA before opening `DE_stats.h5ad`, while the local evaluator and Gate 2 audit independently rehashed the local baselines file.)*

---

## 2. Endpoint 1 — Downstream Transcriptional Recovery (`cis` Target Strictly Excluded)

All metrics are computed over `639 / 660` scorable `(gene, state)` pairs (`214 / 220` locked eval genes; `HTN3`, `LSG1`, `NCOR2`, `PAG1`, `RNPS1`, `ZNF541` lacked DE outcomes in all states; `SF1` present only at `Stim8hr`; `MX2` absent at `Stim48hr`; zero backfilling). `481` pairs pass all 4 technical QC criteria (`ontarget_significant`, no neighboring KD, no distal off-target, `>= 50` cells); `182` pairs are active (`>= 20` non-target FDR 10% DEGs) and `316` are inert (`<= 2`).

Under `flex_rescue_10x3p`, `326` strictly positive unprobed genes (`91` `RPL*`/`RPS*`-prefixed) enter the candidate pool, displacing an average of `178.92` native genes from `Source:` top-1,000 (`175.54` from `Mean Global`), reducing target appearances in `Source:` from `859` to `732` across `5,280` prompts while lifting both-sides consensus coverage from `425 / 639` (`66.5%`) to `639 / 639` (`100.0%`).

| Arm / Baseline | Zero-Down Prompts | `-TARGET` Recall | All (`639`) `top100_z` | All `up−dn z` (both / 0-imp) | Active (`182`) `top100_z` | Active `sign_acc` | `S1` (`148`) `top100_z` | `S2a` (`171`) `top100_z` | `S2b` (`75`) `top100_z` | `S3` (`167`) `top100_z` | QC-Ver (`481`) `top100_z` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `raw_flex` (native processed Flex) | `76.5%` (`4,038/5,280`) | `2.95%` (`151/5,112`) | `-0.0024` | `-0.0181` / `-0.0172` | `+0.0425` | `49.9%` | `+0.0164` | `+0.0195` | `+0.0073` | `-0.0391` | `-0.0059` |
| **`flex_rescue_10x3p`** | **`7.3%` (`385/5,280`)** | **`14.20%` (`726/5,112`)** | **`+0.0492`** | **`+0.1082` / `+0.1082`** | **`+0.2176`** | **`53.9%`** | **`+0.0600`** | **`+0.1279`** | **`+0.0734`** | **`-0.0127`** | **`+0.0602`** |
| `B1 STRING-KG` (locked all-negative) | — | — | `-0.0475` | `n/a` / `-0.0475` | `-0.2240` | `48.0%` | `-0.1711` | `-0.1069` | `-0.0933` | `+0.0771` | `-0.0746` |
| `B2 Nadig Jurkat` (`S1` paired, `145` pairs / `49g`) | — | — | — | — | `+0.6010` (`n=57`) | `59.4%` *(all `145p`: `54.9%`)* | **`+0.2761`** *(vs `+0.0604` rescue)* | — | — | — | — |
| `B4 Dev-19 Generic Mean` (state-specific) | — | — | **`+0.1999`** | **`+0.4068` / `+0.4068`** | **`+0.5043`** | **`61.8%`** | **`+0.2404`** | **`+0.3829`** | **`+0.0859`** | **`+0.1044`** | **`+0.2329`** |

**Gene-Clustered Paired Statistical Tests (`top100_mean_signed_z`, 2,000-bootstrap 95% CIs, nominal two-sided Wilcoxon):**
- **`flex_rescue_10x3p` vs. `raw_flex`**: All (`214g`): $\Delta = +0.0511$ `[+0.0127, +0.0903]`, $p = 0.0224$; **Active (`86g`): $\Delta = +0.1811$ `[+0.0862, +0.2829]`, $p = 0.00020$ (`70.9%` genes improved)**; `S2` (`82g`): $\Delta = +0.0955$, $p = 0.0140$; `QC-verified` (`179g`): $\Delta = +0.0692$, $p = 0.0059$.
- **`flex_rescue_10x3p` vs. locked all-negative `B1 STRING-KG`**: All (`214g`): $\Delta = +0.0955$ `[+0.0051, +0.1890]`, $p = 0.177$; Active (`86g`): $\Delta = +0.4017$ `[+0.2048, +0.6149]`, $p = 7.9 \times 10^{-5}$; `S2` (`82g`): $\Delta = +0.2140$, $p = 0.0192$. *(Post-hoc sensitivity from Gate 2: reversing all `B1` signs gives `+0.2240` on active pairs vs. `+0.2176`, $p = 0.465$, so superiority over general graph information remains untested without coexpression-signed STRING.)*
- **`flex_rescue_10x3p` vs. `B2 Nadig Jurkat` (paired on exact 49 covered S1 genes / 145 pairs)**: $\Delta = -0.2131$ `[-0.3856, -0.0760]`, $p = 0.0020$ (`B2` wins `37 / 49` genes; active S1 `n = 25` genes: $\Delta = -0.3107$ `[-0.6161, -0.0331]`, descriptive $p = 0.0588$).
- **`flex_rescue_10x3p` vs. `B4 Dev-19 Generic Mean`**: All (`214g`): $\Delta = -0.1503$ `[-0.2030, -0.0998]`, $p = 4.0 \times 10^{-8}$; Active (`86g`): $\Delta = -0.2311$ `[-0.3551, -0.1056]`, $p = 0.0011$. (`B4` is not significantly different on `S2b` [$p = 0.833$, 95% CI `[-0.192, +0.152]`] or `S4` [$p = 0.173$].)
- **Input-donor prompt sensitivity (scored against pooled outcomes, `flex_rescue_10x3p`)**: Consistent across all 4 healthy NTC input donors (`CE0006864: +0.0289`, `CE0008162: +0.0462`, `CE0008678: +0.0457`, `CE0010866: +0.0492`). This measures sensitivity to the input donor's NTC `Source:` cells rather than per-donor outcome validation.

![Figure 1: 10x Flex Probe-Drop Collapse vs. Rescue and Downstream Recovery Across Strata](results/figures/fig1_rescue_and_strata.png)

---

## 3. Endpoint 2 — 3×3 State Matching (`Rest` vs. `Stim8hr` vs. `Stim48hr`)

| Complete Subset (`flex_rescue_10x3p`) | $n$ Genes | Matched Mean (`top100_z`) | Swapped Mean (`top100_z`) | Diagonal Gain | One-Sided Wilcoxon $p$ | `%` Positive | LOO Range (Min Omits `VAV1`) | `up−dn z` Gain ($p$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| All complete eval genes | `212` | `+0.0494` | `+0.0413` | `+0.0081` | `0.379` | `52.4%` | `+0.0035`–`+0.0097` | `+0.0110` (`0.525`) |
| Active in any state (`>= 20 DE`) | `85` | `+0.1589` | `+0.1250` | `+0.0339` | `0.0340` *(2-sided `0.068`)* | `64.7%` | `+0.0227`–`+0.0383` | `+0.0713` (`0.0371`) |
| `S2` Canonical T-Cell Regulators | `82` | `+0.1113` | `+0.0682` | `+0.0431` | `0.00279` | `67.1%` | `+0.0315`–`+0.0477` | `+0.0737` (`0.0140`) |

- **Gene-specificity audit (Gate 2 permutation check)**: Permuting target labels across the `82` `S2` three-state prediction triplets (`50,000` shuffles, seed `20261231`) yielded a mean null diagonal gain of **`+0.0338`** (95% range `[+0.0118, +0.0561]`, one-sided permutation $p = 0.206$), and target-blind `B4` state means achieved `+0.1060`. In addition, `Pred Stim8hr` scored highest against **all three** observed S2 states (`+0.0457`, `+0.1271`, `+0.2316`), both `Source:` and `Mean Global prediction:` shift with state, and stimulation-gain ranking failed (`Stim8hr − Rest`: $\rho = -0.070$, AUROC `0.428`; `Stim48hr − Rest`: $\rho = -0.003$, AUROC `0.514`). Therefore, `S2` exhibits modest state-associated concordance rather than proven gene-specific state rewiring.

![Figure 2: 3x3 Cross-State Context Switching Heatmaps](results/figures/fig2_context_switching_3x3.png)

---

## 4. Endpoint 3 — Residual List-Length Calibration & Low-Expression Control (`S4`) Audit

- **Actual-prompt `Source:` target presence** (`flex_rescue_10x3p`): `S1 = 11.1%` (`139/1,248`), `S2 = 23.6%` (`475/2,016`), `S3 = 8.8%` (`118/1,344`), **`S4 = 0.0%` (`0 / 672` total prompts; `0 / 624` scored prompts)**. Actual max NTC control expression for the `26` scored `S4` genes ranged from `0.000008` to `0.009592` log1p; of `78` `S4` pairs, `56` were inert (`<= 2` DEGs), `14` intermediate, and `8` active (`>= 20` DEGs).
- **Measured non-target residual gene count calibration (`flex_rescue_10x3p`)**:
  - `Rest`: Active-vs.-Inert AUROC = **`0.518`** (`ρ = +0.026`); mean measured non-target genes `S2 = 592.4` vs. `S4 all = 528.3` (**`S4 inert-only = 520.5`, `n=21`**; `S2 vs S4 AUROC = 0.642`).
  - `Stim8hr`: Active-vs.-Inert AUROC = **`0.482`** (`ρ = -0.044`); `S2 = 567.4` vs. `S4 all = 516.5` (**`S4 inert-only = 542.5`, `n=15`**; `S2 vs S4 AUROC = 0.609`).
  - `Stim48hr`: Active-vs.-Inert AUROC = **`0.569`** (`ρ = +0.143`); `S2 = 648.1` vs. `S4 all = 565.4` (**`S4 inert-only = 549.9`, `n=20`**; `S2 vs S4 AUROC = 0.703`).
- **Length truncation & interpretation**: Mean `S4` deduplicated total genes were `730–786` (`1,504–1,627` output tokens), and `4,385 / 5,280` rescue prompts (`83.0%`) hit the `2,048`-token cap (`897 / 5,280` for `raw_flex`). Because Stage-1 outputs are residuals relative to the supplied Jurkat global prior, these results demonstrate uncalibrated list length and weak abstention on low-expression inert targets (`S4` 1-hop STRING recall `4.78%` vs. `S2` `10.57%`) rather than calibrated false-positive DEG counts. *(Note: `S3`-only AUROCs of `0.67`, `0.55`, `0.25` in Figure 3 reflect tiny active denominators of just `2`, `2`, and `3` genes.)*

![Figure 3: Endpoint 3 List-Length Calibration & Low-Expression Control Audit](results/figures/fig3_activity_and_s4_audit.png)

---

## 5. Selected Case Studies: Highlighted Wins vs. Type I IFN Directional Inversions

| Gene (Roster Tag) | State | Obs DEGs (QC) | `flex_rescue_10x3p` `top100_z` (`acc`) | `B4` Mean `top100_z` | Observed Pattern |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`BCL10`** (`S2a`, K562 roster) | `Stim8hr` | `3,455` (`QC+`) | **`+3.459` (`92%`)** | `+2.972` | Exceeds `B4`; aligns with TCR/CBM blockade (`+LIMD2/+FYB1/+SLFN5/+LCK`, `-HSPD1/-HSPE1/-EIF4A1/-NME1`) |
| **`MALT1`** (`S2b`, outside Jurkat/K562) | `Stim48hr` | `1,411` (`QC+`) | **`+2.128` (`85%`)** | `+1.456` | Exceeds `B4` outside both checked rosters (`+PTPRC/+FYB1/+CD3D`, `-HSPD1/-CCT6A/-MTHFD2`) |
| **`PTPRC`** (`S2a`, K562 roster) | `Stim8hr` | `2,254` (`QC+`) | `+2.491` (`80%`) | `+3.550` | Strong concordance (`+LIMD2/+MYL12A/+GIMAP7`, `-HSPD1/-DUSP4/-CD83/-IFNG`), though below `B4` |
| **`VAV1`** (`S2a`, K562 roster) | `Stim48hr` | `3,574` (`QC+`) | `+1.545` (`70%`) | `+2.820` | Largest matched-state gain (`+0.9766`); captures `-IL2RA` (`-7.3`), `-DDIT4` (`-5.0`), `+TCF7` |
| **`IRF4`** (`S2a`, K562 roster) | `Stim48hr` | `498` (`QC−`) | `+1.110` (`71%`) | `+1.099` | Marginal `+0.011` edge over `B4` (failed on-target significance QC); captures `+NKG7/+GNLY/+PRF1/+CTSW` |
| **`IRF2`** (`S2a`, IFN repressor) | `Rest` / `8h` / `48h` | `86 / 240 / 65` | `+1.548` (`73%`) / `-0.255` / `-0.075` | `+0.381` (Rest) | Positive ISG alignment at `Rest` (`+ISG15 +7.9`, `+SAMD9L +6.0`, `+IFI6 +4.8`, `+MX1 +3.5`), negative under stimulation |
| **`IFNAR2`** (`S2a`, IFN receptor) | `Rest` / `8h` / `48h` | `24 / 20 / 16` (`all QC+`) | **`-1.209` / `-1.065` / `-0.938`** (`23%–32%`) | `+0.851` / `+0.286` / `+0.201` | Reproducible directional inversion: ranks `IFI44L`, `MX1`, `IFI6`, `XAF1` positive opposite negative observed z |
| **`STAT2`** (`S2a`, IFN activator) | `Rest` / `8h` / `48h` | `42 / 32 / 20` (`all QC+`) | **`-1.976` / `-2.317` / `-1.539`** (`11%–26%`) | `+0.557` / `+0.265` / `+0.009` | Worst directional mismatch: `IFI44L`/`MX1`/`IFI6`/`XAF1` positive opposite all 24 observed `STAT2`/`IFNAR2` signs (`z = -11.37` to `-2.40`) |

*(Epistemic note: The 6 negative `STAT2`/`IFNAR2` scores and 24/24 inverted canonical ISG signs are a robust, reproducible empirical failure in this readout; attributing them specifically to cytokine-stimulation training polarity remains an untested hypothesis.)*

---

## 6. Scope Limitations & Omitted Protocol Analyses

To keep the record completely transparent relative to [protocol.md](protocol.md):
1. **Unimplemented secondary/exploratory comparators**: Unsigned / baseline-coexpression-signed `B1 STRING-KG`, per-donor outcome validation using `GWCD4i.DE_stats.by_donors.h5mu`, exploratory Stage-2 continuous decoder fitting on dev-20, and top-50 contrast / directional NES / replicate-consistency Z summary tables were not run in this study release.
2. **Measured gene universe**: The evaluator scored all `10,282` DESeq2 measured genes (`10,252` in the KG vocabulary intersection; Gate 2 confirmed enforcing `10,252` leaves all rankings intact and shifts paired `B2` by `-0.000025`).
3. **Training-exposure qualification**: `GSE314342` postdates Gemma 4's January 2025 cutoff and is absent from CellGemma's 10 listed perturbation training datasets, though checking only the Nadig Jurkat and Replogle K562 rosters cannot certify whether individual `S2b` symbols appeared in any other CellGemma training dataset.

---

## 7. Key Machine-Readable Outputs

- Full summary metrics & paired tests: [results/phase4_final_eval_summary.json](results/phase4_final_eval_summary.json)
- Per-`(arm, gene, state)` score table (`1,278` rows): [results/phase4_per_pair_scores.csv](results/phase4_per_pair_scores.csv)
- Reconciled final Modal billing: [results/study1_final_modal_billing.json](results/study1_final_modal_billing.json)
- Independent Gate 2 audit & verification record: [REVIEW.md](REVIEW.md)
- Figures: [fig1_rescue_and_strata.png](results/figures/fig1_rescue_and_strata.png), [fig2_context_switching_3x3.png](results/figures/fig2_context_switching_3x3.png), [fig3_activity_and_s4_audit.png](results/figures/fig3_activity_and_s4_audit.png)
