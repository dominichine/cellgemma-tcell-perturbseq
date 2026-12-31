# CellGemma on primary human CD4⁺ T-cell Perturb-seq

## Plain-English Guide

**The largest change was in the lists CellGemma produced.** Adding Jurkat control values cut the share of completions with no parsed negative residual from **4,038/5,280 (76.5%) to 385/5,280 (7.3%)**. On draws with scorable outcomes, the knocked-down gene itself appeared with a negative sign in **151/5,112 (2.95%) vs 726/5,112 (14.20%)**. We excluded that target from all downstream scores.

**The gain in downstream directional agreement was smaller.** Across 182 active target–state pairs (at least 20 other differentially expressed genes at 10% false discovery rate), mean top-100 agreement rose from **49.9% to 53.9%**. The unrounded difference was **3.94 percentage points**. A simple state-specific average of 19 separate development knockdowns (B4, 57 target–state rows) achieved **61.8%**.

**The output limit matters.** Each original Stage 1 completion allowed **2,048 generated tokens**. The [model card recommends 8,192](https://huggingface.co/google/cellgemma-e4b#best-practices). Native and supplemented runs hit the cap in 17.0% and 83.0% of draws, respectively. The original [development comparison](results/phase2_dev_calibration_summary.json) tested 2,048 and 4,096 prefixes on native inputs only. See the [stop counts](#original-output-limit) and the separate [post hoc paired comparison](#paired-token-sensitivity).

### Purpose and design

We tested whether frozen `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) could predict the response to gene knockdown in primary human CD4⁺ T cells at rest (`Rest`) and after 8 or 48 hours of TCR stimulation (`Stim8hr` and `Stim48hr`). The post-cutoff atlas is from Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al., *Cell* 2026, [GSE314342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314342). Zero-shot here means frozen weights on the held-out evaluation after prompt calibration on a disjoint 20-gene development set. The model's training data include cell lines and cytokine-stimulated blood cells.

The [protocol](protocol.md) was fixed in the repository and [predictions](results/phase3_eval_predictions_lock.json) were locked before unblinded evaluation. These local commitments do not establish formal public preregistration. Section 1 records the earlier development extraction issue. The [Codex audit](REVIEW.md) reproduced all 1,278 model score rows and recommended narrower interpretations. The original study closed at **US$7.87249503 of US$15.00**, with 25 archive-backed tests passing at closeout. Current [test counts and requirements](README.md#reproduce-offline) include the new analyses.

### What the comparison shows

- **Input composition.** The 18,129-gene processed matrix lacked 1,268 knowledge-graph symbols present in the Parse comparison, including 100 with RPL/RPS prefixes and EEF1A1, GAPDH, PTMA and PABPC1. The paired intervention added scaled positive values from Jurkat 10x 3′ controls for **326 genes absent from the processed 10x Flex matrix**, **91** with RPL/RPS prefixes. Native values and relative order were preserved before truncation. The new values displaced **178.92** native entries on average from the top 1,000 in `Source:` and **175.54** in `Mean Global prediction:`. The design cannot determine physical probe absence, isolate a ribosomal cause or assign the effect to either list separately.
- **Signed z.** This score gives more influence to large observed effects. On the 182 active pairs it rose from +0.0425 to +0.2176 (pair mean gain +0.1751). Averaging differences within each of 86 genes first gave +0.1811 (nominal two-sided Wilcoxon p = 0.00020). That test concerns signed z. The 3.94-point change in directional agreement is descriptive.
- **Baselines.** B4 scored +0.5043 on active pairs and +0.1999 across all 639 pairs, ahead of supplemented CellGemma (+0.2176 and +0.0492). Direct Jurkat lookup (B2) also led on its 145 paired observations (+0.2761 vs +0.0604, 37/49 genes). The comparison with the all-negative graph rule (B1) depends strongly on the choice of sign. Reversing its signs in the audit yielded +0.2240 on the 182 active pairs, close to the supplemented score of +0.2176 (p = 0.465).
- **Cell state and list length.** Among 82 canonical T-cell regulators, matching the state helped (+0.0431, p = 0.0028). Permuting target labels retained much of that gain (+0.0338 on average, permutation p = 0.206). Gene-specific adaptation remains unresolved. Measured list length poorly separated active from inert cases (AUROC 0.48–0.57). Even the 56 inert low-expression control pairs averaged 520.5–549.9 measured non-target entries per draw across states.
- **Selected cases.** BCL10 at 8 h and MALT1 at 48 h beat B4. STAT2 and IFNAR2 showed repeated sign mismatches. [Figure 4](#ifn-ranks) puts these post hoc observations in the full distribution of original scores.

### Practical takeaway

For this readout, retain the empirical baselines and evaluate direction directly. A longer or more balanced residual list alone gives little guidance on the accuracy of a particular knockdown. Study 1 and both Codex audits are complete. The ten-target follow-up is complete. Its [separate charges](results/token_sensitivity/cost.json) total US$1.15135489 posted against US$5.00, subject to billing lag.

---

## 1. Cryptographic Provenance & Reconciled Modal Spend

The [Codex audit](REVIEW.md) checked the Git history and file hashes. The locks below preceded the Phase 4 outcome extraction. The Phase 2 exception is described below the table.

| Artifact / Stage | Commit / Record | Verified SHA-256 | Scope / Coverage | Reconciled Cost |
| :--- | :--- | :--- | :--- | :---: |
| Locked 240-Gene Panel ([study1_prereveal_panel_lock.json](results/study1_prereveal_panel_lock.json)) | `42edcd1` (Dec 30 23:49 UTC) | `dba38ac5a8525f7c…` | `20` dev / `220` eval (`0/41` historical overlap) | — |
| Phases 1 + 1B + 2 + 2C + 2D (8 Modal apps) | [study1_final_modal_billing.json](results/study1_final_modal_billing.json) | — | NTC audit, `keep_min_cells` QC, dev-20 calib & rescue | **\$1.5682** |
| Pre-Unblinding Baselines Lock ([phase3_baselines_lock.json](results/phase3_baselines_lock.json)) | `d61226c` (Dec 31 00:33 UTC) | `40ff19ea968dc49b…` | `B1` (`220`), `B2` (`51/52` S1; `OGT` missing), `B4` (`19` dev genes / `57` rows) | \$0.0000 |
| Phase 3 Locked Eval Predictions ([phase3_eval_predictions_lock.json](results/phase3_eval_predictions_lock.json)) | `6b00213` | `48a39c017bbd041a…` | `10,560` gens (`220 × 3 × 8 × 2`), exact `2/2/2/2` donor balance, `2.34 hr` | **\$6.3004** |
| Phase 4A Post-Lock Unblinding ([phase4_unblinding_audit.json](results/phase4_unblinding_audit.json)) | `a191659` | `5d52f6698e7d1541…` | `639 / 660` pairs (`96.8%`, `214` genes), `0` non-finite DESeq2 values | **\$0.0039** |
| **Total Study 1 Reconciled Spend** | **10 apps at closeout** | — | **\$7.1275 remaining under \$15.00 cap** | **\$7.8725** |

*(Provenance note logged per `D005`: During Phase 2, 5 `obs` summary columns were read into remote container RAM 10 lines before filtering to dev rows and discarding all other rows; zero held-out values were exported, inspected, or used, the extractor was fixed in `9258b17` and verified by Codex's retired `xfail` test, and Dom accepted retaining the fixed locked panel. In Phase 4A, the remote extractor rehashed the on-volume predictions file and checked count and panel SHA before opening `DE_stats.h5ad`, while the local evaluator and Gate 2 audit independently rehashed the local baselines file.)*

---

## 2. Endpoint 1 — Downstream Transcriptional Recovery (`cis` Target Strictly Excluded)

Downstream metrics use `639 / 660` scorable `(gene, state)` pairs (`214 / 220` locked eval genes; `HTN3`, `LSG1`, `NCOR2`, `PAG1`, `RNPS1`, `ZNF541` lacked DE outcomes in all states; `SF1` present only at `Stim8hr`; `MX2` absent at `Stim48hr`; zero backfilling). `481` pairs pass all 4 technical QC criteria (`ontarget_significant`, no neighboring KD, no distal off-target, `>= 50` cells); `182` pairs are active (`>= 20` non-target FDR 10% DEGs) and `316` are inert (`<= 2`).

Under `flex_rescue_10x3p`, `326` positive scaled Jurkat 10x 3′ control values for genes absent from the processed 10x Flex matrix (`91` `RPL*`/`RPS*`-prefixed) enter the candidate pool, displacing an average of `178.92` native genes from `Source:` top-1,000 (`175.54` from `Mean Global prediction:`), reducing target appearances in `Source:` from `859` to `732` across `5,280` prompts while lifting both-sides consensus coverage from `425 / 639` (`66.5%`) to `639 / 639` (`100.0%`).

| Arm / Baseline | No negative entry | `-TARGET` Recall | All (`639`) `top100_z` | All `up−dn z` (both / 0-imp) | Active (`182`) `top100_z` | Active `sign_acc` | `S1` (`148`) `top100_z` | `S2a` (`171`) `top100_z` | `S2b` (`75`) `top100_z` | `S3` (`167`) `top100_z` | QC-Ver (`481`) `top100_z` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `raw_flex` (native processed Flex) | `76.5%` (`4,038/5,280`) | `2.95%` (`151/5,112`) | `-0.0024` | `-0.0181` / `-0.0172` | `+0.0425` | `49.9%` | `+0.0164` | `+0.0195` | `+0.0073` | `-0.0391` | `-0.0059` |
| **`flex_rescue_10x3p`** | **`7.3%` (`385/5,280`)** | **`14.20%` (`726/5,112`)** | **`+0.0492`** | **`+0.1082` / `+0.1082`** | **`+0.2176`** | **`53.9%`** | **`+0.0600`** | **`+0.1279`** | **`+0.0734`** | **`-0.0127`** | **`+0.0602`** |
| `B1 STRING-KG` (locked all-negative) | — | — | `-0.0475` | `n/a` / `-0.0475` | `-0.2240` | `48.0%` | `-0.1711` | `-0.1069` | `-0.0933` | `+0.0771` | `-0.0746` |
| `B2 Nadig Jurkat` (`S1` paired, `145` pairs / `49g`) | — | — | — | — | `+0.6010` (`n=57`) | `59.4%` *(all `145p`: `54.9%`)* | **`+0.2761`** *(vs `+0.0604` supplemented)* | — | — | — | — |
| `B4 Dev-19 Generic Mean` (state-specific) | — | — | **`+0.1999`** | **`+0.4068` / `+0.4068`** | **`+0.5043`** | **`61.8%`** | **`+0.2404`** | **`+0.3829`** | **`+0.0859`** | **`+0.1044`** | **`+0.2329`** |

**Gene-Clustered Paired Statistical Tests (`top100_mean_signed_z`, 2,000-bootstrap 95% CIs, nominal two-sided Wilcoxon):**
- **`flex_rescue_10x3p` vs. `raw_flex`**: All (`214g`): $\Delta = +0.0511$ `[+0.0127, +0.0903]`, $p = 0.0224$; **Active (`86g`): $\Delta = +0.1811$ `[+0.0862, +0.2829]`, $p = 0.00020$ (`70.9%` genes improved)**; `S2` (`82g`): $\Delta = +0.0955$, $p = 0.0140$; `QC-verified` (`179g`): $\Delta = +0.0692$, $p = 0.0059$.
- **`flex_rescue_10x3p` vs. locked all-negative `B1 STRING-KG`**: All (`214g`): $\Delta = +0.0955$ `[+0.0051, +0.1890]`, $p = 0.177$; Active (`86g`): $\Delta = +0.4017$ `[+0.2048, +0.6149]`, $p = 7.9 \times 10^{-5}$; `S2` (`82g`): $\Delta = +0.2140$, $p = 0.0192$. *(Post-hoc sensitivity from Gate 2: reversing all `B1` signs gives `+0.2240` on active pairs vs. `+0.2176`, $p = 0.465$, so superiority over general graph information remains untested without coexpression-signed STRING.)*
- **`flex_rescue_10x3p` vs. `B2 Nadig Jurkat` (paired on exact 49 covered S1 genes / 145 pairs)**: $\Delta = -0.2131$ `[-0.3856, -0.0760]`, $p = 0.0020$ (`B2` wins `37 / 49` genes; active S1 `n = 25` genes: $\Delta = -0.3107$ `[-0.6161, -0.0331]`, descriptive $p = 0.0588$).
- **`flex_rescue_10x3p` vs. `B4 Dev-19 Generic Mean`**: All (`214g`): $\Delta = -0.1503$ `[-0.2030, -0.0998]`, $p = 4.0 \times 10^{-8}$; Active (`86g`): $\Delta = -0.2311$ `[-0.3551, -0.1056]`, $p = 0.0011$. (`B4` is not significantly different on `S2b` [$p = 0.833$, 95% CI `[-0.192, +0.152]`] or `S4` [$p = 0.173$].)
- **Input-donor prompt sensitivity.** Using the four control donors separately in the supplemented prompts gave mean signed z of +0.0289, +0.0462, +0.0457 and +0.0492 against pooled outcomes. Each score tests sensitivity to the control input. Donor-specific outcomes were unavailable to this comparison.

![Figure 1. Supplementation reduced the share of outputs with no negative entry and increased on-target recall. Downstream signed-z scores vary by stratum.](results/figures/fig1_rescue_and_strata.png)

*Figure 1. Legacy “Probe-Drop”, “Unprobed Rescue” and “rescue” labels denote native processed inputs and the paired supplementation described above. “Zero-Down” means no parsed negative residual. “Unseen” describes roster membership only. S1 bars use 148 pairs and the B2 diamond uses the 145 with lookup coverage.*

---

## 3. Endpoint 2 — 3×3 State Matching (`Rest` vs. `Stim8hr` vs. `Stim48hr`)

| Complete Subset (`flex_rescue_10x3p`) | $n$ Genes | Matched Mean (`top100_z`) | Swapped Mean (`top100_z`) | Diagonal Gain | One-Sided Wilcoxon $p$ | `%` Positive | LOO Range (Min Omits `VAV1`) | `up−dn z` Gain ($p$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| All complete eval genes | `212` | `+0.0494` | `+0.0413` | `+0.0081` | `0.379` | `52.4%` | `+0.0035`–`+0.0097` | `+0.0110` (`0.525`) |
| Active in any state (`>= 20 DE`) | `85` | `+0.1589` | `+0.1250` | `+0.0339` | `0.0340` *(2-sided `0.068`)* | `64.7%` | `+0.0227`–`+0.0383` | `+0.0713` (`0.0371`) |
| `S2` Canonical T-Cell Regulators | `82` | `+0.1113` | `+0.0682` | `+0.0431` | `0.00279` | `67.1%` | `+0.0315`–`+0.0477` | `+0.0737` (`0.0140`) |

- **Gene-specificity audit (Gate 2 permutation check)**: Permuting target labels across the `82` `S2` three-state prediction triplets (`50,000` shuffles, seed `20261231`) yielded a mean null diagonal gain of **`+0.0338`** (95% range `[+0.0118, +0.0561]`, one-sided permutation $p = 0.206$), and target-blind `B4` state means achieved `+0.1060`. In addition, `Pred Stim8hr` scored highest against **all three** observed S2 states (`+0.0457`, `+0.1271`, `+0.2316`), both `Source:` and `Mean Global prediction:` shift with state, and stimulation-gain ranking failed (`Stim8hr − Rest`: $\rho = -0.070$, AUROC `0.428`; `Stim48hr − Rest`: $\rho = -0.003$, AUROC `0.514`). Therefore, `S2` exhibits modest state-associated concordance rather than proven gene-specific state rewiring.

Of the 212 complete targets, 65 were inert in all states and 79 were either inert throughout or in S4. The heatmaps use different colour scales.

![Figure 2. Mean signed z by prediction and observation state, with different colour scales across panels.](results/figures/fig2_context_switching_3x3.png)

---

## 4. Endpoint 3 — Residual List-Length Calibration & Low-Expression Control (`S4`) Audit

- **Actual-prompt `Source:` target presence** (`flex_rescue_10x3p`): `S1 = 11.1%` (`139/1,248`), `S2 = 23.6%` (`475/2,016`), `S3 = 8.8%` (`118/1,344`), **`S4 = 0.0%` (`0 / 672` total prompts; `0 / 624` scored prompts)**. Actual max NTC control expression for the `26` scored `S4` genes ranged from `0.000008` to `0.009592` log1p; of `78` `S4` pairs, `56` were inert (`<= 2` DEGs), `14` intermediate, and `8` active (`>= 20` DEGs).
- **Measured non-target residual gene count calibration (`flex_rescue_10x3p`)**:
  - `Rest`: Active-vs.-Inert AUROC = **`0.518`** (`ρ = +0.026`); mean measured non-target genes `S2 = 592.4` vs. `S4 all = 528.3` (**`S4 inert-only = 520.5`, `n=21`**; `S2 vs S4 AUROC = 0.642`).
  - `Stim8hr`: Active-vs.-Inert AUROC = **`0.482`** (`ρ = -0.044`); `S2 = 567.4` vs. `S4 all = 516.5` (**`S4 inert-only = 542.5`, `n=15`**; `S2 vs S4 AUROC = 0.609`).
  - `Stim48hr`: Active-vs.-Inert AUROC = **`0.569`** (`ρ = +0.143`); `S2 = 648.1` vs. `S4 all = 565.4` (**`S4 inert-only = 549.9`, `n=20`**; `S2 vs S4 AUROC = 0.703`).
- **Length truncation & interpretation**: Mean `S4` deduplicated total genes were `730–786` (`1,504–1,627` output tokens), and `4,385 / 5,280` supplemented prompts (`83.0%`) hit the `2,048`-token cap (`897 / 5,280` for `raw_flex`). Because Stage-1 outputs are residuals relative to the supplied Jurkat global prior, these results demonstrate uncalibrated list length and weak abstention on low-expression inert targets (`S4` 1-hop STRING recall `4.78%` vs. `S2` `10.57%`) rather than calibrated false-positive DEG counts. *(Note: `S3`-only AUROCs of `0.67`, `0.55`, `0.25` in Figure 3 reflect tiny active denominators of just `2`, `2`, and `3` genes.)*

![Figure 3. Measured non-target list lengths poorly distinguish active from inert knockdowns and remain long for low-expression controls.](results/figures/fig3_activity_and_s4_audit.png)

### Original output limit

The two input lists each contain 1,000 ranked entries. The generation limit counts new tokenizer IDs. Several IDs can encode one gene, and parsing removes unknown symbols and repeats. Scoring depth (top 100 or top 50) counts measured non-target genes after combining eight draws.

The [archived cross-tabulation](results/phase3_finish_reasons.csv) covers all 10,560 completions, including targets without scorable outcomes. A negative entry means a non-empty parsed `down_genes` list. Every recorded length stop had exactly 2,048 generated tokens. Every natural stop occurred earlier.

| Input (5,280 each) | Stop, no negative | Stop, ≥1 negative | Length, no negative | Length, ≥1 negative | Median tokens when no negative |
| --- | ---: | ---: | ---: | ---: | ---: |
| Native | 4,012 | 371 | 26 | 871 | 23 |
| Supplemented | 382 | 513 | 3 | 4,382 | 25 |

The cap was reached in **897/5,280 (17.0%)** native and **4,385/5,280 (83.0%)** supplemented generations. Yet **4,012/4,038** native and **382/385** supplemented outputs with no negative entry stopped below it. At most 26 of the 4,038 native cases could be explained by exhausting the token allowance.

Censoring bears much more heavily on the list-length comparison. Extra entries can shift the eight-draw average and change which genes rank highest. Scoring the top 50 checks only scoring depth. Restricting the comparison to early stops would select on the model's own behaviour. The original evaluation alone cannot tell us how 8,192-token outputs would score.

### Paired token sensitivity

**Post hoc, after unblinding.** Allowing 8,192 generated tokens left all six supplemented STAT2/IFNAR2 scores negative. Across these six pairs mean signed z moved from −1.4946 through −1.5258 to −1.5079. Mean directional agreement was 24.2%, 23.7% and 24.2%. Three signed-z scores improved and three worsened. Mean top-100 set overlap between the shortest and longest prefixes was 0.765 (Jaccard).

The [plan](results/token_sensitivity/plan.json) was committed at `0749ec2` before this follow-up. Each new completion was generated once and its output token IDs decoded separately up to each limit. Shorter natural completions stay unchanged. Differences below compare the same eight draws at different limits within the new run. The historical replay check is separate. The single app ran for 1,587 seconds, including 1,467.6 seconds of generation, and stopped with zero workers.

**Primary comparison, supplemented inputs.** Each cell gives top-100 mean signed z and directional agreement. The change column is 8,192 minus 2,048, with agreement in percentage points (pp). The last column uses the unchanged B4 state vector.

| Target and state | 2,048 | 4,096 | 8,192 | Change | B4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| STAT2 resting | −2.2045 / 18% | −2.2170 / 21% | −2.2201 / 21% | −0.0156 / +3 pp | +0.5571 / 76% |
| STAT2 8 h | −2.0534 / 18% | −2.0885 / 15% | −2.1401 / 14% | −0.0867 / −4 pp | +0.2655 / 65% |
| STAT2 48 h | −1.3772 / 24% | −1.4078 / 22% | −1.3290 / 23% | +0.0482 / −1 pp | +0.0089 / 54% |
| IFNAR2 resting | −1.4403 / 14% | −1.4568 / 15% | −1.4336 / 17% | +0.0067 / +3 pp | +0.8510 / 81% |
| IFNAR2 8 h | −1.0074 / 32% | −1.1344 / 30% | −1.0472 / 31% | −0.0398 / −1 pp | +0.2862 / 63% |
| IFNAR2 48 h | −0.8846 / 39% | −0.8505 / 39% | −0.8771 / 39% | +0.0075 / 0 pp | +0.2014 / 59% |

At **each** limit, all **24/24** fixed transcript comparisons had positive consensus and negative measured z. None had a negative sign, zero weight or missing consensus, and none left the top 100. The lowest-ranked of the 24 was 44th, 33rd and 35th respectively. The [72 transcript rows](results/token_sensitivity/isgs.csv) give rank, weight, sign, observed z and membership for each limit.

**IRF2 contrast, supplemented inputs.** The favourable contrast remained specific to rest.

| State | 2,048 | 4,096 | 8,192 | Change | B4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Resting | +1.4649 / 70% | +1.5802 / 71% | +1.5642 / 71% | +0.0993 / +1 pp | +0.3808 / 65% |
| 8 h | −0.1499 / 37% | −0.1607 / 37% | −0.2507 / 35% | −0.1008 / −2 pp | −0.3636 / 38% |
| 48 h | −0.2054 / 37% | −0.2277 / 37% | −0.3182 / 35% | −0.1128 / −2 pp | −0.1409 / 43% |

**Both arms and all ten targets.** Four complete batches yielded 480 generations, 1,440 prefixes and 180 eight-draw consensus rows. All 30 target–state pairs were kept per arm, including 13 below the active threshold and four QC failures (CST3 in all states and BCL10 at 48 h). At 2,048 and 4,096, “limited” counts prefixes with further tokens. At 8,192 it counts actual length stops. All other outputs stopped naturally. “New negatives” counts initially negative-free outputs that acquired a negative entry. Parsed counts include both signs before downstream exclusions.

| Input | Limit | Mean tokens | Mean parsed genes | Limited / 240 | No negative / 240 | New negatives | `-TARGET` / 240 | Mean signed z | Agreement |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Native | 2,048 | 481 | 229 | 51 | 173 | — | 6 | +0.0458 | 51.12% |
| Native | 4,096 | 916 | 410 | 51 | 173 | 0/173 | 7 | +0.0563 | 51.56% |
| Native | 8,192 | 1,787 | 712 | 51 | 173 | 0/173 | 8 | +0.0621 | 51.36% |
| Supplemented | 2,048 | 1,727 | 839 | 199 | 21 | — | 22 | +0.0849 | 50.27% |
| Supplemented | 4,096 | 3,417 | 1,580 | 198 | 21 | 0/21 | 26 | +0.0506 | 49.73% |
| Supplemented | 8,192 | 6,796 | 2,800 | 198 | 21 | 0/21 | 33 | +0.0544 | 49.37% |

On these same 30 pairs, **B4 scored +0.4593 and 60.77%**. From 2,048 to 8,192, native mean signed z rose by 0.0163 (+0.23 pp agreement). Supplemented mean signed z fell by 0.0305 (−0.90 pp). Supplemented scores improved for 12 pairs and worsened for 18. Mean top-100 Jaccard overlap was 0.843 native and 0.570 supplemented. No shared genes switched consensus sign (0/2,493 and 0/2,125 shared positions). Changing list membership mattered. At every limit six native pairs had fewer than 100 genes (26–99). All supplemented pairs reached 100. No pair scores were missing.

| Block (15 pairs each) | Native change in z / agreement | Supplemented change in z / agreement | Fixed B4 z / agreement |
| --- | ---: | ---: | ---: |
| Five selected examples | +0.0181 / +0.47 pp | −0.0611 / −1.93 pp | +0.7356 / 66.47% |
| Five expression comparators | +0.0145 / 0.00 pp | +0.0001 / +0.13 pp | +0.1830 / 55.07% |

The five named targets included the IFN trio and two deliberately strong examples. Supplemented BCL10 at 8 h moved from +3.076 to +2.956, just below B4 (+2.972). MALT1 at 48 h moved from +2.204 to +1.792, still above B4 (+1.456). The five expression comparators were CST3, LTBP4, MAPK8, HDAC2 and NFKB2, selected using control expression and pair availability alone.

**Top-50 sensitivity.** Native mean signed z was +0.0113, +0.0330 and +0.0464 (49.31%, 49.78%, 50.11%). Supplemented scores were −0.0698, −0.0694 and −0.0422 (48.13%, 48.13%, 48.47%). B4 scored +0.5245 and 62.27%. One native pair had 26 eligible genes. All others reached 50. The small positive change here and negative supplemented top-100 change show that the result depends on scoring depth.

### Replay diagnostics

**The new 2,048-token prefixes are fresh samples.** All 480 tasks matched on draw identity, prompt hash, input length and seed. The model revision and the vLLM, Transformers and PyTorch versions bound by the original manifest matched. Even so, only **118/240 native** and **10/240 supplemented** draws reproduced both ordered lists exactly. Here “first five” compares up to five parsed genes separately in each direction, keeping shorter lists intact.

| Original input | Median parsed genes | First five match | Full match among early stops | Full match among length stops |
| --- | ---: | ---: | ---: | ---: |
| Native | 22.5 | 209/240 | 118/195 | 0/45 |
| Supplemented | 994 | 158/240 | 10/41 | 0/199 |

Longer lists offer more opportunities for divergence. Even ignoring order, only 10/240 supplemented draws had identical sets of signed genes. Across all 240 supplemented draws, median overlap was 0.211, measured as intersection size divided by union size.

As a pairing check, comparing each supplemented draw with the seven other draws for the same target and state gave 0/1,680 first-five matches. The [draw summary](results/token_sensitivity/replay_diagnostic/draw_summary.csv) shows that 14 of 41 original early stops continued past 2,048 on replay, and 14 of 199 original length stops ended early. The two runs thus had equal supplemented totals at the limit despite different draws reaching it. Native length stops changed from 45 to 51. Negative-free draws changed from 174 to 173 native and 22 to 21 supplemented.

**Why the outputs could differ.** The [original runner](scripts/modal_step3_eval_infer.py) submitted 82 batches of 128 prompts and one of 64. The [follow-up](src/tcell_perturb/token_worker.py) used four batches of 120 in a different order and allowed longer generation. Both sampled at temperature 0.7. [vLLM 0.36.0](https://docs.vllm.ai/en/v0.36.0/usage/reproducibility/) gives no default guarantee of identical outputs. Neither runner explicitly enabled [batch invariance](https://docs.vllm.ai/en/v0.36.0/features/batch_invariance/). Small numerical differences can change a sampled token and hence the context for later tokens. Batch composition or scheduling is a plausible explanation. These records cannot isolate the cause.

Phase 3 parsed the text returned by vLLM. The follow-up decoded each token prefix independently and used the same first-occurrence parser. Parsing alone cannot explain the differences in generated token counts. Phase 3 retained only parsed lists and metadata, so we cannot compare the original token sequences or locate the first differing token.

**Effect on interpretation.** The [comparison summary](results/token_sensitivity/replay_diagnostic/comparison_summary.csv) weights the 30 pairs in each arm equally. Replay compares new and original 2,048-token scores. Length compares 8,192 and 2,048 within the new generations. Mean absolute changes measure the size of each pair’s change before averaging. Net changes allow gains and losses to cancel.

| Input and comparison | Net signed z | Mean absolute z change | Net agreement (pp) | Mean absolute agreement change (pp) |
| --- | ---: | ---: | ---: | ---: |
| Native replay | +0.0403 | 0.1147 | +1.40 | 3.86 |
| Native length | +0.0163 | 0.0444 | +0.23 | 1.63 |
| Supplemented replay | +0.0145 | 0.1158 | +1.00 | 4.87 |
| Supplemented length | −0.0305 | 0.0855 | −0.90 | 2.97 |

On replay, the sign of mean signed z held for 30/30 supplemented and 24/30 native pairs. Supplemented top-100 lists shared 57.43 genes on average. Across 1,723 shared gene appearances, none changed consensus sign. The model and B4 switched places on mean signed z for three supplemented pairs. See the [pair comparisons](results/token_sensitivity/replay_diagnostic/pair_comparisons.csv). B4 still led on average. All 24 fixed IFN mismatches persisted in the original evaluation and at every new cutoff.

The length comparison remains paired because each new generation supplied all three prefixes. We interpret small changes cautiously. This single replay cannot estimate run-to-run variance across the full panel. No generations were repeated to improve agreement. See [offline verification and required archives](results/token_sensitivity/replay_diagnostic/README.md).

These are descriptive results from selected targets. The 8,192 limit still censored 51/240 native and 198/240 supplemented generations. Each set of prefixes shares a trajectory, the states share targets and the transcripts co-vary. The comparison gives neither full-panel ranks at 8,192 nor an estimate for all 220 targets. Figure 4 and the original evaluation remain at 2,048.

[Methods and verification](results/token_sensitivity/README.md) · [Summary](results/token_sensitivity/summary.csv) · [Output counts](results/token_sensitivity/outputs.csv) · [Top 100](results/token_sensitivity/top100.csv) · [Top 50](results/token_sensitivity/top50.csv) · [Replay](results/token_sensitivity/replay.csv) · [Provenance](results/token_sensitivity/provenance.json) · [Separate costs](results/token_sensitivity/cost.json)

---

## 5. Selected case studies and exploratory IFN comparisons

The original 2,048-token examples below were selected after inspection. Signs attached to gene symbols describe Stage 1 residuals.

| Gene (Roster Tag) | State | Obs DEGs (QC) | `flex_rescue_10x3p` `top100_z` (`acc`) | `B4` Mean `top100_z` | Observed Pattern |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`BCL10`** (`S2a`, K562 roster) | `Stim8hr` | `3,455` (`QC+`) | **`+3.459` (`92%`)** | `+2.972` | Exceeds `B4`; aligns with TCR/CBM blockade (`+LIMD2/+FYB1/+SLFN5/+LCK`, `-HSPD1/-HSPE1/-EIF4A1/-NME1`) |
| **`MALT1`** (`S2b`, outside Jurkat/K562) | `Stim48hr` | `1,411` (`QC+`) | **`+2.128` (`85%`)** | `+1.456` | Exceeds `B4` outside both checked rosters (`+PTPRC/+FYB1/+CD3D`, `-HSPD1/-CCT6A/-MTHFD2`) |
| **`PTPRC`** (`S2a`, K562 roster) | `Stim8hr` | `2,254` (`QC+`) | `+2.491` (`80%`) | `+3.550` | Strong concordance (`+LIMD2/+MYL12A/+GIMAP7`, `-HSPD1/-DUSP4/-CD83/-IFNG`), though below `B4` |
| **`VAV1`** (`S2a`, K562 roster) | `Stim48hr` | `3,574` (`QC+`) | `+1.545` (`70%`) | `+2.820` | Largest matched-state gain (`+0.9766`); captures `-IL2RA` (`-7.3`), `-DDIT4` (`-5.0`), `+TCF7` |
| **`IRF4`** (`S2a`, K562 roster) | `Stim48hr` | `498` (`QC−`) | `+1.110` (`71%`) | `+1.099` | Marginal `+0.011` edge over `B4` (failed on-target significance QC); captures `+NKG7/+GNLY/+PRF1/+CTSW` |
| **`IRF2`** (`S2a`, IFN repressor) | `Rest` / `8h` / `48h` | `86 / 240 / 65` | `+1.548` (`73%`) / `-0.255` / `-0.075` | `+0.381` (Rest) | Positive ISG alignment at `Rest` (`+ISG15 +7.9`, `+SAMD9L +6.0`, `+IFI6 +4.8`, `+MX1 +3.5`), negative under stimulation |
| **`IFNAR2`** (`S2a`, IFN receptor) | `Rest` / `8h` / `48h` | `24 / 20 / 16` (`all QC+`) | **`-1.209` / `-1.065` / `-0.938`** (`23%–32%`) | `+0.851` / `+0.286` / `+0.201` | Ranks `IFI44L`, `MX1`, `IFI6`, `XAF1` positive opposite negative observed z |
| **`STAT2`** (`S2a`, IFN activator) | `Rest` / `8h` / `48h` | `42 / 32 / 20` (`all QC+`) | **`-1.976` / `-2.317` / `-1.539`** (`11%–26%`) | `+0.557` / `+0.265` / `+0.009` | Repeated mismatch for `IFI44L`/`MX1`/`IFI6`/`XAF1` positive opposite all 24 observed `STAT2`/`IFNAR2` signs (`z = -11.37` to `-2.40`) |

### IFN ranks

![Figure 4. Among 213 resting, 214 eight-hour and 212 forty-eight-hour supplemented scores, STAT2 and IFNAR2 are the two lowest in each state. IRF2 ranks first only at rest.](results/figures/fig4_ifn_target_ranks.png)

*Figure 4. Original 2,048-token evaluation, supplemented inputs. Each point is one scorable knockdown in a state. Vertical offsets separate points. The highlights and rank comparisons are post hoc.*

For each transcript, average the signed weights ±1/log₂(r + 2) across eight draws, using zero-based rank r within sign, first occurrence winning and zero for omissions. Exclude the knocked-down target, unmeasured genes and zero consensus. Sort by absolute consensus weight, breaking ties by symbol. For the 100 highest-ranked downstream genes, average the measured DESeq2 z-score times the sign of the consensus. A negative mean indicates magnitude-weighted disagreement. Directional agreement counts the fraction of signs correct among nonzero observations, regardless of magnitude.

The [nine-row rank table](results/ifn_target_ranks.csv) ranks all 639 supplemented pairs within each state, highest score first, without activity, QC, stratum or complete-case filtering. Ranks at the two scoring depths are computed independently.

| State | Scorable | STAT2 rank, 100 / 50 | IFNAR2 rank, 100 / 50 | IRF2 rank, 100 / 50 |
| --- | ---: | ---: | ---: | ---: |
| Rest | 213 | 213 / 213 | 212 / 212 | 1 / 1 |
| 8 h | 214 | 214 / 214 | 213 / 213 | 184 / 185 |
| 48 h | 212 | 212 / 212 | 211 / 211 | 141 / 196 |

All six STAT2/IFNAR2 pairs passed technical QC. IFNAR2 at 48 h had 16 significant non-target genes, below the active threshold. The [transcript check](results/ifn_transcripts.csv) recomputed the consensus from the verified predictions and matched the public pair scores. IFI44L, MX1, IFI6 and XAF1 all had positive consensus with negative observed z in **24/24** comparisons (z from −11.3652 to −2.4008). All ranked within the first 36, so they also appear at top 50. The four transcripts co-vary and the same targets recur across states. These observations are dependent.

Stage 1 signs are residuals relative to a supplied Jurkat mean shift. Measured z-scores compare knockdowns with non-targeting controls. No Stage 2 decoder was run. One testable hypothesis is that the output identifies an IFN programme more reliably than it distinguishes knockdown of an activator from knockdown of a repressor. The mismatch between references could also explain the pattern. These data cannot establish absolute upregulation, a training cause or a general failure on type I IFN.

From the repository root, the first command regenerates the figure and rank table from [public scores](results/phase4_per_pair_scores.csv) alone. The second requires the ignored predictions, outcomes and baseline archives. It checks the [prediction lock](results/phase3_eval_predictions_lock.json), [baseline lock](results/phase3_baselines_lock.json) and [unblinding audit](results/phase4_unblinding_audit.json) before producing the transcript and stop tables.

```bash
uv run --frozen python scripts/plot_ifn_target_ranks.py
uv run --frozen python scripts/analyze_token_archive.py
```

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
- Codex Gate 2 audit & verification record: [REVIEW.md](REVIEW.md)
- Figures [fig1_rescue_and_strata](results/figures/fig1_rescue_and_strata.png), [fig2_context_switching_3x3](results/figures/fig2_context_switching_3x3.png), [fig3_activity_and_s4_audit](results/figures/fig3_activity_and_s4_audit.png), [fig4_ifn_target_ranks](results/figures/fig4_ifn_target_ranks.png)
