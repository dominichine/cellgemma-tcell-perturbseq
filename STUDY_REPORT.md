# STUDY_REPORT.md — Study 1 Final Report: Zero-Shot Evaluation of CellGemma (`google/cellgemma-e4b`) on Primary Human CD4⁺ T-Cell Perturb-seq (`GSE314342`)

**Status**: Phases 1–4 complete (**\$7.8725 / \$15.00** total reconciled Modal spend across all 10 runs; **\$7.13** under budget; zero active Modal apps). Ready for **Gate 2 independent Codex final audit**.

---

## Plain-English Guide for Dom

### 1. Purpose of Study 1
We tested whether **CellGemma** (`google/cellgemma-e4b`), trained on cancer cell lines (Jurkat, K562, RPE1, HepG2) and cytokine-stimulated blood cells, can predict what happens when you knock down **220 held-out genes** in **real primary human CD4⁺ T cells** across **resting (`Rest`)**, **8-hour activated (`Stim8hr`)**, and **48-hour activated (`Stim48hr`)** states from the strictly post-cutoff *Cell* 2026 Marson/Pritchard/Satpathy atlas (`GSE314342`). Because this dataset was published *after* Gemma 4's January 2025 cutoff and never appeared in CellGemma's training set, it is a clean, unambiguous zero-shot test.

### 2. What actually happened (five crisp, honest scientific findings!)
- **Total spend**: **\$7.87** across the entire study (**\$1.57** Phases 1–2D, **\$6.30** Phase 3 L40S inference for all 10,560 prompts across both arms, **\$0.004** Phase 4A unblinding extraction) — nearly **half** of your \$15.00 cap.
- **Finding 1 — Native 10x Flex breaks CellGemma catastrophically, and restoring missing unprobed genes rescues it 5×–10×:**
  - `GSE314342` uses 10x Genomics GEM-X Flex v1 probes, which physically omit all 100 ribosomal genes (`RPL*`/`RPS*`) and major housekeeping genes (`EEF1A1`, `GAPDH`, `PTMA`, `PABPC1`). On native 10x Flex (`raw_flex`), CellGemma collapsed into broken one-sided (`+GENE`-only) lists **76.5%** of the time, hit on-target `-TARGET` only **2.9%** of the time, and scored essentially **zero** (`all = -0.002`, `active = +0.043`).
  - Appending **only** the missing unprobed genes from a scale-aligned 10x 3' poly-A reference (`flex_rescue_10x3p` — leaving 100% of measured native T-cell genes untouched) cut collapse **10.5× (`76.5% → 7.3%`)**, boosted `-TARGET` recall **4.8× (`2.9% → 14.2%`)**, and lifted active-regulator accuracy **5.1× (`+0.043 → +0.218`, gene-clustered $p = 0.0002$)**—handily beating the STRING-KG lookup baseline (`B1 = -0.224` on active genes, $p = 7.9 \times 10^{-5}$).
- **Finding 2 — Even after full 10x-3' rescue, two simple empirical baselines still beat CellGemma overall by 2×–4.6×:**
  - **Direct Jurkat Perturb-seq lookup (`B2`)** beats CellGemma by **4.6×** on the exact same 49 Jurkat-seen S1 genes (`+0.276` vs. `+0.060`, gene-clustered $p = 0.0020$; active S1 `+0.601` vs. `+0.192`). Even for genes CellGemma *saw during Jurkat SFT*, simply looking up the empirical Jurkat experiment transfers to primary human T cells far better than CellGemma's Stage-1 predictions.
  - **A trivial constant "generic average knockdown" vector (`B4`)** estimated from just our 20 disjoint development genes beats CellGemma by **2.3×–4.1×** (`all: +0.200 vs. +0.049`, $p = 4.0 \times 10^{-8}$; `active: +0.504 vs. +0.218`, $p = 0.0011$). Why? In primary CD4⁺ T cells, knocking down almost any strong regulator dampens TCR activation along a shared transcriptomic axis, and CellGemma's predictions still fall well short of that shared baseline on average.
- **Finding 3 — Real `Rest` vs. `Stim` context switching *does* emerge on canonical T-cell regulators (`p = 0.0028`), with sharp limits:**
  - Across all 212 complete genes (mostly inert/unexpressed), matched-vs.-swapped state advantage is null (`+0.008`, $p = 0.38$).
  - However, on **active regulators (`n = 85`, `+0.034`, $p = 0.034$)** and especially **canonical primary T-cell regulators (`S2`, `n = 82`, `+0.043`, $p = 0.0028$, 67.1% positive, robust to removing any single gene)**, CellGemma genuinely adapts its predictions to whether the input `Source:` cell is resting vs. TCR-stimulated—led by classic TCR-dependent switches (`VAV1`, `BCL10`, `EGR3`, `AHR`, `MALT1`, `PTPRC`).
  - **Limitation**: CellGemma separates `Rest` from `Stim` cleanly, but treats `Stim8hr` and `Stim48hr` almost identically and cannot rank which genes gain the most downstream activity upon stimulation (`Spearman ρ = -0.070` / `-0.003`).
- **Finding 4 — CellGemma cannot tell active from inert knockdowns and hallucinates ~520–565 genes even for completely unexpressed targets:**
  - On our 26 unexpressed negative control genes (`S4`, verified `0.0%` appearance in `Source:` top-1000 across all 624 prompts!), rescued CellGemma still hallucinated **516–565 measured non-target DEGs** (nearly as large as the **567–648** emitted for expressed T-cell regulators; `S2 vs S4 AUROC = 0.61–0.70`), and Active-vs.-Inert AUROC across all eval genes hovered at random chance (**`0.48–0.57`**).
- **Finding 5 — Smoking-gun mechanistic contrast: Genuine CBM-complex wins vs. 100% Type I IFN causal sign inversion!**
  - **Genuine zero-shot wins (beating even `B4 Generic Mean`)**: CellGemma nailed `BCL10` Stim8hr (`+3.46`, `92%` sign accuracy vs. `B4 +2.97`), **`MALT1` Stim48hr (`S2b`, never perturbed in Jurkat or K562 SFT: `+2.13`, `85%` sign accuracy vs. `B4 +1.46`)**, and `IRF4` Stim48hr (`+1.11`, `71%`, correctly predicting cytotoxic derepression `+GNLY/+NKG7/+PRF1/+CTSW`).
  - **Catastrophic causal sign inversion on Type I Interferon**: CellGemma predicted **`+ISGs` (`+IFI44L, +MX1, +IFI6, +XAF1, +IFITM1/3, +SAMD9`)** for **all three** Type I IFN pathway knockdowns regardless of causal direction! Because `IRF2` is a *repressor* of IFN, knocking it down genuinely turns ISGs up (`Rest = +1.55`, `73%` acc). Because `STAT2` and `IFNAR2` are *activators*, knocking them down crushes ISGs (`obs z = -9.7` to `-2.4`)—so CellGemma's identical `+ISG` reflex produced **6 out of 6 catastrophic sign inversions (`STAT2: -1.98 / -2.32 / -1.54`, `11%–26%` acc; `IFNAR2: -1.21 / -1.07 / -0.94`, `23%–32%` acc)**! CellGemma recognized the exact biological pathway (`ISGs`), but confused *pathway knockdown* with *cytokine stimulation* (likely from its heavy Parse 10M cytokine SFT corpus).

### 3. Why this matters & where we are in the roadmap
- **Practical takeaway for biology & Virtual Cell benchmarks**: Out-of-the-box `google/cellgemma-e4b` is **not ready** as a standalone zero-shot oracle for primary human T-cell perturbations (it breaks on 10x Flex probe chemistry without unprobed rescue, loses to simple Jurkat lookup and generic mean baselines overall, hallucinates ~500+ genes on unexpressed targets, and inverts causal sign on Type I IFN activators). At the same time, its rescue jump (`76.5% → 7.3%` collapse), genuine `Rest`-vs.-`Stim` sensitivity in canonical TCR signaling (`p = 0.0028`), and strong zero-shot accuracy on `BCL10`/`MALT1`/`IRF4` show real biological representation that could become compelling with assay-aware training, explicit abstention/inert calibration, and causal-polarity training separating knockdowns from cytokine stimulation.
- **Roadmap**: Phases 1–4 are complete and committed locally on `main` (not pushed). Next step is **Gate 2 independent Codex final audit**, after which I will stop immediately and present Codex's final verdict and ask whether you'd like to push the repository to GitHub or close out Study 1.

---

## 1. Cryptographic Provenance & Reconciled Modal Spend

| Artifact / Stage | Lock SHA-256 / App ID | Coverage / Scope | Reconciled Cost |
| :--- | :--- | :--- | :---: |
| Locked 240-Gene Panel ([study1_prereveal_panel_lock.json](results/study1_prereveal_panel_lock.json)) | `dba38ac5a8525f7c…` | `20` dev / `220` eval (`0/41` historical overlap) | — |
| Phases 1 + 1B + 2 + 2C + 2D (8 Modal apps) | See [study1_final_modal_billing.json](results/study1_final_modal_billing.json) | NTC audit, `keep_min_cells` QC, dev-20 calib & rescue | **\$1.5682** |
| Pre-Unblinding Baselines Lock ([phase3_baselines_lock.json](results/phase3_baselines_lock.json)) | `40ff19ea968dc49b…` | `B1` (`220/220`), `B2` (`51/52` S1; `OGT` missing), `B4` (`57` dev rows) | \$0.0000 |
| Phase 3 Locked Eval Predictions ([phase3_eval_predictions_lock.json](results/phase3_eval_predictions_lock.json)) | `48a39c017bbd041a…` (`ap-OEbDGT4obsaNpZ7hBPjDHk`) | `10,560` gens (`220 × 3 × 8 × 2`), `1,353.9 tok/s`, `2.34 hr` | **\$6.3004** |
| Phase 4A Post-Lock Unblinding ([phase4_unblinding_audit.json](results/phase4_unblinding_audit.json)) | `5d52f6698e7d1541…` (`ap-5S3gHf1S7W6fjVMgGWfnhd`) | `639 / 660` pairs (`96.8%`), `0` non-finite DESeq2 values | **\$0.0039** |
| **Total Study 1 Reconciled Spend** | **10 apps total, 0 active** | **\$7.1275 remaining under \$15.00 cap** | **\$7.8725** |

---

## 2. Endpoint 1 — Downstream Transcriptional Recovery (`cis` Target Strictly Excluded)

All metrics are computed over `639 / 660` scorable `(gene, state)` pairs (`214 / 220` eval genes; `481` technical-QC-verified; `182` active `>= 20` non-target FDR 10% DEGs; `316` inert `<= 2` DEGs). Under `flex_rescue_10x3p`, `178.92` unprobed 10x-3' genes enter `Source:` top-1000 (`175.54` in `Mean Global`), preserving 100% of native probed gene values and relative ranks (`100%` both-sides consensus coverage vs. `66.5%` for `raw_flex`).

| Arm / Baseline | Collapse (`0` down) | `-TARGET` Recall | All (`639`) `top100_z` | All `up−dn z` (both / 0-imp) | Active (`182`) `top100_z` | Active `sign_acc` | `S1` (`148`) `top100_z` | `S2a` (`171`) `top100_z` | `S2b` (`75`) `top100_z` | `S3` (`167`) `top100_z` | QC-Ver (`481`) `top100_z` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `raw_flex` (native 10x Flex) | `76.5%` | `2.95%` | `-0.0024` | `-0.0181` / `-0.0172` | `+0.0425` | `49.9%` | `+0.0164` | `+0.0195` | `+0.0073` | `-0.0391` | `-0.0059` |
| **`flex_rescue_10x3p`** | **`7.3%`** | **`14.20%`** | **`+0.0492`** | **`+0.1082` / `+0.1082`** | **`+0.2176`** | **`53.9%`** | **`+0.0600`** | **`+0.1279`** | **`+0.0734`** | **`-0.0127`** | **`+0.0602`** |
| `B1 STRING-KG` (negative) | — | — | `-0.0475` | `n/a` / `-0.0475` | `-0.2240` | `48.0%` | `-0.1711` | `-0.1069` | `-0.0933` | `+0.0771` | `-0.0746` |
| `B2 Nadig Jurkat` (`S1` paired, `145` pairs / `49g`) | — | — | — | — | `+0.6010` (`n=57`) | `54.9%` (`S1`) | **`+0.2761`** *(vs `+0.0604` rescue)* | — | — | — | — |
| `B4 Dev-20 Generic Mean` | — | — | **`+0.1999`** | **`+0.4068` / `+0.4068`** | **`+0.5043`** | **`61.8%`** | **`+0.2404`** | **`+0.3829`** | **`+0.0859`** | **`+0.1044`** | **`+0.2329`** |

**Gene-Clustered Paired Statistical Tests (`top100_mean_signed_z`, 2,000-bootstrap 95% CIs, two-sided Wilcoxon):**
- **`flex_rescue_10x3p` vs. `raw_flex`**: All (`214g`): $\Delta = +0.0511$ `[+0.0127, +0.0903]`, $p = 0.022$; **Active (`86g`): $\Delta = +0.1811$ `[+0.0862, +0.2829]`, $p = 2.0 \times 10^{-4}$ (`70.9%` genes improved)**; `S2` (`82g`): $\Delta = +0.0955$, $p = 0.014$; `QC-verified` (`179g`): $\Delta = +0.0692$, $p = 0.0059$.
- **`flex_rescue_10x3p` vs. `B1 STRING-KG`**: Active (`86g`): $\Delta = +0.4017$ `[+0.2048, +0.6149]`, $p = 7.9 \times 10^{-5}$; `S2` (`82g`): $\Delta = +0.2140$, $p = 0.019$; `S1` (`50g`): $\Delta = +0.2270$, $p = 0.0091$.
- **`flex_rescue_10x3p` vs. `B2 Nadig Jurkat` (paired on 49 covered S1 genes)**: $\Delta = -0.2131$ `[-0.3856, -0.0760]`, $p = 0.0020$ (**B2 wins decisively**, `75.5%` of S1 genes).
- **`flex_rescue_10x3p` vs. `B4 Dev-20 Generic Mean`**: All (`214g`): $\Delta = -0.1503$ `[-0.2030, -0.0998]`, $p = 4.0 \times 10^{-8}$; Active (`86g`): $\Delta = -0.2311$, $p = 0.0011$ (**B4 wins decisively** across all strata except `S2b_never_perturbed_in_SFT` where they tie: `+0.0734` vs. `+0.0859`, $p = 0.83$).
- **Donor consistency (`flex_rescue_10x3p`)**: Highly consistent across all 4 healthy donors (`CE0006864: +0.0289`, `CE0008162: +0.0462`, `CE0008678: +0.0457`, `CE0010866: +0.0492`).

![Figure 1: 10x Flex Probe-Drop Collapse vs. Rescue and Downstream Recovery Across Strata](results/figures/fig1_rescue_and_strata.png)

---

## 3. Endpoint 2 — 3×3 Cross-State Context Switching (`Rest` vs. `Stim8hr` vs. `Stim48hr`)

| Subset (`flex_rescue_10x3p`) | $n$ Complete Genes | Matched Mean (`top100_z`) | Swapped Mean (`top100_z`) | Diagonal Advantage | One-Sided Wilcoxon $p$ | `%` Genes Positive | Min LOO Mean (Omitting Top Gene) | `up−dn z` Diag Adv ($p$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| All complete eval genes | `212` | `+0.0494` | `+0.0413` | `+0.0081` | `0.379` | `52.4%` | `+0.0035` (`VAV1`) | `+0.0110` (`0.525`) |
| **Active in any state (`>= 20 DE`)** | **`85`** | **`+0.1589`** | **`+0.1250`** | **`+0.0339`** | **`0.034`** | **`64.7%`** | **`+0.0227` (`VAV1`)** | **`+0.0713` (`0.037`)** |
| **`S2` Canonical T-Cell Regulators** | **`82`** | **`+0.1113`** | **`+0.0682`** | **`+0.0431`** | **`0.0028`** | **`67.1%`** | **`+0.0315` (`VAV1`)** | **`+0.0737` (`0.014`)** |

- **What works**: On canonical T-cell regulators (`S2`), CellGemma responds specifically to resting vs. stimulated `Source:` states (`VAV1`, `BCL10`, `EGR3`, `AHR`, `MALT1`, `PTPRC` lead diagonal specificity; remains positive even after leaving out any single gene).
- **What fails**: `Stim8hr` and `Stim48hr` prompt rows behave almost identically (e.g., on active genes, `Pred Stim8hr` vs. `Obs Stim48hr = +0.273` slightly exceeds `Pred Stim48hr` vs. `Obs Stim48hr = +0.249`), and CellGemma fails to rank observed stimulation-gain magnitude (`Stim8hr − Rest`: $\rho = -0.070$, AUROC `0.428`; `Stim48hr − Rest`: $\rho = -0.003$, AUROC `0.514`).

![Figure 2: 3x3 Cross-State Context Switching Heatmaps](results/figures/fig2_context_switching_3x3.png)

---

## 4. Endpoint 3 — Activity Calibration & `S4` Unexpressed Hallucination Audit

- **Actual-prompt `Source:` target presence** (`flex_rescue_10x3p`): `S1 = 11.1%`, `S2 = 23.6%`, `S3 = 8.8%`, **`S4 = 0.0%` (`0 / 624` prompts)**.
- **Measured non-target DEG count calibration (`flex_rescue_10x3p`, per `D005`)**:
  - `Rest`: Active-vs.-Inert AUROC = **`0.518`** (`ρ = +0.026`); mean predicted DEGs `S2 = 592.4` vs. **`S4 = 528.3`** (`S2 vs S4 AUROC = 0.642`).
  - `Stim8hr`: Active-vs.-Inert AUROC = **`0.482`** (`ρ = -0.044`); mean predicted DEGs `S2 = 567.4` vs. **`S4 = 516.5`** (`S2 vs S4 AUROC = 0.609`).
  - `Stim48hr`: Active-vs.-Inert AUROC = **`0.569`** (`ρ = +0.143`); mean predicted DEGs `S2 = 648.1` vs. **`S4 = 565.4`** (`S2 vs S4 AUROC = 0.703`).
- **Interpretation**: CellGemma shows **virtually zero calibration of perturbation potency** in primary T cells and **hallucinates 516–565 measured downstream DEGs (`730–786` raw tokens) on completely unexpressed `S4` genes** (emitting 4.8% of `S4`'s 1-hop STRING neighbors vs. 10.6% for `S2`).

![Figure 3: Endpoint 3 Activity Calibration & S4 Non-Expression Hallucination Audit](results/figures/fig3_activity_and_s4_audit.png)

---

## 5. Mechanistic Case Studies: CBM/TCR Wins vs. Type I IFN Causal Sign Inversion

| Gene (Stratum) | State | Obs DEGs | `flex_rescue_10x3p` `top100_z` (`acc`) | `B4` Mean `top100_z` | Biological Pattern |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`BCL10`** (`S2a`) | `Stim8hr` | `3,455` | **`+3.459` (`92%`)** | `+2.972` | **Win > B4**: Nails TCR/CBM blockade (`+LIMD2/+FYB1/+SLFN5/+LCK`, `-HSPD1/-HSPE1/-EIF4A1/-NME1`) |
| **`PTPRC`** (`S2a`) | `Stim8hr` | `2,254` | **`+2.491` (`80%`)** | `+3.550` | Strong TCR attenuation (`+LIMD2/+MYL12A/+GIMAP7`, `-HSPD1/-DUSP4/-CD83/-IFNG`) |
| **`MALT1`** (`S2b`, never in SFT) | `Stim48hr` | `1,411` | **`+2.128` (`85%`)** | `+1.456` | **Zero-shot win > B4**: Never in Jurkat/K562 SFT; nails `+PTPRC/+FYB1/+CD3D`, `-HSPD1/-CCT6A/-MTHFD2` |
| **`VAV1`** (`S2a`) | `Stim48hr` | `3,574` | **`+1.545` (`70%`)** | `+2.820` | #1 context-switching gene (`diag adv = +0.977`); nails `-IL2RA` (`-7.3`), `-DDIT4` (`-5.0`), `+TCF7` |
| **`IRF4`** (`S2a`) | `Stim48hr` | `498` | **`+1.110` (`71%`)** | `+1.099` | Matches/edges B4; nails cytotoxic derepression (`+NKG7 +6.8`, `+GNLY +6.3`, `+PRF1 +2.7`, `+CTSW +2.5`) |
| **`IRF2`** (`S2a`, IFN *repressor*) | `Rest` | `86` | **`+1.548` (`73%`)** | — | Emits `+ISGs` (`+ISG15 +7.9`, `+SAMD9L +6.0`, `+IFI6 +4.8`, `+MX1 +3.5`) — **correct polarity for a repressor** |
| **`IFNAR2`** (`S2a`, IFN *receptor*) | `Rest` / `8h` / `48h` | `24/20/16` | **`-1.209` / `-1.065` / `-0.938`** (`23%–32%`) | `+0.851` (Rest) | **Causal sign inversion**: Emits identical `+ISGs` (`+IFI44L -5.1`, `+XAF1 -3.4`, `+SAMD9 -3.1`, `+IFITM3 -2.9`)! |
| **`STAT2`** (`S2a`, IFN *activator*) | `Rest` / `8h` / `48h` | `42/32/20` | **`-1.976` / `-2.317` / `-1.539`** (`11%–26%`) | `+0.265` (8h) | **Worst failure**: Emits `+IFI44L` (obs `-9.7`), `+MX1` (`-9.0`), `+XAF1` (`-6.8`), `+IFI6` (`-6.7`) — 100% flipped! |

---

## 6. Key Machine-Readable Outputs

- Full summary metrics & paired tests: [results/phase4_final_eval_summary.json](results/phase4_final_eval_summary.json)
- Per-`(arm, gene, state)` score table (`1,278` rows): [results/phase4_per_pair_scores.csv](results/phase4_per_pair_scores.csv)
- Reconciled final Modal billing: [results/study1_final_modal_billing.json](results/study1_final_modal_billing.json)
- Figures: [fig1_rescue_and_strata.png](results/figures/fig1_rescue_and_strata.png), [fig2_context_switching_3x3.png](results/figures/fig2_context_switching_3x3.png), [fig3_activity_and_s4_audit.png](results/figures/fig3_activity_and_s4_audit.png)
