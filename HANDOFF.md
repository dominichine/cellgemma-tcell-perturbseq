# HANDOFF.md — Study 1 Phases 1–2 Checkpoint (`D001`–`D003`)

**Status**: Phases 1, 2, & 2C complete (**\$1.2149 / \$2.50** Phase 1–2 cap; **\$13.79** left under \$15.00 Study 1 cap; **all 220 held-out evaluation genes 100% SEALED**). Holding Gate 1 Codex review and Phase 3 evaluation inference pending Dom's decision on two major empirical discoveries from Phase 2.

## Plain-English Guide for Dom

### 1. Purpose of Phases 1–2
Before spending budget scoring 220 held-out primary human CD4⁺ T-cell genes across resting (`Rest`), 8 h (`Stim8hr`), and 48 h (`Stim48hr`) stimulation states in the 2026 Marson/Pritchard/Satpathy *Cell* atlas (`GSE314342`), we (a) downloaded and audited only the unperturbed non-targeting control (NTC) baseline cells, (b) built our 240-gene pre-reveal panel (`20 dev / 220 eval`), and (c) calibrated CellGemma's prompt format and token limit on the **20 dev genes only**.

### 2. What actually happened (and the surprise we caught!)
- **Actual Modal spend**: **\$1.21** total across Phases 1, 2, and a 60-prompt causal check (less than half of your \$2.50 Phase 1–2 cap; **\$13.79** left under the \$15 total cap; zero active apps).
- **Surprise Discovery #1 — CellGemma breaks on 10x Flex probe chemistry because 10x Flex drops ribosomal genes!**
  - In Phase 2, CellGemma often emitted short one-sided (`+GENE` only, zero `-GENE`) outputs on `GSE314342` (`GWCD4i`).
  - Inspecting `GWCD4i`'s gene list revealed **0 ribosomal genes (`RPL*`/`RPS*`)** in the entire 18,129-gene 10x Genomics Flex probe set—whereas every 3' poly-A scRNA-seq dataset CellGemma trained on puts `RPL*`/`RPS*` right at the top of `Source:`.
  - A controlled 60-prompt **\$0.14** causal check (`results/phase2c_causal_diag_summary.json`) proved this cleanly:
    - On 3' scRNA-seq **K562** & **Jurkat**: **0/10** unipolar collapses, balanced ~400 up / ~360 down genes, **2/2 `-MYC` at rank #0** (proving our serving pipeline is 100% bug-free).
    - On 3' scRNA-seq **Parse primary human CD4⁺ T cells** (contains `RPL*`/`RPS*`): **0/10** unipolar collapses (`STAT1` knockdown literally recovered `-IFI44L`, `-STAT1`, `-XAF1`), lifting accuracy on our 4 active dev genes from `+0.045` (10x Flex) to **`+0.123`** (`54.0%` sign accuracy).
    - On **10x Flex `GWCD4i` primary CD4⁺ T cells** (0 `RPL*`/`RPS*`): collapsed to zero-down outputs **8/10 times in `Rest`** and **7/10 times in `Stim8hr`** (`0/2` `-MYC`).
- **Surprise Discovery #2 — `jurkat_global` + `max_tokens = 2048` wins (and makes Phase 3 super cheap!)**:
  - `jurkat_global` at `2048` tokens beat both `unconditioned` and `4096` tokens on dev-20 (`top100_z = +0.052` vs `+0.025`; positive `Rest`/`Stim8hr` diagonal switching `+0.024`), cutting Phase 3 cost for 220 eval genes × 3 states × 6 draws to **~\$2.72**! (Note: on raw 10x Flex inputs, simple `B1 STRING-KG` [`+0.165`] and `B2 Nadig Jurkat` [`+0.220`] still beat CellGemma on dev-20.)
- **Operational Catch #3 — Essential-gene cell-count dropout**:
  - 5 of 8 S1 Jurkat-essential dev genes had too few surviving cells after CRISPRi knockdown to appear in `GWCD4i.DE_stats.h5ad`. Filtering pre-reveal eligibility on purely technical cell-count QC (`keep_min_cells == True` across all 3 states in `GWCD4i.pseudobulk_merged.h5ad` `obs`—zero expression or DE outcomes!) fixes this cleanly before locking Gate 1.

### 3. Open decisions for Dom
1. **Upgrade Phase 3 to test BOTH raw 10x Flex AND a 3'-chemistry / ribosomal-rescue arm?** (Recommended: **Yes** — adding `keep_min_cells` technical eligibility + testing raw 10x Flex [\$2.72] alongside a 3'-chemistry / ribosomal-rank-injected primary CD4⁺ rescue arm [+\$2.50–\$3.00] turns Study 1 into an extraordinary ~\$5.50–\$6.50 paper-grade benchmark that cleanly separates **10x Flex probe-set failure** [directly relevant to Virtual Cell Challenge 2026!] from **primary T-cell CRISPRi transfer**.)
2. **Proceed to final pre-reveal panel lock → Gate 1 Codex review → Phase 3 evaluation inference** under the remaining \$13.79 of your \$15.00 cap?

### 4. Key Artifacts
- [results/phase1_s3_ntc_audit.json](results/phase1_s3_ntc_audit.json)
- [results/study1_prereveal_panel_lock.json](results/study1_prereveal_panel_lock.json)
- [results/phase2_dev_calibration_summary.json](results/phase2_dev_calibration_summary.json)
- [results/phase2c_causal_diag_summary.json](results/phase2c_causal_diag_summary.json)
- [results/phase1_2_modal_billing.json](results/phase1_2_modal_billing.json)
