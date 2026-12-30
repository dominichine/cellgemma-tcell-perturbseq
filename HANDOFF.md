# HANDOFF.md — Study 1 Gate 1 Pre-Reveal Lock (`D001`–`D004`)

**Status**: Phases 1, 1B, 2, 2C, & 2D complete (**\$1.5682 / \$2.50** Phase 1–2 cap; **\$13.4318** remaining under \$15.00 total Study 1 cap; zero active Modal apps; **all 220 held-out evaluation genes 100% SEALED**). Ready for **Gate 1 independent Codex pre-reveal review** before any Phase 3 evaluation inference.

## Plain-English Guide for Dom

### 1. Purpose of this milestone (Phases 1B + 2D → Gate 1 Lock)
In Phase 2, we discovered that CellGemma breaks on native 10x Genomics Flex data (`GSE314342`) because the 10x Flex probe set physically drops all 100 ribosomal genes (`RPL*`/`RPS*`) plus major housekeeping genes (`EEF1A1`, `GAPDH`, `PTMA`, `PABPC1`), causing the model to emit broken one-sided (`+GENE`-only) lists 82.5% of the time. Before spending \$6–\$9 scoring all 220 held-out primary human CD4⁺ T-cell genes across all 3 stimulation states, we tested—strictly on our 20 development genes—whether gently restoring **only those missing unprobed genes** rescues CellGemma without touching any measured T-cell gene, and locked our clean final 240-gene panel for Codex's Gate 1 pre-reveal audit.

### 2. What actually happened (breakthrough rescue on dev-20!)
- **Actual Modal spend so far**: **\$1.57** across all 8 Modal runs in Phases 1–2D (well inside your **\$2.50** Phase 1–2 cap; **\$13.43** remaining under your **\$15.00** total Study 1 cap; zero active Modal apps).
- **Technical cell-count QC worked (`Phase 1B`, \$0.0016)**: Filtering eligible candidates on purely technical surviving-cell counts (`keep_min_cells` + `keep_total_counts` across all 3 states—zero expression or DE outcomes touched) boosted dev-20 scorability from `29/40` (72.5%) to **`38/40` (95.0%)**, including **`16/16` (100%)** on Jurkat-seen S1 dev genes!
- **Self-caught leakage prevention before Gate 1**: Re-drawing the 240-gene panel with `keep_min_cells` briefly put 3 genes from our earlier Phase 2A dev-20 run (`IRF7`, `MAPK1`, `ZC3H12A`) into the new 220-gene eval split. We caught this before locking Gate 1, deterministically swapped them out (`IRF7 → TNFRSF18`, `ZC3H12A → CD6`, `MAPK1 → IRF2`) while keeping all 20 Phase 2D dev genes and all 60 S1 genes unchanged, and verified **0 / 41** previously inspected genes appear anywhere in our 220 held-out eval genes (`panel_sha256 = dba38ac5a8525f7c...`).
- **Breakthrough 3-arm dev-20 rescue calibration (`Phase 2D`, \$0.35, `results/phase2d_dev_rescue_summary.json`)**:
  - **`raw_flex` (native 10x Flex)**: **82.5%** broken zero-down outputs; on-target `-TARGET` recall **2.0%**; active-regulator downstream z-score **`+0.087`** (all dev pairs **`-0.020`**); `Rest`/`Stim8hr` context switching **`-0.035`** (worse than state-swapped).
  - **`flex_rescue_parse_cd4` (Parse Evercode unprobed profile)**: **Did NOT rescue** (**86.9%** collapse; all pairs **`+0.006`**), because Parse random-hexamer chemistry also under-captures short ribosomal mRNAs compared to 10x 3' poly-A!
  - **`flex_rescue_10x3p` (unprobed-only 10x 3' poly-A rescue — WINNER)**: Keeping **100% of native `GWCD4i` primary T-cell gene ranks intact** and restoring only the `1,268` missing unprobed KG genes:
    - Cut broken zero-down collapse **8.8×** (**82.5% → 9.4%**)!
    - Boosted on-target `-TARGET` knockdown recall **9.2×** (**2.0% → 18.4%**)!
    - Lifted active-regulator downstream accuracy **6.7×** (**`+0.087 → +0.588`**, `56.7%` sign accuracy) and all-pairs accuracy from **`-0.020 → +0.158`**—**beating BOTH `B1 STRING-KG` (`+0.040`) AND `B2 Nadig Jurkat` (`+0.129`)** on dev-20!
    - Flipped `Rest` vs. `Stim8hr` context switching from **`-0.035 → +0.085`** and raised expressed-vs.-unexpressed regulator discrimination AUROC (`S2` vs. `S4`) from **`0.70 → 0.90`**!

### 3. Why this matters & what happens next
- **Why Phase 3 will run BOTH arms (`raw_flex` + `flex_rescue_10x3p`)**: Running both arms head-to-head on all 220 held-out genes across `Rest`, `Stim8hr`, and `Stim48hr` turns Study 1 into a sharp, paper-grade result answering two questions at once: (1) how catastrophically raw 10x Flex probe drop breaks CellGemma zero-shot, and (2) once that probe-chemistry artifact is fixed without touching any measured gene, whether CellGemma genuinely outperforms STRING-KG and Jurkat cancer-line lookup on unseen primary human CD4⁺ T-cell perturbations and activation states!
- **Phase 3 projected cost (`220 eval genes × 3 states × 2 arms`, `jurkat_global`, `max_tokens = 2048`)**:
  - **Option A — `M = 8` NTC draws/state (Recommended default)**: Exact `2, 2, 2, 2` donor balance across all 4 donors (`10,560` prompts, `3.21 hr`): **\$1.16** (`raw_flex`) + **\$7.26** (`flex_rescue_10x3p`) = **~\$8.42** (`BudgetGuard` hard cap **\$11.50**; total Study 1 projected **~\$9.99 / \$15.00**, leaving ~**\$5.01** buffer).
  - **Option B — `M = 6` NTC draws/state**: `7,920` prompts (`2.42 hr`, `2, 2, 1, 1` donor split): **~\$6.34** (`BudgetGuard` hard cap **\$10.50**).
- **Immediate roadmap**: Codex is running **Gate 1 independent pre-reveal review** now (`AGENTS.md §1`). Immediately after Codex writes `REVIEW.md`, Gemini stops with zero further edits and presents Codex's verdict + Phase 2D results to Dom for explicit confirmation before launching Phase 3.

---

## Technical Verification Checklist for Gate 1 Independent Review (Codex)

1. **Zero-leakage blinding of all 220 held-out evaluation genes**:
   - Confirm `results/phase1_s3_ntc_audit.json` (`targeting_rows_read_count == 0`, `n_intervening_excluded_rows_fetched == 0`), `results/phase1b_qc_and_rescue_ref_audit.json` (only `obs` technical `keep_min_cells` & `keep_total_counts`), `results/phase2_dev20_extraction_audit.json` (`eval_genes_read_count == 0`), `results/phase2_dev20_gpu_audit.json` (`eval_genes_touched == []`), and `results/phase2d_dev20_rescue_gpu_audit.json` (`eval_genes_touched == []`).
   - Confirm `eval_set` (220 genes in `results/study1_prereveal_panel_lock.json`, `panel_sha256 = dba38ac5a8525f7c6570bad64981be53ebd805bcd5aba8436fcadf9e09a50a42`) has **0/41 overlap** with `old_dev20 ∪ new_dev20 ∪ {"MYC"}`.
2. **Unprobed-only rescue integrity (`merge_unprobed_rescue_profile`)**:
   - Verify `src/tcell_perturb/cellgemma_serving.py` appends **only** unprobed genes (`g not in gw_genes`) and never alters any native `GWCD4i` expression value or relative order.
3. **Independent recomputation & offline test suite**:
   - Independently recompute panel strata counts, SHA-256 locks, Phase 2D arm metrics (if desired from `data/processed/phase2d_dev20_rescue_gpu.json` and `data/processed/dev20_de_outcomes.json`), and reconciled Modal billing totals (`results/phase1_2_modal_billing.json`: `\$1.5682 <= \$2.50`).
   - Run `uv run --frozen pytest -v` (zero Modal calls).
4. **Phase 3 runner readiness (`scripts/modal_step3_eval_infer.py`)**:
   - Verify blinding guards (`dev_set`, `hist_set`, zero `DE_stats.h5ad` access), SHA-256 unique seeds, full inner+outer checkpoint validation, `BudgetGuard` (`hard_cap_usd = 11.50`, `worst_case_sec_per_prompt = 2.2`), `timeout = 18000`, `retries = 0`, and default dry-run safety guard (`confirm_phase3: bool = False`).

## Key Artifacts
- [results/study1_prereveal_panel_lock.json](results/study1_prereveal_panel_lock.json) (`panel_sha256 = dba38ac5a8525f7c...`)
- [results/phase1_s3_ntc_audit.json](results/phase1_s3_ntc_audit.json)
- [results/phase1b_qc_and_rescue_ref_audit.json](results/phase1b_qc_and_rescue_ref_audit.json)
- [results/phase2_dev_calibration_summary.json](results/phase2_dev_calibration_summary.json)
- [results/phase2c_causal_diag_summary.json](results/phase2c_causal_diag_summary.json)
- [results/phase2d_dev_rescue_summary.json](results/phase2d_dev_rescue_summary.json)
- [results/phase2d_dev20_rescue_gpu_audit.json](results/phase2d_dev20_rescue_gpu_audit.json)
- [results/phase1_2_modal_billing.json](results/phase1_2_modal_billing.json)
- [scripts/modal_step3_eval_infer.py](scripts/modal_step3_eval_infer.py)
