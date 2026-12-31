# HANDOFF.md — Study 1 Final Gate 2 Handoff (`D001`–`D006`)

**Status**: Phases 1–4 complete (**\$7.8725 / \$15.00** reconciled Modal spend across all 10 runs; **\$7.13** under budget; zero active Modal apps). All held-out results, figures, and [STUDY_REPORT.md](STUDY_REPORT.md) are committed locally on `main` (not pushed) and ready for **Gate 2 independent Codex final audit**.

## Plain-English Guide for Dom

1. **Purpose of Phases 3–4**: Score all 220 held-out primary human CD4⁺ T-cell genes across `Rest`, `Stim8hr`, and `Stim48hr` under both native 10x Flex (`raw_flex`) and our 10x-3' unprobed-only rescue (`flex_rescue_10x3p`), lock all predictions and baselines cryptographically, unblind ground truth, and test CellGemma fairly against pre-committed baselines.
2. **What happened (spend & headline results)**:
   - **Total actual spend**: **\$7.87 / \$15.00** (**\$1.57** Phases 1–2D + **\$6.30** Phase 3 for all 10,560 prompts in `2.34 hr` + **\$0.004** Phase 4A unblinding).
   - **Scorability**: `639 / 660` (`96.8%`) locked gene×state pairs scorable (`0` non-finite values; `481` technical-QC-verified; `182` active `>= 20` DEGs).
   - **Rescue replicated decisively**: `flex_rescue_10x3p` cut zero-down collapse **10.5× (`76.5% → 7.3%`)**, jumped `-TARGET` recall **4.8× (`2.95% → 14.20%`)**, lifted active-regulator accuracy **5.1× (`+0.043 → +0.218`, $p = 0.0002$)**, and beat `B1 STRING-KG` (`-0.224`, $p = 7.9 \times 10^{-5}$).
   - **Simple empirical baselines still beat CellGemma overall**: `B2 Nadig Jurkat` beats rescued CellGemma **4.6×** on the 49 paired S1 genes (`+0.276 vs. +0.060`, $p = 0.0020$), and `B4 Dev-20 Generic Mean` beats it **2.3×–4.1×** (`all: +0.200 vs. +0.049`, $p = 4.0 \times 10^{-8}$; `active: +0.504 vs. +0.218`, $p = 0.0011$).
   - **Real `Rest` vs. `Stim` switching on T-cell regulators (`S2`)**: Statistically significant and leave-one-gene-out robust (`+0.043`, $p = 0.0028$, `67.1%` positive; active `n=85`: `+0.034`, $p = 0.034$), though `Stim8hr` and `Stim48hr` are poorly distinguished and stimulation-gain ranking fails.
   - **Hallucination & Type I IFN sign inversion**: CellGemma still hallucinates **516–565 measured non-target DEGs** on unexpressed `S4` genes (`0.0%` actual `Source:` presence; active-vs.-inert AUROC `0.48–0.57`), and emits the exact same `+ISG` program for Type I IFN activators (`STAT2`, `IFNAR2` — **6/6 sign inversions**, `11%–32%` acc) as for IFN repressor `IRF2` (`+1.548`, `73%` acc) — while nailing `BCL10` (`+3.46`, `92%`) and never-seen `MALT1` (`+2.13`, `85%`) above `B4`.
3. **Open decisions after Gate 2 Codex review**: Whether to (a) archive Study 1 cleanly as-is and optionally push `/Users/dom/Projects/cellgemma-tcell-perturbseq` to GitHub, and/or (b) test targeted follow-up questions with the remaining \$7.13 budget (if desired).
4. **Roadmap**: Codex is running **Gate 2 independent final audit** now (`AGENTS.md §1`). Immediately upon Codex exit, Gemini will stop with zero further edits and present `REVIEW.md` + `STUDY_REPORT.md` to Dom.

---

## Gate 2 Technical Verification Checklist for Codex

1. **Cryptographic provenance & unblinding order**:
   - Verify Git history shows `results/phase3_baselines_lock.json` (`d61226c`) and `results/phase3_eval_predictions_lock.json` (`6b00213`) were locked and committed **before** Phase 4A unblinding (`results/phase4_unblinding_audit.json`).
   - Verify SHA-256 chain across `study1_prereveal_panel_lock.json`, `phase3_baselines_lock.json`, `phase3_eval_predictions_lock.json`, `phase4_unblinding_audit.json`, and local `data/processed/` archives.
2. **Independent recomputation from raw local Phase 3 & Phase 4 archives**:
   - Independently recompute Endpoint 1 (`raw_flex`, `flex_rescue_10x3p`, `B1`, paired `B2` on 49 S1 genes, `B4`), Endpoint 2 (`S2` & `active_any_state` 3×3 context switching + Wilcoxon $p$ + LOO check), Endpoint 3 (measured non-target activity AUROC & `S4` `0.0%` actual `Source:` presence), and IFN sign-inversion case studies (`STAT2`, `IFNAR2`, `IRF2`, `BCL10`, `MALT1`) directly from `data/processed/phase3_eval_predictions.json`, `data/processed/phase3_locked_baselines.json`, and `data/processed/eval220_de_outcomes.json`.
   - Confirm strict cis-target exclusion and exact `2, 2, 2, 2` donor balance across all 10,560 Phase 3 records.
3. **Gate 1 `xfail` retirement & billing check**:
   - Confirm `tests/test_independent_review.py::test_dev_extractor_restricts_outcome_columns_before_reading` now passes cleanly (`XPASS` on `uv run --frozen pytest -v -rxX`), retire its `@pytest.mark.xfail` marker if verified, and reconcile `results/study1_final_modal_billing.json` (`$7.8725 / $15.00`).
4. **Full report & figure check**:
   - Verify every numerical claim in [STUDY_REPORT.md](STUDY_REPORT.md) matches `results/phase4_final_eval_summary.json` and `results/study1_final_modal_billing.json` without overclaiming.
