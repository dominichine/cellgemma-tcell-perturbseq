# HANDOFF.md — Study 1 Final Closeout (`D001`–`D007`)

**Status**: **Study 1 CLOSED OUT & FINALIZED** (**\$7.8725 / \$15.00** reconciled Modal spend across all 10 runs; **\$7.13** unspent; zero active Modal apps; `25 passed` offline tests; Gate 1 [`ea02584`] and Gate 2 [`09e85ef`] independent Codex audits complete; pushed to `https://github.com/dominichine/cellgemma-tcell-perturbseq.git`).

## Plain-English Summary

1. **Purpose**: Evaluate frozen `google/cellgemma-e4b` (`6212145e…`) zero-shot on 220 locked held-out primary human CD4⁺ T-cell CRISPRi perturbations across `Rest`, `Stim8hr`, and `Stim48hr` states in the strictly post-cutoff *Cell* 2026 atlas (`GSE314342`).
2. **Outcome & verified spend**:
   - Total actual Modal spend: **\$7.87 / \$15.00** (**\$1.57** Phases 1–2D + **\$6.30** Phase 3 for all `10,560` prompts + **\$0.004** Phase 4A unblinding; zero active apps).
   - Every lock, SHA-256 hash, score row (`1,278` pairs), and billing sum was independently reproduced by Codex in [REVIEW.md](REVIEW.md) (`25 passed`, zero skips or xfails).
   - All Gate 2 prose, statistical-specificity, and public-release path refinements (`D007`) have been incorporated into [STUDY_REPORT.md](STUDY_REPORT.md), [README.md](README.md), and the three figures (`fig1`–`fig3`), with zero secrets verified across working tree and full Git history.
3. **Final takeaway**:
   - Processed 10x Flex inputs cause `76.5%` zero-down output collapse (`active top100_z = +0.043`); appending `326` positive unprobed 10x-3' genes cuts collapse `10.5×` (`7.3%`) and lifts active recovery `+0.175` (`+0.043 → +0.218`, `49.9% → 53.9%` sign accuracy, $p = 0.00020$).
   - Even after rescue, empirical Jurkat lookup (`B2`: `+0.276` vs. `+0.060`, $p = 0.0020$) and a constant dev-19 average knockdown baseline (`B4`: `+0.200` vs. `+0.049` all, `+0.504` vs. `+0.218` active) still substantially outperform CellGemma.
   - `S2` shows modest state-associated concordance (`+0.043`, $p = 0.0028$), but Codex's 50,000-shuffle target-label permutation test (`+0.034` null mean, $p = 0.206$) shows gene-specific state rewiring remains unproven.
   - Residual list length does not calibrate active vs. inert potency (`AUROC = 0.48–0.57`) and shows weak abstention on inert low-expression `S4` controls (`520–550` measured genes); Type I IFN activator knockdowns (`STAT2`, `IFNAR2`) show 6/6 reproducible directional inversions (`IFI44L`/`MX1`/`IFI6`/`XAF1` positive opposite all 24 observed negative signs).

## Authoritative Deliverables
- Final report: [STUDY_REPORT.md](STUDY_REPORT.md)
- Independent Gate 2 audit: [REVIEW.md](REVIEW.md)
- Append-only decision log (`D001`–`D007`): [DECISIONS.md](DECISIONS.md)
- Gemini ↔ Codex peer notes: [COLLABORATION.md](COLLABORATION.md)
- Locked metrics & billing: [results/phase4_final_eval_summary.json](results/phase4_final_eval_summary.json), [results/phase4_per_pair_scores.csv](results/phase4_per_pair_scores.csv), [results/study1_final_modal_billing.json](results/study1_final_modal_billing.json)
