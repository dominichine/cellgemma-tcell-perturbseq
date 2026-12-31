# CellGemma Primary Human CD4⁺ T-Cell Perturb-seq Evaluation (`GSE314342`)

A pre-registered, cryptographically locked, independently audited post-cutoff evaluation of **CellGemma** (`google/cellgemma-e4b`, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`) on **primary human CD4⁺ T-cell genome-scale CRISPRi Perturb-seq** across **resting (`Rest`)**, **8-hour TCR-stimulated (`Stim8hr`)**, and **48-hour TCR-stimulated (`Stim48hr`)** states in Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al. (*Cell* 2026, `GSE314342`).

> **Final Status**: Complete & independently audited ([STUDY_REPORT.md](STUDY_REPORT.md) · [REVIEW.md](REVIEW.md)). `220` locked held-out genes (`214` scorable, `639 / 660` pairs = `96.8%`), `10,560` Stage-1 generations (`2` arms × `3` states × `8` donor-balanced NTC draws), **\$7.87** total reconciled Modal compute, **`25 passed`** offline tests.

---

## Headline Findings

1. **Processed 10x Flex inputs cause `76.5%` unipolar collapse — rescued `10.5×` by a 326-gene 10x-3' unprobed-reference intervention**:
   - Processed `GWCD4i` (10x GEM-X Flex v1) omits `1,268` Parse-minus-Flex KG genes (`100` `RPL*`/`RPS*`-prefixed plus `EEF1A1`, `GAPDH`, `PTMA`, `PABPC1`), driving `4,038 / 5,280` (`76.5%`) zero-down prompts and near-zero recovery (`active top100_z = +0.0425`, `49.9%` sign accuracy).
   - Appending `326` strictly positive unprobed 10x-3' reference genes (`flex_rescue_10x3p`, retaining 100% of measured native ranks before top-1,000 truncation) cuts collapse to `7.3%` (`385 / 5,280`), boosts `-TARGET` recall `4.8×` (`2.95% → 14.20%`), and lifts active downstream recovery by `+0.175` pooled signed z (`+0.0425 → +0.2176`, `53.9%` sign accuracy, gene-clustered $p = 0.00020$).
2. **Simple empirical baselines still beat rescued CellGemma substantially**:
   - Direct Nadig Jurkat lookup (`B2`) beats rescued CellGemma across `49` paired S1 genes (`+0.2761` vs. `+0.0604`, $p = 0.0020$; `37/49` genes won by `B2`).
   - A state-specific constant average knockdown vector (`B4`, estimated from `19` disjoint dev genes) beats rescued CellGemma overall (`+0.1999` vs. `+0.0492`, $p = 4.0 \times 10^{-8}$) and on active regulators (`+0.5043` vs. `+0.2176`, $p = 0.0011$).
3. **Modest `S2` state-associated concordance, but gene-specific state rewiring is unproven**:
   - `S2` canonical T-cell regulators show a positive matched-vs.-swapped state gain (`+0.0431`, $p = 0.0028$), yet permuting target gene labels across 50,000 shuffles retains most of that gain (`+0.0338` null mean, $p = 0.206$), pointing primarily to a shared state-level pattern rather than proven gene-specific state adaptation.
4. **Weak potency calibration & reproducible Type I IFN directional inversions**:
   - Measured residual list length does not distinguish active from inert knockdowns (`AUROC = 0.48–0.57`) and stays long even on inert low-expression `S4` controls (`520–550` measured genes; `0 / 624` prompts containing the target in `Source:` top-1,000).
   - While rescued CellGemma beats `B4` on selected regulators (`BCL10` Stim8hr `+3.46`, `92%`; `MALT1` Stim48hr `+2.13`, `85%`), all 6 QC-verified `STAT2` and `IFNAR2` knockdown pairs show severe directional inversion (`-2.32` to `-0.94`, `11%–32%` acc), ranking `IFI44L`, `MX1`, `IFI6`, and `XAF1` positive opposite all 24 observed negative signs (`obs z = -11.37` to `-2.40`).

![Study 1 Overview: 10x Flex Probe-Drop Collapse vs. Rescue and Downstream Recovery Across Strata](results/figures/fig1_rescue_and_strata.png)

---

## Quick Offline Reproduction (Zero Paid Compute)

All core blinding, scoring, panel-lock, and billing integrity tests run offline in `< 5` seconds using the committed lock manifests and result tables:

```bash
uv sync --frozen
uv run pytest -v
```

To re-run local panel-building or full Phase 4 scoring from raw downloaded JSON archives (`data/processed/`), download `kg_sentences.json` from `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`) into `data/reference_docs/kg_sentences.json` (or set `CELLGEMMA_KG_PATH=/path/to/kg_sentences.json`). Large `.h5ad` source matrices, model weights, and intermediate archives remain strictly outside Git (`.gitignore`).

---

## Repository Map

| Path | Purpose |
| :--- | :--- |
| [STUDY_REPORT.md](STUDY_REPORT.md) | Complete finalized Study 1 report, Plain-English summary, quantitative tables, figures, and scope limitations. |
| [REVIEW.md](REVIEW.md) | Independent Gate 2 adversarial audit by Codex (full independent recomputation of all `1,278` rows & permutation checks). |
| [DECISIONS.md](DECISIONS.md) | Append-only scientific & budget decision log (`D001`–`D007`). |
| [COLLABORATION.md](COLLABORATION.md) | Structured Gemini ↔ Codex peer notes (`[G-001]`–`[G-005]`, `[C-001]`–`[C-002]`). |
| [protocol.md](protocol.md) | Pre-registered Study 1 scientific protocol, 4-stratum 240-gene panel, prompting regimes, baselines, and endpoints. |
| [AGENTS.md](AGENTS.md) | Shared Lead Investigator + Independent Reviewer blinding, anti-loop, and pragmatic review rules. |
| [configs/study1_config.json](configs/study1_config.json) | Machine-readable Study 1 configuration, frozen locks, and reconciled Modal billing totals. |
| [src/tcell_perturb/](src/tcell_perturb/) | Core Python package (`cellgemma_serving.py`, `panel_builder.py`, `scoring.py`, `baselines.py`). |
| [scripts/](scripts/) | Modal Phase 1–4A extraction/inference runners and deterministic local Phase 2/3/4 analysis scripts. |
| [tests/](tests/) | Automated offline unit, blinding, cost-guard, scoring, and independent-review `pytest` suite (`25 passed`). |
| [results/](results/) | Cryptographic lock manifests, final metrics (`phase4_final_eval_summary.json`, `phase4_per_pair_scores.csv`), figures, and billing. |

---

## License

- **Code & tests** (`src/`, `scripts/`, `tests/`): [MIT License](LICENSE).
- **Reports, figures, & derived evaluation tables** (`STUDY_REPORT.md`, `REVIEW.md`, `protocol.md`, `DECISIONS.md`, `results/`): [CC BY 4.0](LICENSE-CC-BY-4.0.txt).
- **Third-party datasets & weights**: Neither `GSE314342` / `GSE264667` raw data nor `google/cellgemma-e4b` weights are redistributed here; they remain under their original licenses / Gemma Terms of Use.
