# CellGemma on primary human CD4⁺ T-cell knockdowns

Adding Jurkat reference values changed **what CellGemma wrote** much more than **how often it got the direction right**. A simple average of previous knockdown responses did better on the downstream test.

| Study 1 measure | Native 10x Flex | Supplemented | State average (B4) |
| --- | ---: | ---: | ---: |
| Completions with no parsed negative residual | 4,038/5,280 (76.5%) | 385/5,280 (7.3%) | — |
| On-target `-TARGET` recall on scorable draws | 151/5,112 (2.95%) | 726/5,112 (14.20%) | — |
| Mean top-100 directional agreement, 182 active pairs | 49.9% | 53.9% | **61.8%** |
| Mean top-100 signed z, same 182 pairs | +0.0425 | +0.2176 | **+0.5043** |

Downstream scores exclude the knocked-down gene. Active pairs had at least 20 other differentially expressed genes at 10% false discovery rate. Directional agreement gained **3.94 percentage points** using unrounded values. Separately, mean signed z rose by 0.1751 across pairs. The gene-level signed-z test gave a mean difference of +0.1811 across 86 genes (nominal two-sided Wilcoxon p = 0.00020). B4 uses one vector per state, averaged over 19 separate development knockdowns.

**Generation limit.** Study 1 allowed **2,048 generated tokens per Stage 1 completion**. The [model card](https://huggingface.co/google/cellgemma-e4b#best-practices) recommends 8,192. The cap affected 17.0% of native and 83.0% of supplemented draws. Most outputs without a negative entry stopped early. The original development comparison of 2,048 and 4,096 used native inputs only.

**Post hoc check on ten targets.** In a separate paired run, all 24 highlighted IFN transcript mismatches persisted at 2,048, 4,096 and 8,192 tokens. Across the 30 supplemented pairs, top-100 agreement moved from 50.27% to 49.37%. Even at 8,192, 198/240 supplemented generations reached the limit. The original 220-target results and Figure 4 remain at 2,048.

**Replay caveat.** With the same prompts and seeds, only 10/240 supplemented draws reproduced both ordered gene lists exactly at 2,048 tokens. Across 30 pairs, the mean absolute change in directional agreement was **4.87 percentage points on replay** and **2.97 points when extending the new outputs to 8,192**. Batch differences may have contributed. The exact cause is unknown. We compare lengths only within the new generations and interpret small changes cautiously. [Replay diagnostics](STUDY_REPORT.md#replay-diagnostics)

**[Figure 4 · IFN target ranks](results/figures/fig4_ifn_target_ranks.png)** · [Post hoc ten-target length comparison](STUDY_REPORT.md#paired-token-sensitivity) · [Full results](STUDY_REPORT.md) · [Methods](protocol.md) · [Codex audit](REVIEW.md)

## What changed in the inputs

The supplemented arm (`flex_rescue_10x3p`) added scaled values from Jurkat 10x 3′ controls for 326 genes absent from the processed 10x Flex matrix, including 91 with RPL/RPS prefixes. Compared with `raw_flex`, this displaced 178.92 native entries on average from the top 1,000 in `Source:` and 175.54 in `Mean Global prediction:`. The comparison tests those changes together. It cannot establish physical probe absence, isolate a ribosomal cause or attribute the result to either list separately.

![Native and supplemented inputs differ sharply in the fraction of lists with no negative entry. B4 has the highest mean signed z on active pairs.](results/figures/fig1_rescue_and_strata.png)

*Figure 1 uses historical labels. “Probe-Drop” and “Unprobed Rescue” refer to processed-matrix coverage and supplementation. “Zero-Down” means no parsed negative residual. Roster labels describe the two screens checked, with training exposure uncertain.*

## Study and scope

Study 1 evaluated frozen `google/cellgemma-e4b` (revision `6212145e0131d3744171739ea5232afc6aaa7c76`) on Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al., *Cell* 2026, [GSE314342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314342). It covers resting, 8 h and 48 h stimulated cells. After prompt calibration on 20 disjoint genes, 220 evaluation targets were held out for zero-shot testing. Of 660 possible target–state pairs, 639 were scorable across 214 genes. The [protocol](protocol.md) and [predictions](results/phase3_eval_predictions_lock.json) were locked in the repository before unblinded scoring. We make no claim of formal public preregistration.

- On 145 pairs covering 49 genes, direct Jurkat lookup (B2) scored +0.2761 against +0.0604 for supplemented CellGemma (37/49 genes higher, p = 0.0020). Across all 639 pairs B4 scored +0.1999 against +0.0492 (p = 4.0 × 10⁻⁸).
- Among canonical T-cell regulators, matching cell state helped (+0.0431, p = 0.0028), but shuffling target identities retained most of the gain (mean +0.0338, permutation p = 0.206). Target-specific state adaptation remains unresolved. Residual list length poorly separated active from inert pairs (AUROC 0.48–0.57).
- BCL10 at 8 h and MALT1 at 48 h outscored B4. In a post hoc comparison STAT2 and IFNAR2 had the lowest two supplemented signed-z scores in each state. The signs describe residuals relative to a Jurkat reference. Their interpretation depends on that reference.

The original study closed at **$7.87249503** in Modal charges. Codex independently reproduced all 1,278 pair rows and recommended narrower conclusions. [Decisions](DECISIONS.md) and [peer notes](COLLABORATION.md) preserve that history. The new sensitivity analysis is separate.

## Reproduce offline

From the repository root, with uv and the locked dependencies, these commands require no GPU, model weights or knowledge graph.

```bash
uv sync --frozen
uv run --frozen python scripts/plot_ifn_target_ranks.py
uv run --frozen python scripts/summarize_token_sensitivity.py
uv run --frozen python scripts/check_replay.py
uv run --frozen pytest -q -rs
```

| Checkout | Current suite | Historical at `9e6931f` |
| --- | --- | --- |
| Tracked files alone | 36 passed, 6 skipped | 21 passed, 4 skipped |
| Original and follow-up archives available | 42 passed | 25 passed |

Four historical checks use ignored `data/processed/` files for development prompt exposure, calibration, the archive hash chain and full evaluation rescoring. They require Phase 2/2C/2D generation archives, development outcomes, the Jurkat lookup, Phase 3 predictions and baselines, and Phase 4 outcomes. A fifth checks the new manifest and historical subset. A sixth rebuilds the [replay diagnostics](results/token_sensitivity/replay_diagnostic/README.md) from those study files and the private follow-up checkpoints. The public `check_replay.py` command verifies the aggregate comparisons and regenerates the four-row summary.

With the original Phase 3 predictions, locked baselines and Phase 4 outcomes, run the following locally.

```bash
uv run --frozen python scripts/analyze_token_archive.py
uv run --frozen python scripts/run_token_sensitivity.py
```

The second command is a dry run. See [verification and data requirements](results/token_sensitivity/README.md). Rebuilding the original panel or rerunning the historical evaluator additionally needs the appropriate source archives and pinned `kg_sentences.json` at `data/reference_docs/kg_sentences.json` or `CELLGEMMA_KG_PATH`. The [configuration](configs/study1_config.json), [implementation](src/tcell_perturb/), [scripts](scripts/), [tests](tests/) and [locked results](results/) are available here.

## Licensing

[MIT](LICENSE) covers code and tests. [CC BY 4.0](LICENSE-CC-BY-4.0.txt) covers reports, figures and derived tables. The source data and model weights remain subject to their own licences and Gemma terms and are excluded from distribution.
