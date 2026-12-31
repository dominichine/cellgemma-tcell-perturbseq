# Checking the 2,048-token replay

The [study report](../../../STUDY_REPORT.md#replay-diagnostics) compares two runs at 2,048 tokens separately from the effect of extending the new generations. Only 10 of 240 supplemented draws matched both historical lists exactly. All ten had stopped early. Agreement on the first five entries was much more common (158/240). The archives cannot identify the first differing token or establish what caused it.

## Verify the published comparisons

Run these commands from the repository root. Once the locked dependencies are installed, both modes run offline without a model, GPU, knowledge graph or Modal credentials. Use `--offline` with uv if dependencies are cached.

```bash
uv sync --frozen
uv run --frozen python scripts/check_replay.py
git diff --exit-code -- results/token_sensitivity/replay_diagnostic/comparison_summary.csv
```

The [command](../../../scripts/check_replay.py) checks the two arms, ten targets, three states, three cutoffs, draw totals and two comparisons per pair. It checks score changes against the [original pair scores](../../phase4_per_pair_scores.csv), [follow-up scores](../top100.csv) and [historical comparison](../replay.csv), and checks continuation totals against [output counts](../outputs.csv). It regenerates the four-row summary. The public files do not contain the individual lists needed to reconstruct the draw comparisons or the historical consensus overlaps.

## Rebuild all three tables locally

The [implementation](../../../src/tcell_perturb/replay.py) also supports an archive-backed check. It uses the following ignored files under `data/processed/`.

- `phase3_eval_predictions.json`, `phase3_locked_baselines.json` and `eval220_de_outcomes.json`
- `token_sensitivity/manifest.json` and `token_sensitivity/validation.json`
- `token_sensitivity/batch0.json.gz` through `token_sensitivity/batch3.json.gz`

```bash
uv run --frozen python scripts/check_replay.py --from-archives
git diff --exit-code -- results/token_sensitivity/replay_diagnostic/
uv run --frozen pytest -q -rs tests/test_replay.py
```

This verifies the original locks, the [plan](../plan.json), the follow-up manifest and the four checkpoint hashes against [provenance](../provenance.json). It pairs all 480 draws by task identity and checks seeds, recorded prompt hashes and input lengths. It uses stored parsed lists and the [original scoring rules](../README.md#selection-and-pairing) to rebuild each eight-draw consensus, excluding the target from downstream scores. It also checks the 24 fixed IFN mismatches in the original and at all three new cutoffs. Only aggregate tables are written.

## Read the tables

[Draw summary](draw_summary.csv) has six rows. Each arm has an `all` row and two subsets grouped by the **original** finish reason, `length` or `stop`. Use `n` as the denominator for draw counts.

- `exact` requires both ordered lists to match. `up_exact` and `down_exact` compare each direction separately. `first_k` compares up to k entries per direction, retaining shorter lists. `first_up_k` requires at least k positive entries in each list and compares those k.
- `other_draw_first5_matches` repeats the first-five comparison against the other seven new draws for that arm, target and state. Its denominator is `other_draw_n`.
- `same_count` compares generated token counts at 2,048. `replay_continued` counts new generations extending past 2,048. `terminal_only` counts non-exact draws where each direction differs in length by at most one and agrees through the rank before the shorter list’s last entry.
- Sizes count parsed genes. `same_set` ignores order but retains signs. For `median_signed_jaccard`, divide the signed intersection size by the union size for each draw, then take the median. Two empty sets score one.

[Pair comparisons](pair_comparisons.csv) has 120 rows. Each comparison covers 30 target–state pairs per arm. All scores use up to 100 eligible genes.

| Comparison | Earlier score (`old_z`) | Later score (`new_z`) |
| --- | --- | --- |
| `replay` | Original 2,048 | New 2,048 |
| `length` | New 2,048 | New 8,192 from the same generations |

`dz` and `pp` give later minus earlier mean signed z and directional agreement in percentage points, respectively. `b4_z` is the fixed baseline score. `shared` counts genes common to both top lists, `jaccard` divides that count by the union size, and `flips` counts shared genes whose consensus sign changed.

[Comparison summary](comparison_summary.csv) weights each pair equally. `same_z_sign` counts pairs with two positive or two negative scores. `b4_winner_changes` counts strict crossings of B4. `shared` and `flips` sum counts across pairs, so a gene can contribute to multiple pairs. `mean_abs_dz` and `mean_abs_pp` average absolute changes before gains and losses can cancel. The comparisons describe these selected targets. A single replay cannot estimate variability across repeated runs.
