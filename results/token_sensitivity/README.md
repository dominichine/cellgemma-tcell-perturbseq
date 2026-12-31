# Post hoc Stage 1 output-length sensitivity

This follow-up uses the closed Study 1 inputs. The [plan](plan.json) records the model, historical input hashes, task-manifest digest, code hashes, comparisons and limits. The full manifest, app identity, ledger, token IDs and draw-level checkpoints stay in ignored storage.

## Selection and pairing

1. The deliberately selected block contains two repeated IFN mismatches (STAT2 and IFNAR2), the resting IRF2 contrast and two high-scoring examples (BCL10 at 8 h and MALT1 at 48 h).
2. The expression block comes from the [locked panel](../study1_prereveal_panel_lock.json) with all three states available in both arms of the [pair table](../phase4_per_pair_scores.csv). Remove the first five from the 212 complete targets. Sort the remaining 207 by numeric control expression and then symbol. The floors of 10%, 30%, 50%, 70% and 90% of 207 give zero-based positions 20, 62, 103, 144 and 186, yielding CST3, LTBP4, MAPK8, HDAC2 and NFKB2. Selection uses only availability and baseline expression. All weak responses and technical QC failures stay in the analysis.

Each block runs native then supplemented, with 120 prompts per batch. Use the same eight control draws per target and state (two per donor), archived task seeds, Jurkat shift, two 1,000-gene inputs and turn wrapper. Rebuild all 480 tokenized prompts and verify each Phase 3 hash before model load. The maximum original input of 4,824 plus 8,192 fits the 16,384 context. Reuse the Phase 3 image and verify its vLLM, Transformers and Torch versions through the original manifest digest. Use the cached pinned checkpoint and tokenizer, temperature 0.7, top-p 1, top-k −1, EOS and end-of-turn stops.

Slice only generated token IDs. Decode each prefix separately, including any partial gene at the boundary. Keep the first occurrence of each valid signed gene. A shorter prefix is censored when later tokens exist. A final length stop is still censored at 8,192. A natural stop exactly on a boundary is counted as a stop. Never select on early stopping.

For each complete eight-draw group use the [original scorer](../../src/tcell_perturb/scoring.py). Mean signed weights use ±1/log₂(r + 2), r zero-based within sign, with omitted genes contributing zero. Drop the target, unmeasured genes and weights of magnitude ≤10⁻¹² before ordering by absolute mean weight then symbol. Keep the original 10,282-symbol measured universe and the same state-specific B4 vector. Directional agreement omits measured z of magnitude ≤10⁻¹². Empty scores and undefined overlaps are blank. Ranks start at one.

Compute differences within each new trajectory group against its own 2,048 prefix. Report the top 100 and separately the top 50, overlap as intersection divided by union, and sign changes within the intersection. Compare replayed lists and scores with [Phase 3](../phase3_eval_predictions_lock.json) separately. Primary focus is the six supplemented STAT2/IFNAR2 pairs and all 24 fixed transcript comparisons (IFI44L, MX1, IFI6, XAF1), retaining losses from the top 100, zeros and omissions. IRF2 is a separate contrast. Draws, nested prefixes, shared targets and co-varying transcripts do not provide independent replications.

## Cost controls

The [posted rates](https://modal.com/pricing) were checked against workspace billing. Hourly costs are $1.99 for one L40S, $0.0473 per physical core and $0.008 per GiB. Eight cores and 32 GiB bring this to $2.6244/h. Both requests and limits are explicit. At the rounded ceiling of $0.00074/s, 4,500 seconds cost at most $3.33. An extra $1.50 covers overhead, transfer and uncertainty. No image build or persistent volume writes are planned. Four private compressed checkpoint transfers are bounded at 32 MiB each ($0.04/GiB egress), with an ephemeral dictionary for handoff. This budget is separate from Study 1.

The local parent reserves the entire allowance before starting a subprocess. Startup has 300 seconds, execution at most 3,900 and shutdown 300. A [function timeout](https://modal.com/docs/guide/timeouts) alone would omit scheduling. A persistent absolute deadline and independent watchdog cover setup, stalls and cancellation. The worker claims entry once to reject [preemption restarts](https://modal.com/docs/guide/preemption), allows 240 seconds for loading and reserves 900 seconds plus 45 for saving each whole batch. Errors end the attempt. Shutdown checks the bound app ID, name, stopped status and empty container list. Resource billing is filtered by that app and may lag.

## Offline verification

From the repository root with the original three ignored JSON archives (predictions, outcomes and locked baselines), run the following. The first command checks hashes, selection, task identity, scores and plan without contacting Modal.

```bash
uv run --frozen python scripts/run_token_sensitivity.py
uv run --frozen python scripts/analyze_token_archive.py
uv run --frozen pytest -q -rs
```

The separate offline scorer, `uv run --frozen python scripts/score_token_sensitivity.py`, additionally requires the private follow-up checkpoints. It validates whole batches and writes only derived summaries for completed groups. Paid submission requires an explicit execution flag and a fresh one-shot ledger. The study authorisation does not extend to another attempt.

## Completed follow-up

The four batches ran in the planned order. All 480 prompts matched their archived token hashes. The [provenance record](provenance.json) reports batch hashes, generation seconds and runtime versions. The panel contains 17 active pairs and 26 QC passes among 30 pairs. Block summaries weight each target–state pair equally. Read the [paired results](../../STUDY_REPORT.md#paired-token-sensitivity) and [separate charge summary](cost.json) alongside the data.

| File | Unit and meaning |
| --- | --- |
| [outputs.csv](outputs.csv) | 180 eight-draw groups. `omitted` counts prefixes with more generated tokens, `final_length` counts actual length stops observed by that cutoff, and `stopped` counts natural stops. Acquisition is relative to the new 2,048 prefix. |
| [top100.csv](top100.csv) and [top50.csv](top50.csv) | 180 rows each. Actual depth, intersection size, Jaccard overlap, sign changes on shared genes, mean signed z and sign accuracy, within-run changes and locked B4 scores. Accuracy changes are fractions, multiplied by 100 for percentage points. |
| [isgs.csv](isgs.csv) | 72 rows. Four fixed transcripts for six supplemented pairs across three limits. Weight, sign, rank and top-100 membership are separate so losses remain countable. |
| [replay.csv](replay.csv) | 60 rows. Exact ordered matches of both parsed lists among eight draws, historical scores and new 2,048 minus historical 2,048 differences. |
| [summary.csv](summary.csv) | 36 aggregate rows by arm, block, limit and depth. `all` includes both blocks. Draw counts repeat across depths. Mean Jaccard weights pairs equally, while `shared` and `sign_changes` sum shared positions and changes. |

With tracked files alone, run the following from the repository root to check the public tables and regenerate the aggregate CSV. This checks the paired arithmetic, historical scores, static B4 values across limits, denominators and coverage. The private checkpoints are needed to reconstruct individual consensus scores.

```bash
uv run --frozen python scripts/summarize_token_sensitivity.py
git diff --exit-code -- results/token_sensitivity/summary.csv
```

## Historical replay diagnostics

The [offline diagnostic](replay_diagnostic/README.md) compares the two 2,048-token samples separately from the within-run length change. With tracked files, run `uv run --frozen python scripts/check_replay.py` to verify the public comparisons and reproduce the [summary](replay_diagnostic/comparison_summary.csv). Reconstructing the [draw counts](replay_diagnostic/draw_summary.csv) and [consensus overlaps](replay_diagnostic/pair_comparisons.csv) requires the private checkpoints.
