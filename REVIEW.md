# Plain-English Guide for Dom

**Gate 1 verdict — revise. Keep Phase 3 on hold.**

1. **Purpose.** Check whether the 220 evaluation genes stayed sealed and whether CellGemma can run safely within budget.
2. **What happened.** All 41 development and diagnostic targets stayed out of the evaluation panel. I reproduced the improvement from the 10x reference. However, the extractor loaded response counts and knockdown flags for every available row before selecting development genes. I found no evidence that anyone saw the held-out values or used them to choose genes or prompts. Spend was **$1.5682 of $2.50**, leaving **$13.4318 of $15**. This review added **$0**.
3. **Decisions.** A rerun cannot undo the read. I recommend keeping the panel fixed and continuing only if Dom accepts a documented departure from the zero-read rule. Fix the extractor and time limit first. A stalled run could cost $13.12 against the $11.50 limit. Keep eight draws for equal donor representation.
4. **Roadmap.** Phases 1–2D and this single review pass are complete. Pause for Dom's decision. Phase 3 would lock predictions and baselines before Phase 4 scoring and Gate 2.

## Scope and evidence

Study 1, GSE314342, `google/cellgemma-e4b` at `6212145e0131d3744171739ea5232afc6aaa7c76`. Reviewed clean `main` at `42edcd12c046e8f97aeebfbea53ce2870b3250c9`. I read the study rules, protocol, decisions and configuration first, then calculated results from the local JSON archives before reading the handoff or implementation. I subsequently traced both source revisions and replayed sampling with the local, hash-verified knowledge graph. I opened no study HDF5 files and made no Modal calls.

## Blocking

### The development extractor read held-out outcome summaries

In [the Phase 2 extractor](scripts/modal_step2_dev_calib.py#L193), lines 197–203 read whole columns. The [reader](scripts/modal_step2_dev_calib.py#L81) requests `obj[:]` or all categorical codes. Beyond row identifiers, this loads `n_downstream`, `ontarget_significant`, `neighboring_gene_KD`, `distal_offtarget_flag` and `n_cells_target` for **every represented target**, including any held-out rows present. The first two alone reveal response magnitude and knockdown success. The development mask comes later, at lines 208–214. Both zero counts at lines 328 and 345 are constants.

I reproduced this with synthetic rows ordered development, held-out, development. Both `a6d60de` and the reviewed revision requested rows 0, 1 and 2 for all five columns. The three detailed layers (`zscore`, `log_fc`, `adj_p_value`) requested only rows 0 and 2. The original script hash matches the Phase 2 GPU audit. The extraction logic remained unchanged for the new development panel.

The visible downstream path indexes the summaries only for selected development rows and exports only those rows. The exact number of represented held-out targets cannot be established from the development files. **Zero overlap in the prompt records is verified. Zero held-out outcome reads cannot be certified.**

**Recommended correction.** Form the allowed row indices from target identifiers first. Slice every outcome and sensitivity column at those indices, including categorical codes. Derive audit counts from actual requested indices and test separated rows. Preserve the old audits and document the incident and Dom's ruling in the append-only decision log. Keep all evaluation targets fixed. No further access to real outcomes is needed to test the fix.

## Major

### The $11.50 Phase 3 cap is not enforced through a stall or resume

The [runner](scripts/modal_step3_eval_infer.py#L303) checks before loading the model and before every chunk. At $2.6244/hour it reserves $0.27090 for 90 seconds plus 128 prompts at 2.2 seconds each, and $0.20529 for a subsequent full chunk. I verified that $11.24 prior spend blocks model loading and that the elapsed-time check can stop the next chunk.

The reservation cannot interrupt [an in-flight generation](scripts/modal_step3_eval_infer.py#L356). The 18,000-second timeout permits **$13.122** at the configured rate. The $11.50 allowance buys only **15,775 seconds** before overhead. The pre-load check omits time already spent building prompts. On resume, [the ledger](scripts/modal_step3_eval_infer.py#L395) carries only successful load and generation time, omitting preparation, commits and interrupted work. Phase 2D's GPU app actually billed $0.34846 against $0.3227 estimated.

**Before spending**, bound the whole invocation by the remaining allowance with room for startup and shutdown. For example, 15,000 seconds costs $10.935 on a fresh run at the stated rate. Reconcile all prior billed attempts before resuming, reduce the deadline accordingly and refuse a restart without sufficient headroom. Keep the existing chunk checks and zero retries.

### Distinguish calibration scores from the primary endpoint

[Phase 2D](scripts/analyze_phase2d_rescue_calib.py#L193) selects by the mean signed z-score among up to 100 genes pooled across signs. Protocol §5 specifies mean z for predicted increases minus mean z for predicted decreases. [The scorer](src/tcell_perturb/scoring.py#L181) computes both, using up to 50 genes per sign for the latter and substituting zero for an absent side. **24 of 38 raw pairs** have no measured negative consensus. This choice changes even the sign of the raw average. Report both scores separately, freeze the missing-side rule and report list coverage before reveal. Both calculations favor the 10x rescue.

The recovery scores exclude the target. The [activity input](scripts/analyze_phase2d_rescue_calib.py#L103) uses [full output lengths](src/tcell_perturb/scoring.py#L54), including the target and unmeasured genes. Use measured, non-target counts for downstream activity and retain full length as an output diagnostic. In the 10x arm, removing the target alone leaves 8-hour active-versus-inert AUROC at 0.500. Also restricting to measured genes yields 0.679 (4 active, 7 inert). The reported 0.90 compares five S2 genes with two S4 genes, a different question.

## Independent verification

### Blinding and panel reconstruction

- **Phase 1.** The control mask precedes expression slicing. The 12 donor-state totals sum to 11,018 controls in 36 contiguous runs, with zero intervening rows reported. The CSR reader breaks at gaps. Phase 1B uses technical metadata only for study eligibility, requiring both flags, at least two donors and 100 cells in each state. I verified the resulting catalog membership. The underlying donor rows were unavailable locally.
- **Phase 2 through 2D.** The 320 original generations cover 20 targets. The 60 diagnostic prompts cover four of those plus MYC. The 480 rescue generations cover 20 new targets. Their union of 41 has **zero** overlap with evaluation. The current development export contains 57 rows for 19 genes across three states. KMT2D is absent. The parent extraction audit records 43 rows, but the old outcome vectors are no longer local. The diagnostic and GPU runners use controls and external priors without study outcome reads. The CPU exception is detailed above.
- **Lock.** I independently replayed seed `20261230` on the original 9,571 candidates and the 8,585 passing the new eligibility rules. I reproduced the original `88257613…` and intermediate `c59dac3d…` locks, then the three S2 replacements IRF7 → TNFRSF18, ZC3H12A → CD6 and MAPK1 → IRF2. All 20 current development and 60 S1 genes stayed fixed through replacement. The final canonical hash of the selection fields through `records` matches the configuration and panel, `dba38ac5a8525f7c6570bad64981be53ebd805bcd5aba8436fcadf9e09a50a42`. Catalog, graph, rescue profile, development outcomes and Jurkat lookup file hashes also match.

| Stratum | Dev | Eval | Rechecked against local inputs |
| --- | ---: | ---: | --- |
| S1 | 8 | 52 | Expressed and in Jurkat |
| S2 | 6 | 84 | Canonical, expressed, outside Jurkat. Eval includes 58 K562-seen and 26 outside both rosters |
| S3 | 4 | 56 | Outside both rosters. 20 per expression third overall, 18/18/20 in eval |
| S4 | 2 | 28 | Maximum state expression 0.009592, at least 10 triples, absent from the stored top-1,000 union |

### Phase 2D recomputation

I used `phase2d_dev20_rescue_gpu.json` and `dev20_de_outcomes.json` directly. All 57 stored z and log-fold-change vectors contain 10,282 finite values each. Extraction replaces non-finite values before export, so this check applies to the stored vectors. Each arm has four matched donors per gene and state. I averaged signed weights `1/log2(rank + 2)` using zero-based ranks within each sign and zero for omissions. I removed the target and unmeasured genes, sorted by absolute score with symbol ties, then averaged signed observed z within each pair and equally across pairs.

| Arm | No decreases / 160 | Target decrease / 152 | Mean signed z, 38 pairs | Active, 10 pairs | Sign accuracy | Matched minus swapped | Up minus down, 38 pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `raw_flex` | 132 | 3 | −0.019918 | +0.087164 | 48.24% | −0.035445 | +0.046841 |
| `flex_rescue_10x3p` | 15 | 28 | +0.158366 | +0.588244 | 51.45% | +0.084662 | +0.251267 |
| `flex_rescue_parse_cd4` | 139 | 3 | +0.006476 | +0.049644 | 48.55% | +0.047435 | +0.025161 |

The first six numeric columns reproduce the summary to rounding. Collapse counts use every prompt. Target recall uses only 38 scorable pairs × 4 draws. Retaining the target would inflate the 10x mean to +0.175210. Recounting significant non-target genes gives the same ten active pairs despite one-count discrepancies for MTG2 and NR4A1 at rest. The 10x state advantage is exploratory. Only 9/19 gene differences are positive, paired one-sided Wilcoxon p = 0.539, and omitting CD247 as an influence check gives −0.028557.

### Rescue and held runner

- [Phase 1B](scripts/modal_step1b_qc_and_rescue_ref.py#L149) takes the Parse gene list minus the canonical Flex list. This gives 1,268 candidates. The full graph minus the canonical list gives 1,887. The positive 10x reference actually adds **326 genes**, including 91 RPL/RPS-prefixed symbols. Parse adds 1,201. Neither profile intersects the canonical panel or any locked target. The 10x values use up to 500 external Jurkat controls and a median ratio of shared high-expression values against resting controls. I found no held-out outcomes in this path.
- [Merging](src/tcell_perturb/cellgemma_serving.py#L49) preserved the native float32 values and relative order in all three state-mean checks. The 10x additions displaced 180, 176 and 180 native genes from the top 1,000 at rest, 8 hours and 48 hours. These are illustrative means. Actual prompts use individual controls. Both `Source` and `Mean Global prediction` change. The comparison tests the whole reference intervention. It cannot isolate ribosomal genes or assay chemistry.
- [Phase 3](scripts/modal_step3_eval_infer.py#L113) has no outcome input. Both overlap guards rejected injected development and historical names. The local entry point defaults to dry-run. The model volume is read-only, the pinned model and frozen sampling settings agree, and retries are zero. The runner records the supplied panel digest without recomputing it. Use the verified lock and pass the historical exclusions explicitly for a direct launch.
- I reproduced all 320 original and 480 rescue seeds. An offline exercise of the runner's selection and task loops with stand-in prompts and partly synthetic guides produced 10,560 distinct IDs and seeds, two draws per donor per arm, state and gene. Only 3,520 task seeds could be checked with actual guide IDs from development. The full production guide list is on the volume. The runner rejects seed collisions before loading the model. Checkpoint validation rejected mismatched IDs, manifest, both prompt hashes and every inner identity field including seed. The final prediction file gets a separate SHA-256. Verify its coverage and lock the four baselines before unblinding.
- **Billing.** The eight app totals and all four resource totals independently sum to $1.56821971, leaving $0.93178029 under the early cap and $13.43178029 overall. This reconciles the local billing artifact only. The M = 8 and M = 6 projections reproduce at $8.42 and $6.34. At the full Phase 3 cap, $1.93178029 remains for later work.

## Minor and reporting notes

- The dev STRING comparison gives +0.040124 over 38 pairs using uniformly negative partner signs. Compare the Jurkat lookup on the same 16 S1 pairs as the model, +0.12899 versus +0.15505. Restricting the lookup to the 10,252 measured graph genes gives +0.13009. OGT lacks a lookup, leaving 51/52 S1 evaluation comparators. Retain OGT and report paired coverage separately.
- The S4 union uses state means and the first 12 controls per donor-state. Check actual chosen prompts for S4 appearances without replacing targets. Describe S2b absence relative to the two checked rosters. The one-off Phase 2C diagnostic lacked the usual budget guard. Its costs are included above.

## Offline verification record

`uv run --frozen pytest -v` passed all 14 original tests. With [the independent checks](tests/test_independent_review.py), **17 passed and 1 failed as expected**. The expected failure is limited to the synthetic held-out read. Running `uv run --frozen pytest -v --runxfail tests/test_independent_review.py -k restricts_outcome_columns` exposed that failure directly on all five columns. I read no held-out outcomes, ran no paid jobs and made no remote pushes.
