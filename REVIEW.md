# Plain-English Guide for Dom

**Gate 2 verdict — revise the scientific conclusions before release. Keep the locked study and scores.**

1. **Purpose.** Check whether the predictions were fixed before the answers were opened, whether the scores add up and what the experiment actually shows.
2. **What happened.** The locks check out. I reproduced all 1,278 model score rows. Adding the reference raised the share of correct directions from **49.9% to 53.9%** on active cases. The development-set average and a lookup from earlier experiments still scored higher on their respective comparisons. Study spending was **$7.8725 of $15**, leaving **$7.1275**. This review cost **$0**.
3. **Decision.** I recommend keeping the results and narrowing the claims. Matching the cell state helped for one group even when I shuffled the gene names. The study cannot tell how many predictions are false alarms or how accurately it predicts each person's own results. These distinctions affect what a researcher could rely on. No new model run is needed.
4. **Roadmap.** Phases 1–4 and the single final review are complete. Pause for Dom's decision on the report. No automatic follow-up edits, paid work or push.

## Scope and verdict

Reviewed clean `main` at `a191659dd828cbe0562fc962c408196ab263771d` on 2026-12-31. I started with the rules, protocol, decisions, Git history and source archives. D006 and [G-003/G-004](COLLABORATION.md) already described the expected findings. I used the pre-reveal scoring definitions and my own calculations, without importing the study scorer, before opening the handoff, report, Phase 4 analysis script or final score tables. I then checked the code changes, tables, three figures and cited examples.

### Blocking

**Hold the report for scientific corrections.** The [main findings](STUDY_REPORT.md#L14-L31) attribute a state-matching signal to individual genes and count residual-list entries as false biological calls. [Section 2](STUDY_REPORT.md#L66) presents scores against pooled outcomes as donor consistency. The checks below change what can be concluded. I found no new leakage or budget breach. The locks, scores and practical caution against relying on this workflow alone stand. I recommend that Dom authorize a narrower account of the results and disclosure of the missing comparisons.

### Major

1. **State matching survives a change of target identity.** I reproduced the +0.043070 gain in the canonical T-cell group (S2). In an additional check, shuffling the predicted gene labels while keeping their three states together yielded **+0.033764 on average**. The observed gain fell within the range commonly seen after shuffling (one-sided permutation p = 0.206). A state-specific average that ignores target identity also gives +0.105967. The data support state-associated concordance in S2. They do not establish that the model learned how each knockdown changes with state. Both [Source and Mean Global](scripts/modal_step3_eval_infer.py#L204-L245) vary with the input, along with guide draws and seeds. Attribution to Source alone is unsupported.
2. **List length poorly distinguishes active from inert targets.** All 26 scored S4 targets had low but positive maximum control expression. Eight of 78 pairs were active. The [CellGemma technical report, §§M.2 and M.3](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf) defines the generated signs relative to a supplied reference. Here both arms used the Jurkat global prior. Stage 1 ranks are prespecified proxies for recovery. Interpreting each entry as a change from untreated cells or a statistical call at 10% false discovery rate goes beyond that test. The activity result concerns list length, with substantial truncation. The six negative interferon scores are a reproducible mismatch with observed directions. They cannot identify a training cause or establish that the model confused stimulation and knockdown.
3. **The comparator and donor claims exceed the tests performed.** [Protocol §5](protocol.md#L71-L77) specifies unsigned STRING, STRING signed by coexpression in controls, and donor-specific outcomes. [B1](scripts/lock_phase3_baselines.py#L63-L68) instead assumes every partner decreases. Its sign assumption can change the winner. [The donor calculation](scripts/analyze_phase4_eval.py#L558-L566) scores each donor's two prompts against the same pooled observations. There is no donor-matched outcome analysis in this release. Restrict claims to the locked negative lookup and sensitivity to the input donor. Explicitly identify the missing protocol analyses.

## Independent audit record

### Locks, blinding and D005

The commit ancestry and UTC times are consistent with the required order. I recomputed the canonical panel digest and SHA-256 of the three local JSON archives. All agree with the corresponding locks, the unblinding record where applicable, and final summary.

| First committed evidence | UTC | Recomputed SHA-256 |
| --- | --- | --- |
| [Final panel](results/study1_prereveal_panel_lock.json) · `42edcd1` | Dec 30 23:49:48 | `dba38ac5a8525f7c6570bad64981be53ebd805bcd5aba8436fcadf9e09a50a42` |
| [B1, B2, B4 and scoring plan](results/phase3_baselines_lock.json) · `d61226c` | Dec 31 00:33:38 | `40ff19ea968dc49b978e9e758a63aef9a912fd74cc490766bad8cbb92a002f97` |
| [Predictions](results/phase3_eval_predictions_lock.json) · `6b00213` | Dec 31 02:53:33 | `48a39c017bbd041af68408de6fe1845c47c06f03a4fcdb41355829d41461bd04` |
| [Unblinding and scores](results/phase4_unblinding_audit.json) · `a191659` | Dec 31 03:07:53 | `5d52f6698e7d1541a5d66433d58b4b604925b0e4d41af654134a0902a7eef4d4` |

- The Phase 4A audit file dates to 02:54:48 UTC, after the prediction commit. The [extractor](scripts/modal_step4_unblind_extract.py#L143-L162) rehashed predictions and checked count and panel before opening the outcome file. It **copied** the expected baseline hash into the audit. D006 overstates the on-volume check. The [local evaluator](scripts/analyze_phase4_eval.py#L387-L393) and this review independently rehashed the actual baseline file. Git documents the sequence of evidence, without establishing every historical remote read.
- The graph, catalog, reference profile, development outcomes, Jurkat lookup and Phase 3 script hashes match. Development outcomes carry the earlier `c59dac3d…` panel ID. Their 20 requested targets match the final development set exactly. Across 320 original, 60 diagnostic and 480 rescue records, **0 of 41** prior targets appear among the 220 evaluation genes (52/84/56/28 by stratum).
- Verified `google/cellgemma-e4b` pin `6212145e0131d3744171739ea5232afc6aaa7c76`, two arms, three states, 8 draws, temperature 0.7 and 2,048-token cap in the run record. Every one of 1,320 groups has ranks 0–7 and **2/2/2/2** draws matching the selected donor and guide IDs. I reproduced all 10,560 unique task seeds and found 10,560 distinct prompt hashes. All 83 chunks share manifest `c541caaa…`. They sum to 11,287,752 tokens in 8,337.21 generation seconds (1,353.9/s), plus 84.82 s loading, or 2.34 h combined. Source presence uses logged prompt fields. The local files lack the full token sequences, remote package versions and individual control matrix needed to recreate prompt and manifest hashes from scratch.
- [D005](DECISIONS.md#L67) records Dom's acceptance of the earlier discarded whole-column read. The detailed layers were development-only. I found no evidence that held-out summaries informed selection or inference. The historical exception remains. In `9258b17`, [the extractor](scripts/modal_step2_dev_calib.py#L227-L243) selects development indices before all five summary columns and three layers, including sliced categorical codes, and counts selected evaluation rows. The Gate 1 test passed with `--runxfail` before removal of its marker. It now requires exactly the permitted rows for every field. The original review is preserved at `ea02584:REVIEW.md`.
- D005 froze the two signed scores, missing-side rule, measured counts and prompt diagnostics. Comparing `6b00213` to `a191659`, scoring changes remove duplicate work and unused correlations. The other analysis changes concern figures. I found no change to the reported estimands, thresholds or test tails after reveal.

### Endpoint 1 · Downstream recovery

I checked 639/660 rows (213 Rest, 214 Stim8hr, 212 Stim48hr), covering 214 genes. HTN3, LSG1, NCOR2, PAG1, RNPS1 and ZNF541 lack all outcomes. SF1 has only 8 h and MX2 lacks 48 h. No backfill. All 639 pairs have 10,282 finite z and log-fold-change entries each. Phase 4A reports zero replacements in these layers. Counting distinct significant genes after removing the target gives 182 active (≥20) and 316 inert (≤2) pairs. Ten counts differ from the supplied downstream field by one, with no threshold crossings. The four technical criteria select 481 pairs for sensitivity only.

For each signed list I used zero-based rank within direction and weight ±1/log₂(rank + 2), averaged over eight draws with zeros for omissions. I excluded the target and unmeasured genes before ranking by absolute consensus, breaking ties by symbol. Pooled scores average observed z multiplied by predicted sign over up to 100 genes. The contrast uses up to 50 per sign, subtracting the mean for decreases from the mean for increases. A missing side contributes zero only in the imputed column. I counted a pair as complete when it had at least one prediction in each direction.

| Method | Pairs | Pooled z | Contrast, imputed | Both sides | Contrast, both | Active pooled z | Active contrast, imputed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw Flex | 639 | −0.002412 | −0.017163 | 425/639 | −0.018116 | +0.042508 | +0.015679 |
| Rescue | 639 | +0.049244 | +0.108208 | 639/639 | +0.108208 | +0.217635 | +0.426977 |
| B1 all-negative STRING | 639 | −0.047454 | −0.047454 | 0/639 | — | −0.223955 | −0.223955 |
| B4 state-specific dev mean | 639 | +0.199924 | +0.406815 | 639/639 | +0.406815 | +0.504320 | +0.964826 |
| Raw on B2 pairs | 145 | +0.017218 | −0.014564 | 104/145 | −0.034974 | +0.063891 | +0.058567 |
| Rescue on B2 pairs | 145 | +0.060369 | +0.109295 | 145/145 | +0.109295 | +0.191691 | +0.348863 |
| B2 Jurkat | 145 | +0.276143 | +0.606572 | 144/145 | +0.608119 | +0.601040 | +1.308018 |

Active columns use 182 pairs or 57 on B2 coverage. Raw active complete-side contrast is +0.020350 (122/182). All 1,278 [CSV](results/phase4_per_pair_scores.csv) rows reproduce, including top-50, directional accuracy, enrichment, Spearman, significant-gene precision, coverage and counts to export precision. I matched all 17 subset summaries for each arm, B1 and B4, the three paired S1 summaries, 56 paired-test blocks and both B2 tests. I reproduced the [reported strata, QC scores and bootstrap bounds](STUDY_REPORT.md#L51-L66). For instance, rescue vs raw on QC pairs is +0.060225 vs −0.005939.

**Paired inference.** I averaged differences within gene before two-sided Wilcoxon tests and resampled sorted genes 2,000 times with seed 20261231. This weights genes equally. The table above weights pairs equally. Reported p-values are nominal.

| Rescue minus comparator | Genes | Mean difference | 95% bootstrap interval | p |
| --- | ---: | ---: | ---: | ---: |
| Raw, all | 214 | +0.05114 | +0.01274 to +0.09027 | 0.02242 |
| Raw, active | 86 | +0.18109 | +0.08620 to +0.28287 | 0.000204 |
| B1, active | 86 | +0.40172 | +0.20480 to +0.61494 | 0.0000793 |
| B2, paired S1 | 49 | −0.21305 | −0.38563 to −0.07601 | 0.00202 |
| B2, active S1 | 25 | −0.31072 | −0.61610 to −0.03309 | 0.05875 |
| B4, all | 214 | −0.15032 | −0.20300 to −0.09976 | 4.03 × 10⁻⁸ |
| B4, active | 86 | −0.23106 | −0.35513 to −0.10560 | 0.001124 |

**What the baselines establish**

- **B1** exactly reproduces from 3,606 direct graph entries, with no additional second-hop partners and only 1–20 scored genes per pair. Rescue beats this specific rule on active pairs. Across all genes p = 0.177. As a post hoc sign sensitivity, reversing every B1 sign gives +0.223955 on active pairs versus rescue +0.217635 (p = 0.465). Comparing mean absolute z at each B1 list length gives 1.374 for B1 vs 1.435 for rescue (p = 0.053). Neither diagnostic substitutes for the planned coexpression baseline. A general claim of beating graph information remains open.
- **B2** matches the [locally estimated top-300 Jurkat t-statistics](scripts/modal_step2_dev_calib.py#L320-L347). OGT lacks a vector. LSG1 and RNPS1 lack outcomes, explaining 51 locked versus 49 paired genes. B2 wins on 37/49. Its active sign accuracy is **59.39%**. The report's 54.9% in that column covers all 145 paired rows. The active-only advantage is descriptive at p = 0.05875.
- **B4** matches the average of **19** disjoint dev genes per state (KMT2D absent, 57 rows). It uses three vectors. The single pooled vector also wins descriptively in a sensitivity check (+0.20734 all, +0.48338 active). These results establish shared predictive signal without identifying a shared biological cause. S2b p = 0.833 with a difference interval of −0.192 to +0.152 leaves equivalence unresolved. The claim of decisive superiority everywhere else also misses S4 (additional paired check p = 0.173).
- **Universe.** [The evaluator](scripts/analyze_phase4_eval.py#L409-L421) uses all 10,282 measured symbols. Protocol §5's vocabulary intersection contains 10,252 before cis removal. Enforcing it changes 15 B2 pooled rows and the paired B2 mean to +0.276118 (p = 0.00195), with imputed contrast +0.605678. Other pooled top-100 means are unchanged. Full-universe correlations shift slightly. The rankings stand.
- **Donors.** In CE0006864, CE0008162, CE0008678, CE0010866 order I recovered +0.028900, +0.046179, +0.045655, +0.049182 against pooled outcomes. These are four input sensitivity means. The protocol's by-donor H5MU comparison and exploratory Stage 2 decoder analysis are absent.

### Endpoint 2 · State matching

I rescored each complete target against all nine predicted/observed combinations. Rows are predicted state and columns observed state, each ordered Rest, 8 h, 48 h. The three triplets in each row below form one matrix of mean signed z.

| Arm and subset | Rest predictions | 8 h predictions | 48 h predictions |
| --- | --- | --- | --- |
| Raw · all | .0008, −.0358, −.0218 | .0117, −.0196, .0062 | .0099, −.0242, .0112 |
| Raw · active | .0206, −.0459, −.0085 | .0547, .0141, .0368 | .0558, .0069, .0496 |
| Raw · S2 | .0248, −.0472, −.0120 | .0133, −.0082, .0090 | .0313, −.0268, .0307 |
| Rescue · all | .0027, −.0063, .0217 | .0514, .0535, .1075 | .0329, .0408, .0921 |
| Rescue · active | .0435, .0388, .0853 | .1017, .1847, .2732 | .0759, .1753, .2486 |
| Rescue · S2 | −.0025, −.0221, .0795 | .0457, .1271, .2316 | .0070, .0675, .2092 |

For each gene I subtracted the average of six swaps (B3) from the average of three matches. I verified all 12 matrices across the two metrics, the one-sided signed-rank tests and every single-gene omission.

| Complete subset | Genes | Raw gain (p) | Rescue matched / swapped | Rescue gain (p) | Rescue positive | Rescue leave-one-out range | Rescue contrast gain (p) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 212 | .00648 (.268) | .04943 / .04134 | .00809 (.379) | 52.4% | .00350–.00970 | .01096 (.525) |
| Active in any state | 85 | .01151 (.320) | .15893 / .12503 | .03391 (.0340) | 64.7% | .02269–.03825 | .07133 (.0371) |
| S2 canonical | 82 | .02118 (.101) | .11126 / .06819 | .04307 (.00279) | 67.1% | .03155–.04769 | .07368 (.0140) |

Omitting VAV1 minimizes the rescue pooled gain in all three subsets. S2's largest leave-one-out p is .00427. For genes active in any state, the largest is .04766 and the full two-sided p is .0680. Raw S2 also has positive contrast gain (+.06941, p = .00796). The S2 pooled score supports a modest average matching effect. Evidence of three-way separation is weak. On average the 8 h prompt scores highest against **each** S2 observation state. At 8 h and 48 h, the respective stimulation-gain correlations are −.06959 and −.00287, AUROCs .42828 and .51352, using log-count changes on 213 and 212 paired genes.

**Additional specificity check.** For each S2 gene I scored all 82 rescue prediction sets against its observations, excluding both the predicted and observed targets and refilling to 100. I kept each predicted three-state set intact and permuted its gene label 50,000 times, seed 20261231. The null mean gain was +.03376 (central 95% .01180 to .05614). The upper-tail fraction with a plus-one correction was .2058. Shuffling within S2a and S2b separately gave .2362. This exploratory check asks whether knowing the target adds specificity beyond shared state patterns. It leaves the prespecified S2 p = .00279 intact. B4's gains on all, active-any and S2 were +.06140, +.14748 and +.10597.

### Endpoint 3 · Activity and low-expression controls

I counted distinct measured non-target genes per draw, averaged eight draws and compared active to inert targets with half credit for ties (AUROC). Correlations use the observed significant non-target counts. The reported AUROCs, rank correlations, measured counts and Figure 3 bar values reproduce.

| State | Active / inert | AUROC raw / rescue | Rescue ρ | Rescue S2 / S4 count | S2 vs S4 AUROC | S4 count on inert pairs only |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rest | 53 / 117 | .5143 / .5180 | .0258 | 592.38 / 528.26 | .6424 | 520.48 (21) |
| 8 h | 67 / 95 | .5619 / .4816 | −.0438 | 567.41 / 516.46 | .6093 | 542.46 (15) |
| 48 h | 62 / 104 | .5185 / .5686 | .1430 | 648.14 / 565.37 | .7026 | 549.88 (20) |

- **Source presence** in rescue was 139/1,248 S1, 475/2,016 S2, 118/1,344 S3 and **0/672 S4**. Both arms have zero S4 appearances, including **0/624** on the 26 scored targets per arm. Actual maximum control expression for those 26 ranged from 0.000008 to 0.009592 log1p. The locked S4 definition is low expression plus top-list absence. Of 78 S4 pairs, 56 were inert, 14 intermediate and 8 active by the same rule as the rest of the panel.
- **False alarms.** Of the 528.26, 516.46 and 565.37 measured genes emitted per S4 draw, means of 527.43, 514.90 and 565.11 were outside the respective observed significant sets. Nonsignificance cannot prove absence of an effect. The inert-only column independently supports weak abstention. On scored prompts S4 and S2 one-hop neighbor recalls were 4.78% and 10.57%.
- **Limits.** [Report line 94](STUDY_REPORT.md#L94) calls 730–786 entries tokens. Those are deduplicated gene counts. Mean S4 output tokens were 1,627, 1,504 and 1,607. Across all prompts 4,385/5,280 rescue and 897/5,280 raw stopped for length. S3-only rescue AUROCs of .667, .553 and .255 use just 2, 2 and 3 active targets.

### Case studies and figure audit

I verified the [case table](STUDY_REPORT.md#L100-L111) against individual signed lists, observed z and B4. The displayed counts, pooled scores, sign accuracies and individual transcript examples reproduce to table precision. The panel labels agree. These are selected examples.

| Rescue example | Observed significant genes | Pooled z | Sign accuracy | B4 z |
| --- | ---: | ---: | ---: | ---: |
| BCL10 8 h | 3,455 | +3.459 | 92% | +2.972 |
| MALT1 48 h | 1,411 | +2.128 | 85% | +1.456 |
| PTPRC 8 h | 2,254 | +2.491 | 80% | +3.550 |
| VAV1 48 h | 3,574 | +1.545 | 70% | +2.820 |
| IRF4 48 h | 498 | +1.110 | 71% | +1.099 |
| IRF2 Rest | 86 | +1.548 | 73% | +0.381 |
| STAT2 Rest / 8 h / 48 h | 42 / 32 / 20 | −1.976 / −2.317 / −1.539 | 26 / 11 / 20% | +0.557 / +0.265 / +0.009 |
| IFNAR2 Rest / 8 h / 48 h | 24 / 20 / 16 | −1.209 / −1.065 / −0.938 | 23 / 26 / 32% | +0.851 / +0.286 / +0.201 |

BCL10 and MALT1 beat B4 in the highlighted states. IRF4's edge was +0.011 and that pair failed the on-target significance check. VAV1 had the largest matched-state gain (+0.9766). All six STAT2/IFNAR2 pairs passed QC and had negative pooled scores. IFI44L, MX1, IFI6 and XAF1 ranked in the top 100 with positive consensus for both targets in all states, opposite all 24 observed signs. Their observed z range was **−11.365 to −2.401**, wider than the guide's example range. Other signs vary. IRF2 scored **−0.255 and −0.075** after stimulation, so the favorable contrast is specific to rest. These findings support a repeated directional error in this readout. The cause remains unknown.

### Minor and reporting corrections

- **Effect sizes and denominators.** Zero-down counts were 4,038 and 385 of 5,280 per arm (10.49-fold). Target decrease recall was 151 and 726 of 5,112 scored prompts (4.81-fold). The **5.12-fold** ratio in [Finding 1](STUDY_REPORT.md#L14-L16) applies to active mean signed z. Directional accuracy gained **3.94 percentage points**. B2 and B4 ratios also compare signed means. Absolute differences are easier to interpret near zero.
- **Intervention.** Native values and relative ranks were retained before truncation. The full reference added 326 positive entries (91 RPL/RPS-prefixed) and displaced 178.92 Source and 175.54 Mean Global entries on average. Target appearances fell from 859 to 732. The 100 prefix matches refer to the [1,268 Parse-minus-Flex candidates](scripts/modal_step1b_qc_and_rescue_ref.py#L149-L150). This comparison cannot isolate ribosomal effects. [Zhu et al.](https://web.stanford.edu/group/pritchardlab/publications/pdfs/ZhuDann26.pdf) identify the human v1.1.0 probe set. [10x](https://www.10xgenomics.com/support/flex-gene-expression/documentation/steps/probe-sets/chromium-frp-human-transcriptome-probe-set-1-1) distinguishes physical probes from the 18,129 genes retained after filtering. Describe absence from the processed input.
- **Exposure.** The [GEO release](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE314342) and [Cell publication](https://pubmed.ncbi.nlm.nih.gov/42664972/) postdate [Gemma 4's January 2025 cutoff](https://gemma.ai/models/gemma-4/model-card/). This atlas is absent from the ten listed perturbation training datasets. The [CellGemma report, pp. 31–32 and 48](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf#page=32) describes target holdouts across screens. The two checked rosters alone cannot certify which targets the model saw during training. Use “in Jurkat roster” and “outside Jurkat/K562 rosters” for S1 and S2b. Qualify zero-shot as frozen weights on held-out targets after disjoint dev prompt calibration. [RPE-1](https://www.atcc.org/atcc/productsheetpdf/generatehtmlpdf/crl-4000) is immortalized normal epithelium.
- **Figures.** Figure 1's 220 is the locked count. Its all-pair scores use 214 genes, and its S1 bars use 148 pairs versus 145 for the B2 diamond. Figure 2's numbers reproduce with different color scales. Of 212 complete genes, 65 were inert throughout and only 79 were inert throughout or S4. “Mostly inert/unexpressed” overstates this. Figure 3 needs the small S3 denominators above. The top-50 contrast, directional NES and replicate consistency summaries are absent from the published tables.

### Budget and verification

[The Phase 3 runner](scripts/modal_step3_eval_infer.py#L364-L421) accounts for preparation and the greater of recorded chunk costs and supplied prior billing. It reserves 90 seconds to load, 2.2 seconds per next prompt and 180 seconds for shutdown. Zero retries and a 15,000-second fresh-call timeout at $2.6244/h give a nominal **$10.935** ceiling against $11.50. Resume accounting depends on the prior bill supplied. One load was logged. I found no evidence of a paid restart.

I summed every [archived app and resource](results/study1_final_modal_billing.json) in decimal arithmetic. The original eight apps match **$1.56821971 / $2.50**. Phase 3 adds **$6.30039840 / $11.50** and Phase 4A **$0.00387692**. CPU $1.35413792 + L40S $5.60288070 + memory $0.90782153 + egress $0.00765488 = **$7.87249503 / $15.00**, leaving **$7.12750497**. The $6.1397 Phase 3 timing estimate excludes overhead. The local aggregate establishes these sums for ten apps. Invoice completeness and live app status cannot be verified from it.

`uv run --frozen pytest -v` — **25 passed**, zero skips or expected failures. [Reviewer tests](tests/test_independent_review.py) now check exact development reads, final billing, archive hashes, draw balance, all model pair scores, rescue activity and the S2 specificity check. No Modal calls, paid compute, study implementation or result edits, or push. This completes the single Gate 2 pass.
