# Study 1 Protocol — Strictly Post-Cutoff Zero-Shot Evaluation of CellGemma in Primary Human CD4⁺ T Cells (`GSE314342`)

## 1. Scientific Question & Provenance Guarantee

**Central Question**: Given real, unperturbed primary human CD4⁺ T cells in **resting (`Rest`)**, **early TCR-stimulated (`Stim8hr`)**, and **sustained TCR-stimulated (`Stim48hr`)** states from a landmark 2026 dataset CellGemma has never seen, can `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`):
1. Predict downstream transcriptional remodeling of CRISPRi gene knockdowns beyond STRING-KG echoing, cancer-line (Jurkat) memorization, and generic stress signatures?
2. Adapt its predictions specifically to the primary T-cell activation state (`Rest` vs. `Stim8hr` vs. `Stim48hr`) when the `Gene knockdown:` block is held identical and only the `Source:` cell sentence changes?
3. Abstain from hallucinating large perturbation programs when knocking down weak/inert genes or unexpressed non-T-cell genes absent from `Source:`?

**Strict Post-Cutoff Out-of-Sample Status**:
- Target dataset: **Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al.** (*bioRxiv* Dec 2025; *Cell* Aug/Oct 2026), GEO `GSE314342` / SRA `SRP643211`, public anonymous S3 `s3://genome-scale-tcell-perturb-seq/marson2025_data/`.
- 22M primary human CD4⁺ T cells across 4 healthy donors (`D1` 29F, `D2` 22F, `D3` 23F, `D4` 34M), 10x Genomics GEM-X Flex v1 probe-based Perturb-seq on Ultima, genome-scale CRISPRi across `Rest`, `Stim8hr`, and `Stim48hr`.
- Released **after** Gemma 4's January 2025 pretraining cutoff and completely absent from all 10 of CellGemma's perturbation SFT datasets (zero primary human T-cell Perturb-seq screens appeared in CellGemma SFT).

---

## 2. Pre-Reveal Inputs vs. Sealed Evaluation Outcomes

| Artifact | Phase Opened | Contents Used | Blinding Rule |
| :--- | :---: | :--- | :--- |
| `sample_metadata.suppl_table.csv` | Phase 1 | Donor demographics, conditions (`Rest`/`Stim8hr`/`Stim48hr`) | Pure metadata |
| `sgrna_library_metadata.suppl_table.csv` | Phase 1 | Targeted gene roster, TSS distance, bidirectional-promoter & off-target flags | Pure library design (zero outcomes) |
| `GWCD4i.pseudobulk_merged.h5ad` (NTC rows ONLY) | Phase 1 | Strict contiguous CSR slice of `guide_type == "non-targeting"` rows ONLY (`n_vars = 18,129`) to construct donor-matched `Rest`/`Stim8hr`/`Stim48hr` `Source:` sentences | **Zero targeting-guide rows read** |
| External pre-2025 priors (`kg_sentences.json`, `decoders/jurkat/mean_delta_global.json`, Nadig/Replogle Jurkat & K562 gene rosters) | Phase 1 | STRING KG entries, Jurkat/K562 seen-gene stratification, Jurkat lookup baseline | Public pre-2025 training family |
| `GWCD4i.DE_stats.h5ad` (**20 dev genes ONLY**) | Phase 2 | DESeq2 `log_fc`, `zscore`, `adj_p_value` strictly for the 20 dev genes to calibrate Unconditioned ($\bar{\Delta}=0$) vs. `jurkat` Global Prior and `max_tokens` | **Explicitly excludes all 220 eval genes** |
| `GWCD4i.DE_stats.h5ad` (**220 eval genes**) & `GWCD4i.DE_stats.by_donors.h5mu` | **Phase 4 ONLY** | Unblinded strictly AFTER Phase 3 eval predictions + baselines are cryptographically locked (`manifest_sha256`) | **100% SEALED through Gate 1 & Phase 3** |

---

## 3. 240-Gene Stratified Panel (20 Dev / 220 Held-Out Eval)

All candidate genes must appear unambiguously in `sgrna_library_metadata.suppl_table.csv` (excluding `putative_bidirectional_promoter == True` where clean single-target guides exist), CellGemma's `kg_sentences.json` (`19,881` genes), and `GWCD4i.pseudobulk_merged.h5ad` `var_names` (`18,129` genes):

- **S1 · Jurkat-Seen Core & T-Cell Genes (`60`: `8` dev / `52` eval)**: Deterministic seeded sample of baseline-expressed CD4⁺ genes perturbed in Nadig Jurkat (`GSE264667`). Enables exact head-to-head comparison against a direct Jurkat Perturb-seq lookup.
- **S2 · Strictly Unseen Canonical T-Cell / TCR / Cytokine / Polarization / Epigenetic Regulators (`90`: `6` dev / `84` eval)**: Pre-registered list from pre-2025 human T-cell immunology absent from Nadig Jurkat (sub-tagged `S2a_k562_seen` vs. `S2b_never_perturbed_in_SFT`).
- **S3 · Unbiased Random Expressed Unseen Genes (`60`: `4` dev / `56` eval)**: Deterministic seeded draw (`seed = 20261230`) across baseline NTC expression terciles excluding all Nadig Jurkat & K562 perturbed genes. Eliminates cherry-picking and naturally mixes active and inert perturbations.
- **S4 · Unexpressed Negative Controls (`30`: `2` dev / `28` eval)**: Deterministic seeded draw of library-targeted genes in the bottom NTC expression tail across all 3 states (absent from top-1,000 `Source:`) that retain rich STRING KG entries (`>= 10` triples). Exposes blind STRING-KG hallucination vs. genuine `Source:` conditioning.

---

## 4. Prompting Regimes & Phase 2 Calibration

- **Exact official CRISPRi perturbation block**: `Gene knockdown: <kg_sentences[TARGET_GENE]>` (starts with uppercase HGNC symbol + STRING functional triples).
- **Phase 2 dev calibration (20 dev genes × 2 states [`Rest`, `Stim8hr`] × 4 donor-balanced NTC draws × 2 regimes = 320 prompts, ~\$0.50)**:
  - **Regime A (`unconditioned`, Table M.2 row 1, $\bar{\Delta} = 0$)**: Omits `Mean Global prediction:` completely so Jurkat leukemia shifts cannot contaminate primary CD4⁺ T-cell prompts.
  - **Regime B (`jurkat_global`, Table M.2 row 4)**: Supplies `Mean Global prediction:` from `decoders/jurkat/mean_delta_global.json`.
  - Evaluates `max_tokens = 2048` vs. `4096` truncation & Stage-1 deduplication rates, then freezes the single winning regime + `max_tokens` + `M` (`6` or `8` donor-balanced NTC draws per gene × state) before Phase 3.

### 4.1 10x Flex Probe-Drop Discovery & Paired Two-Arm Phase 3 Design (`D003`–`D004`)

- **Technical eligibility (`keep_min_cells` + `keep_total_counts`)**: Because CRISPRi knockdown of essential genes reduces surviving cell numbers in `GWCD4i`, pre-reveal eligibility filters candidate genes on purely technical surviving-cell-count QC (`keep_min_cells == True` and `keep_total_counts == True`, `>= 2` donors and `>= 100` cells across all 3 states in `GWCD4i.pseudobulk_merged.h5ad` `obs` — zero expression or DE outcomes accessed). Any gene historically inspected in earlier dev calibration (`old_dev20`) or causal diagnostics (`MYC`) is deterministically excluded from the locked 220-gene held-out `eval` split.
- **10x Flex probe-drop mechanism**: `GWCD4i` (10x GEM-X Flex v1) omits `1,268` CellGemma KG genes—including all `100` `RPL*`/`RPS*` ribosomal transcripts plus `EEF1A1`, `GAPDH`, `PTMA`, and `PABPC1`. Because CellGemma was trained exclusively on 3' poly-A scRNA-seq where ribosomal genes anchor the top of `Source:`, raw 10x Flex prompts trigger `82.5%` unipolar zero-down output collapse on dev-20 (vs. `0%` on 3' K562, Jurkat, and Parse CD4⁺ controls).
- **Unprobed-only ribosomal rescue (`flex_rescue_10x3p`)**: Appends **only** the `1,268` unprobed KG genes at scale-aligned 10x 3' poly-A reference levels (`merge_unprobed_rescue_profile`, quantile-matched on overlapping expressed genes) while preserving **100% of native `GWCD4i` `Rest`/`Stim8hr`/`Stim48hr` probed gene values and relative ranks**. On dev-20 (`38/40` pairs), `flex_rescue_10x3p` cut unipolar collapse `8.8×` (`82.5% → 9.4%`), raised `-TARGET` recall `9.2×` (`2.0% → 18.4%`), lifted active `top100_z` `6.7×` (`+0.087 → +0.588`), beat both `B1 STRING-KG` (`+0.040`) and `B2 Nadig Jurkat` (`+0.129`), and restored positive `Rest`/`Stim8hr` diagonal specificity (`-0.035 → +0.085`).
- **Paired Phase 3 evaluation arms**: Phase 3 evaluates every locked held-out gene (`220` genes × `3` states × `M = 8` exact `2,2,2,2` donor-balanced NTC draws, `jurkat_global`, `max_tokens = 2048`) under **both** `raw_flex` (native 10x Flex) and `flex_rescue_10x3p` (unprobed-only 10x-3' rescue), cleanly separating assay-chemistry probe-drop failure from true zero-shot biological transfer in primary human CD4⁺ T cells.

---

## 5. Primary Endpoints & Four Mandatory Baselines

Every downstream recovery metric operates on the intersection of `GWCD4i.DE_stats.h5ad` measured genes (`10,282`) and CellGemma's vocabulary, **strictly excluding the cis knocked-down target gene itself** (on-target `-TARGET` recall is logged separately as a sanity metric):

1. **Endpoint 1 — Downstream Transcriptional Recovery (`Rest`, `Stim8hr`, `Stim48hr`)**:
   - Aggregate deduplicated Stage-1 signed residual lists across `M` independent donor NTC draws (`T = 0.7`, SHA-256 unique seeds) via rank-weighted consensus score $s_g = \frac{1}{M}\sum_{m=1}^{M} \text{sign}_{m,g} / \log_2(r_{m,g} + 2)$ (plus replicate consistency $Z$-score, §M.4.1).
   - Score per-perturbation **Pooled Top-50 / Top-100 Mean Signed DESeq2 `zscore`** (`top100_mean_signed_z`), **Top-50 / Top-100 Signed Up-minus-Down Contrast** ($\bar{z}_{\text{pred+}} - \bar{z}_{\text{pred-}}$ — reporting **both** the complete-both-sides value `top100_up_minus_down_z_both_sides` + coverage fraction AND the 0-imputed value, per `D005`), **Top-100 Sign Accuracy**, **Weighted Signed Enrichment**, and **Full-Universe Spearman $\rho$** against observed DESeq2 `zscore`, stratified by `S1`, `S2a`, `S2b`, `S3`, `S4`.
   - Report per-prompt native-gene displacement (`n_unprobed_in_source_top1000`, `n_unprobed_in_mg_top1000`) and target presence (`target_in_source_top1000`) directly from locked Phase 3 records, interpreting `flex_rescue_10x3p` vs. `raw_flex` as the effect of the complete 10x-3' unprobed-reference intervention (`326` positive added genes).
2. **Endpoint 2 — Context Switching (`Rest` vs. `Stim8hr` vs. `Stim48hr`)**:
   - **Cross-state diagonal specificity**: Paired Wilcoxon test comparing matched-state concordance (`Pred[s]` vs `Obs[s]`) against state-swapped concordance (`Pred[s']` vs `Obs[s]`).
   - **Stimulation-gain ranking**: Spearman $\rho$ & AUROC predicting observed activation gain $\log(1 + N_{\text{DE,Stim}}) - \log(1 + N_{\text{DE,Rest}})$ from CellGemma's predicted response shift between `Stim` and `Rest`.
3. **Endpoint 3 — Activity Calibration & Non-Expression Hallucination Audit (S3 + S4)**:
   - Use **measured, non-target** predicted gene counts (`n_pred_in_universe` / `mean_measured_non_target_degs`) to compute AUROC separating truly active trans-regulators (`n_downstream >= 20`, 10% FDR) from inert (`n_downstream <= 2`) and unexpressed negative controls (`S4`), retaining raw output length (`mean_total_degs`) as a separate output-collapse diagnostic (`D005`), plus S4 vs. S2 STRING-neighbor emission rate comparison.
4. **Four Locked Baselines**:
   - **B1 (`string_kg_lookup`)**: Direct 1-hop/2-hop STRING partners from `kg_sentences.json` (unsigned + NTC-coexpression-signed).
   - **B2 (`jurkat_lookup`, on S1)**: Published Nadig/Replogle Jurkat CRISPRi DE vectors (`GSE264667`).
   - **B3 (`state_swapped_source`)**: CellGemma scored with mismatched state `Source:`.
   - **B4 (`generic_mean_response`)**: Dev-set cross-gene mean perturbation response.
5. **Post-lock technical QC sensitivity (no backfilling)**: Report full locked coverage AND technical-QC-verified subset (`ontarget_significant == True`, `neighboring_gene_KD == False`, `distal_offtarget_flag == False`, `n_cells_target >= 50`), plus donor-pair consistency from `GWCD4i.DE_stats.by_donors.h5mu`.
6. **Secondary Exploratory Analysis**: Fit lightweight matched probe-assay Stage-2 decoders ($\alpha = 1$ vs. $\alpha = 50$) on the 20 dev genes vs. off-the-shelf `decoders/jurkat/`.
