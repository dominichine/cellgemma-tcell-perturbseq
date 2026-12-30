# DECISIONS.md — Append-Only Scientific Decision Log (Study 1)

Record every scientific, panel, prompting, and budget decision here before unblinding. Never silently overwrite earlier entries.

---

## D001 — Study 1 Scope, Strictly Post-Cutoff Dataset, & Sub-\$15 Budget (2026-12-29)
- **Decision**: Evaluate `google/cellgemma-e4b` (pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`) zero-shot on **Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al.** (*Cell* 2026 / `GSE314342` / `s3://genome-scale-tcell-perturb-seq/marson2025_data/`), covering all **3 primary human CD4⁺ T-cell activation states (`Rest`, `Stim8hr`, `Stim48hr`)** across all **4 healthy donors (`D1`–`D4`)**.
- **Repository & Modal setup**: Clean sibling repository `/Users/dom/Projects/cellgemma-tcell-perturbseq`; reuse cached `google/cellgemma-e4b` weights read-only from Modal Volume `bio-counterexamples-round2:/hf_model/cellgemma-e4b-6212145e` alongside a dedicated data volume `cellgemma-tcell-study1` in Modal environment `research`.
- **Budget authorization**: Total all-resource Study 1 cap **\$15.00** (Phase 1–2 cap **\$2.50** authorized upfront; Phase 3–4 evaluation spend requires explicit investigator approval after Phase 2 calibration & Gate 1 Codex review).
- **Rationale**: Released Dec 2025 / Aug 2026 (strictly post Gemma 4's Jan 2025 cutoff and absent from all 10 CellGemma perturbation SFT datasets), completely eliminating the retrospective training-exposure limitation of Parse 10M PBMC while testing large first-order gene-knockdown shifts and resting-vs.-activated state switching in primary human CD4⁺ T cells.

## D002 — Stage-1 Primary Endpoints, Cis-Target Exclusion, & 4-Stratum Pre-Reveal Panel (2026-12-29)
- **Decision**:
  1. Lead with **decoder-free Stage-1 ranked residual DEG metrics** (weighted signed rank concordance, Top-50/100 signed DESeq2 `zscore` contrast, directional GSEA/NES, cross-state diagonal switching, and activity/hallucination AUROC), keeping matched Stage-2 continuous MLP decoder fitting strictly as a secondary exploratory analysis (avoiding probe-assay mismatch and ~2× asymmetric Stage-2 shrinkage).
  2. Strictly **exclude the knocked-down cis target gene itself** from every downstream transcriptome recovery metric (report on-target `-TARGET` recall separately as a sanity check).
  3. Construct a **240-gene pre-reveal stratified panel** (`20` dev / `220` held-out eval) using ONLY pre-reveal metadata (`sgrna_library_metadata.suppl_table.csv`), NTC baseline expression (`GWCD4i.pseudobulk_merged.h5ad` NTC rows only), `kg_sentences.json`, pre-2025 T-cell immunology literature, and published Nadig/Replogle Jurkat & K562 target lists (`GSE264667`)—zero outcome peeking into `GWCD4i.DE_stats.h5ad` for the 220 eval genes:
     - **S1 (60: 8 dev / 52 eval)**: Jurkat-seen core & T-cell genes (enables direct head-to-head Nadig Jurkat lookup baseline).
     - **S2 (90: 6 dev / 84 eval)**: Pre-registered canonical primary T-cell / TCR / cytokine / polarization / chromatin regulators absent from Nadig Jurkat (sub-tagged `S2a_k562_seen` vs `S2b_never_perturbed_in_SFT`).
     - **S3 (60: 4 dev / 56 eval)**: Unbiased seeded random draw (`seed = 20261230`) of baseline-expressed unseen genes across expression terciles (prevents cherry-picking; audits false alarms on weak/inert genes).
     - **S4 (30: 2 dev / 28 eval)**: Unexpressed negative controls (bottom NTC expression tail across all 3 states, absent from top-1,000 `Source:`, yet rich STRING KG `>= 10` triples) to distinguish real `Source:` conditioning from blind STRING-KG regurgitation.
  4. Compare CellGemma against four pre-committed baselines: (B1) **STRING-KG 1-hop/2-hop lookup**, (B2) **Nadig Jurkat Perturb-seq lookup** (on S1), (B3) **state-swapped `Source:` control**, and (B4) **cross-gene generic mean response**.
- **Rationale**: Separates genuine zero-shot cellular-state reasoning from cancer-line memorization and STRING-KG echoing on an unambiguously out-of-sample primary human immune benchmark.

## D003 — Phase 1–2 Empirical Findings: 10x Flex Ribosomal Probe-Drop Collapse, Dev Calibration, & Phase 3 Design Options (2026-12-30)
- **Actual reconciled Modal spend (Phases 1 + 2 + 2C)**: **\$1.2149 / \$2.50** Phase 1–2 cap (**\$13.7851** remaining under \$15.00 Study 1 cap; zero active Modal apps; all 220 held-out eval genes remain **100% SEALED**).
- **Verified Phase 1 facts (`results/phase1_s3_ntc_audit.json`)**:
  - `11,018` NTC pseudobulk rows extracted via strict contiguous CSR slicing (`targeting_rows_read_count = 0`, `n_intervening_excluded_rows_fetched = 0`); every donor × state has `507–875` NTC guides with `>= 30` cells.
  - Confirmed `17,994` canonical genes in CellGemma KG, `12,563` targets present across all 3 states, exact `2,393` Nadig Jurkat targets and `9,866` Replogle K562 targets, and massive state shift (`Rest` vs. `Stim8hr` top-1,000 `Source:` overlap = `585/1,000`; `Rest` vs. `Stim48hr` = `672/1,000`).
  - Locked initial 240-gene pre-reveal panel (`results/study1_prereveal_panel_lock.json`, `panel_sha256 = 88257613adfcd72b...`): `20` dev / `220` eval across `S1` (60), `S2` (90: 59 `S2a_k562_seen`, 31 `S2b_never_perturbed_in_SFT`), `S3` (60), `S4` (30).
- **Critical scientific discovery #1 — 10x Flex Ribosomal Probe-Drop Collapse (`results/phase2c_causal_diag_summary.json`)**:
  - `GWCD4i` (10x Genomics GEM-X Flex v1 probe chemistry) contains **0 `RPL*`/`RPS*` ribosomal genes** across all `18,129` measured genes (`0 / 1,000` in `Source:`), whereas every 3' poly-A scRNA-seq screen in CellGemma's training corpus places `RPL*`/`RPS*` and `MT-*` at the top of `Source:`.
  - Controlled 60-prompt causal diagnostic (`MYC` + 4 active dev genes `ZC3H12A`, `SMAD4`, `STAT1`, `MAPK1`, zero eval genes touched, **\$0.14**):
    - In-distribution **K562 3'** (`Arm A`) & **Jurkat 3'** (`Arm B`): `0/10` zero-down collapses, balanced `~400 up / ~360 down`, **`2/2` `-MYC` at rank #0** — proves serving pipeline is 100% intact.
    - **Parse 3' primary human CD4⁺ Memory** (`Arms C/D`, contains `RPL*`/`RPS*`): **`0/10` zero-down collapses** (`~1,015` tokens; `STAT1` knockdown recovers `-IFI44L`, `-STAT1` at rank #2, `-XAF1`!), and improves active-4 dev accuracy vs. `GWCD4i Rest` to **`top100_z = +0.1234`** (`sign_acc = 54.0%`).
    - **GWCD4i 10x Flex primary CD4⁺** (`Arms E/F`, `0` `RPL*`/`RPS*`): collapses to short unipolar `+GENE` lists **`8/10` times in `Rest`** and **`7/10` times in `Stim8hr`** (`0/2` `-MYC`, `mean_tok = 280–432`).
- **Critical finding #2 — Dev-20 prompt calibration (`results/phase2_dev_calibration_summary.json`)**:
  - `jurkat_global__tok2048` outperformed `unconditioned` (`all top100_z = +0.0516` vs. `+0.0246`; active-7 `top100_z = +0.0495` vs. `-0.0363`; `Rest`/`Stim8hr` diagonal advantage `+0.0243` vs. `-0.0011`), and `tok2048` matched/beat `tok4096` at ~55% of the cost (**\$2.72** for `M = 6 × 3 states` on 220 eval genes!).
  - On raw 10x Flex inputs, both simple baselines beat CellGemma on dev-20 (`B1 STRING-KG = +0.1651`, `B2 Nadig Jurkat S1 = +0.2201`).
- **Critical finding #3 — Technical cell-count eligibility (`keep_min_cells`) for S1 essential genes**:
  - Because CRISPRi knockdown of essential genes reduces surviving cell counts, 5/8 S1 Jurkat-essential dev genes (`COPS6`, `CSTF3`, `OSBP`, `TIMM44`, `VPS18` Rest) plus `IL2RG` had insufficient surviving cells to appear in `GWCD4i.DE_stats.h5ad`. Filtering pre-reveal candidates on purely technical cell-count QC (`keep_min_cells == True` across all 3 states in `GWCD4i.pseudobulk_merged.h5ad` `obs` — zero expression/DE outcome!) before locking the final panel will ensure ~100% scorability in Phase 3.
- **Decision gate**: Hold Gate 1 Codex review & Phase 3 execution pending Dom's choice on (1) upgrading panel pre-reveal eligibility with `keep_min_cells`, and (2) running **both** raw 10x Flex (`Rest`/`Stim8hr`/`Stim48hr`, ~\$2.72) **and** a 3'-chemistry/ribosomal-rescued arm (~\$1.50–\$2.75) in Phase 3 to quantify the exact causal contribution of 10x Flex probe drop vs. cancer-to-primary-T-cell transfer.
