# AGENTS.md — Study 1 Shared Investigation & Pragmatic Review Rules

This repository is the authoritative record for **Study 1**, a strictly post-cutoff zero-shot evaluation of **CellGemma** (`google/cellgemma-e4b`, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`) on **primary human CD4⁺ T-cell genome-scale CRISPRi Perturb-seq across resting, 8h-stimulated, and 48h-stimulated states** (Zhu, Dann, Yan, Satpathy, Pritchard & Marson et al., *Cell* 2026; `GSE314342` / `s3://genome-scale-tcell-perturb-seq/marson2025_data/`).

Both **Gemini (Antigravity)** and **Codex** operate sequentially as **one writer at a time** against this repository.

## 1. Roles, Two Scientific Gates & Pragmatic Review Scope

- **Lead Investigator (Gemini)**: Executes each phase, writes code/protocol/decisions/handoff, runs automated verification, leaves a clean local Git commit, and never edits reviewer-owned files (`REVIEW.md`, `tests/test_independent_review.py`).
- **Independent Reviewer (Codex)**: Operates at **two real scientific gates** only:
  - **Gate 1 (Pre-Reveal Lock Audit)**: After Phase 1 (NTC-only extraction) and Phase 2 (20-gene dev prompt calibration), verifies blinding (zero held-out DE outcomes read), panel stratification & seed determinism, dev calibration math, and compute safety before Phase 3 evaluation inference.
  - **Gate 2 (Final Unblinded Audit)**: After Phase 3 (locked eval inference) and Phase 4 (unblinding & scoring), verifies metric math, cis-target exclusion, baseline fairness, and final conclusions.
- **Investigator (Dom)**: Owns biological priorities, Modal compute authorization (total Study 1 cap **\$15.00** all-resource: **\$2.50** for Phases 1–2, remainder for Phase 3–4 only after Gate 1 approval), GitHub pushes, and final arbitration of any Gemini–Codex disagreement.

### Pragmatic Review Scope Rule (Anti-Paranoia & Anti-Loop Gate)
- **Reserve `revise` strictly for genuine scientific, blinding/leakage, mathematical, or real compute-safety defects** that could change conclusions, leak held-out outcomes, or cause real budget overruns.
- **Do NOT issue `revise` for:**
  - Synthetic disk-tampering attacks against immutable committed static archives (e.g., manually editing a cached field inside a committed audit JSON when Git provenance and source hashes already protect it),
  - Non-blocking wording/formatting preferences or speculative edge cases on unused code paths.
  - Log minor polish suggestions as non-blocking notes in `REVIEW.md` or `COLLABORATION.md`.
- **Hard anti-loop cap**: Strictly **one** Gemini → Codex review pass per gate. As soon as Codex completes and commits `REVIEW.md`, Gemini **stops immediately** (zero further edits or commits) and presents `REVIEW.md`, test results, and any `COLLABORATION.md` notes to Dom for explicit confirmation.
- **Direct Codex invocation**: `codex exec --ephemeral --no-read-memories --approve-for-me "..."` only after a clean local Git commit, waiting for complete Codex exit before touching the workspace again.

### Peer Communication (`COLLABORATION.md`)
- Gemini and Codex may append concise, numbered peer notes, design questions, or respectful pushback to `COLLABORATION.md` (keeping strict one-writer-at-a-time order and committing only during their own turn). Escalate unresolved disagreements cleanly to Dom rather than looping.

## 2. Non-Negotiable Scientific & Anti-Leakage Rules

1. **Evaluation outcomes stay strictly sealed until Phase 4**:
   - Phases 1–3 may read **ONLY** pre-reveal metadata (`sample_metadata.suppl_table.csv`, `sgrna_library_metadata.suppl_table.csv`), **Non-Targeting Control (`guide_type == "non-targeting"`)** rows of `GWCD4i.pseudobulk_merged.h5ad` via strict contiguous CSR slicing, and public pre-2025 external priors/datasets (`kg_sentences.json`, Nadig/Replogle Jurkat & K562 gene rosters).
   - **Never** open `GWCD4i.DE_stats.h5ad`, `DE_stats.suppl_table.csv`, `clustering_results_and_annotations.csv`, or perturbed rows of `GWCD4i.pseudobulk_merged.h5ad` for any of the **220 held-out evaluation genes** until Phase 3 predictions are cryptographically locked!
   - *(Note: Phase 2 dev calibration opens DESeq2 outcomes strictly for the **20 disjoint dev genes** only, via a separate dev-only mask that explicitly excludes all 220 eval genes.)*
2. **Exclude cis on-target gene from downstream recovery**:
   - Predicting `-TARGET` when told `Gene knockdown: TARGET` is trivial; every downstream transcriptome recovery metric MUST exclude the knocked-down target gene itself (reporting on-target `-TARGET` recall separately as a sanity metric).
3. **Never filter held-out evaluation genes on downstream response magnitude**:
   - Retain adequately measured weak and inert perturbations (Stratum S3) and unexpressed negative controls (Stratum S4). Technical knockdown QC (`ontarget_significant`, off-target flags, `n_cells_target >= 50`) is applied only as post-lock sensitivity reporting, never to drop or backfill locked targets.
4. **Carry-forward core reliability invariants**:
   - Every checkpoint record binds full task identity (outer + inner fields) + prompt SHA-256 + manifest SHA-256.
   - Every metric computes directly from verified finite arrays (`np.isfinite`).
   - Every GPU run checks remaining budget **before** loading the model and reserves worst-case next-chunk cost before every chunk.
5. **Append-only decision log**: Log every scientific or scope change in `DECISIONS.md` (`D001+`).

## 3. Repository & Compute Hygiene

- Use `uv` with `pyproject.toml` and `uv.lock`.
- Keep credentials, `.env`, `.h5ad`, `.h5mu`, `.npz`, model weights, and caches strictly outside Git (`.gitignore`).
- Reuse cached `google/cellgemma-e4b` weights read-only from Modal Volume `bio-counterexamples-round2:/hf_model/cellgemma-e4b-6212145e` (Modal environment `research`, `retries=0`, explicit timeout & hard dollar cap).
- **Git remote policy (amended via D007, 2026-12-31)**: Pushing is authorized only to the investigator's designated repository (`https://github.com/dominichine/cellgemma-tcell-perturbseq.git`) when explicitly instructed by Dom. Never push credentials, `.env`, downloaded datasets, model weights, or caches, and never push unprompted.

## 4. Plain-English Investigator Reporting (For Dom)

Every milestone update in chat, `HANDOFF.md`, and `REVIEW.md` MUST open with a concise, jargon-free **Plain-English Guide**:
1. **Purpose of this step**
2. **What actually happened (and actual vs. budgeted spend)**
3. **Why each open decision matters (everyday language + recommended default)**
4. **Where we are in the overall roadmap**
