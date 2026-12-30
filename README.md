# Study 1 — Strictly Post-Cutoff Zero-Shot Evaluation of CellGemma in Primary Human CD4⁺ T Cells (`GSE314342`)

Tests whether **CellGemma** (`google/cellgemma-e4b`, pinned SHA `6212145e0131d3744171739ea5232afc6aaa7c76`) generalizes zero-shot from immortalized cancer cell lines to **22 million primary human CD4⁺ T cells** across **resting (`Rest`)**, **8h TCR-stimulated (`Stim8hr`)**, and **48h TCR-stimulated (`Stim48hr`)** states in the landmark 2026 Marson / Pritchard / Satpathy *Cell* Perturb-seq atlas (`GSE314342`).

> **Blinding Status (Gate 1 Ready — 220 Held-Out Evaluation Genes SEALED)**: Phases 1–2D calibration complete (`$1.57 / $2.50` cap; `panel_sha256 = dba38ac5a8525f7c...`; `0/41` overlap with historically exposed dev genes). All 220 held-out evaluation perturbation outcomes in `GWCD4i.DE_stats.h5ad` remain strictly sealed until Gate 1 independent review completes and Phase 3 predictions + baselines are cryptographically locked.

## Quick Local Reproduction (Zero Paid Compute)

```bash
uv sync --frozen && uv run pytest -v
```

## Repository Map

| Path | Purpose |
| :--- | :--- |
| [AGENTS.md](AGENTS.md) | Shared Gemini + Codex operational, blinding, pragmatic review scope, and plain-English reporting rules. |
| [COLLABORATION.md](COLLABORATION.md) | Structured peer notes and design discussion between Gemini and Codex. |
| [protocol.md](protocol.md) | Pre-registered Study 1 scientific protocol, 4-stratum 240-gene panel, prompting regimes, baselines, and endpoints. |
| [DECISIONS.md](DECISIONS.md) | Append-only decision log (`D001`+). |
| [configs/study1_config.json](configs/study1_config.json) | Machine-readable Study 1 configuration, strata targets, seeds, and Modal caps. |
| [src/tcell_perturb/](src/tcell_perturb/) | Core Python package (`cellgemma_serving.py`, `panel_builder.py`, `scoring.py`, `baselines.py`). |
| [scripts/](scripts/) | Modal Phase 1–3 runners & local Phase 2/4 deterministic analysis scripts. |
| [tests/](tests/) | Automated unit, blinding, synthetic-control, and budget-guard `pytest` suite. |
| [results/](results/) | Compact reproducible JSON audit manifests, panel locks, calibration reports, and final metrics. |
