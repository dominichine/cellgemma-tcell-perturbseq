"""Cryptographically lock pre-unblinding baselines (B1, B2, B4) BEFORE opening eval DE outcomes.

Strictly pre-unblinding:
  - Uses ONLY locked panel manifest (`study1_prereveal_panel_lock.json`), pre-2025 STRING KG
    (`kg_sentences.json`), external pre-2025 Nadig Jurkat lookup (`jurkat_b2_lookup_s1.json`),
    and the 20 disjoint development genes (`dev20_de_outcomes.json`).
  - Zero held-out evaluation outcomes are read.
  - Note: Baseline B3 (`state_swapped_source`) is defined deterministically from the locked
    Phase 3 CellGemma predictions themselves (`phase3_eval_predictions_lock.json`).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from tcell_perturb.baselines import (
    build_generic_mean_baseline,
    build_string_kg_baseline_scores,
)

DEFAULT_KG_PATH = Path("/Users/dom/Projects/biological-counterexamples/data/reference_docs/hf_kg_sentences_resolved.json")
EXPECTED_KG_SHA256 = "789851c4a58e60f2affce93b10bcafddb6b30000aeba1f62714a02afd1e697d3"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def lock_phase3_baselines(
    *,
    panel_path: Path = Path("results/study1_prereveal_panel_lock.json"),
    dev20_outcomes_path: Path = Path("data/processed/dev20_de_outcomes.json"),
    jurkat_b2_path: Path = Path("data/processed/jurkat_b2_lookup_s1.json"),
    kg_path: Path = DEFAULT_KG_PATH,
    vectors_output_path: Path = Path("data/processed/phase3_locked_baselines.json"),
    audit_output_path: Path = Path("results/phase3_baselines_lock.json"),
) -> dict[str, Any]:
    panel = json.loads(panel_path.read_text(encoding="utf-8"))
    dev_out = json.loads(dev20_outcomes_path.read_text(encoding="utf-8"))
    jurkat_b2 = json.loads(jurkat_b2_path.read_text(encoding="utf-8"))
    kg_sha = _sha256_file(kg_path)
    if kg_sha != EXPECTED_KG_SHA256:
        raise ValueError(f"kg_sentences.json SHA mismatch: {kg_sha} != {EXPECTED_KG_SHA256}")
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))

    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    eval_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "eval")
    s1_eval_genes = sorted(
        r["gene"] for r in panel["records"] if r["split"] == "eval" and r["stratum"] == "S1_jurkat_seen"
    )
    assert set(dev_genes).isdisjoint(eval_genes)
    assert set(dev_out["dev_genes_requested"]) == set(dev_genes)
    for row in dev_out["dev_outcomes"].values():
        assert row["target_gene"] in dev_genes and row["target_gene"] not in eval_genes

    # B1: STRING-KG lookup (uniform negative disruption sign, exact match to Phase 2D calibration)
    b1_by_gene: dict[str, dict[str, float]] = {}
    for g in eval_genes:
        scores = build_string_kg_baseline_scores(g, kg_sentences, sign_map=None)
        b1_by_gene[g] = {k: round(float(v), 6) for k, v in scores.items()}

    # B2: External Nadig Jurkat lookup on S1 eval genes (explicitly log missing coverage e.g. OGT)
    b2_by_gene: dict[str, dict[str, float]] = {}
    b2_missing_s1: list[str] = []
    for g in s1_eval_genes:
        if g in jurkat_b2:
            b2_by_gene[g] = {k.upper(): round(float(v), 6) for k, v in jurkat_b2[g]["top300_tstat"].items()}
        else:
            b2_missing_s1.append(g)

    # B4: Generic cross-gene mean perturbation response strictly from the 20 disjoint dev genes
    de_genes: list[str] = list(dev_out["de_measured_genes"])
    states = ["Rest", "Stim8hr", "Stim48hr"]
    b4_by_state: dict[str, dict[str, float]] = {}
    all_dev_zmaps: list[dict[str, float]] = []
    for st in states:
        zmaps_st = [
            {de_genes[i]: float(z) for i, z in enumerate(row["zscore_vec"])}
            for row in dev_out["dev_outcomes"].values()
            if row["culture_condition"] == st
        ]
        all_dev_zmaps.extend(zmaps_st)
        raw_mean = build_generic_mean_baseline(zmaps_st, measured_genes=de_genes)
        b4_by_state[st] = {k: round(float(v), 6) for k, v in raw_mean.items()}
    raw_pooled = build_generic_mean_baseline(all_dev_zmaps, measured_genes=de_genes)
    b4_pooled = {k: round(float(v), 6) for k, v in raw_pooled.items()}

    vectors_payload = {
        "phase": "Study 1 Phase 3 Pre-Unblinding Locked Baselines (B1, B2, B4)",
        "blinding_status": "EVAL_220_OUTCOMES_UNOPENED_BASELINES_LOCKED",
        "panel_sha256": panel["panel_sha256"],
        "eval_genes_count": len(eval_genes),
        "B1_string_kg_negative": b1_by_gene,
        "B2_nadig_jurkat_s1": b2_by_gene,
        "B2_missing_s1_eval_genes": b2_missing_s1,
        "B4_dev20_generic_mean_by_state": b4_by_state,
        "B4_dev20_generic_mean_pooled": b4_pooled,
    }
    vectors_output_path.parent.mkdir(parents=True, exist_ok=True)
    vectors_output_path.write_text(json.dumps(vectors_payload) + "\n", encoding="utf-8")
    vec_sha = _sha256_file(vectors_output_path)

    audit = {
        "phase": "Study 1 Phase 3 Pre-Unblinding Baseline Lock",
        "blinding_status": "EVAL_220_OUTCOMES_UNOPENED_BASELINES_LOCKED",
        "panel_sha256": panel["panel_sha256"],
        "input_hashes": {
            "kg_sentences_sha256": kg_sha,
            "dev20_de_outcomes_sha256": _sha256_file(dev20_outcomes_path),
            "jurkat_b2_lookup_sha256": _sha256_file(jurkat_b2_path),
        },
        "eval_genes_count": len(eval_genes),
        "b1_string_kg_covered_eval_genes": sum(1 for v in b1_by_gene.values() if len(v) > 0),
        "b2_nadig_jurkat_covered_s1_eval_genes": len(b2_by_gene),
        "b2_nadig_jurkat_total_s1_eval_genes": len(s1_eval_genes),
        "b2_nadig_jurkat_missing_s1_eval_genes": b2_missing_s1,
        "b3_state_swapped_definition": "Defined deterministically from locked Phase 3 predictions (Pred[s'] vs Obs[s])",
        "b4_dev20_states_locked": states,
        "b4_dev20_n_rows_used": len(all_dev_zmaps),
        "locked_baselines_file": str(vectors_output_path),
        "locked_baselines_sha256": vec_sha,
    }
    audit_output_path.parent.mkdir(parents=True, exist_ok=True)
    audit_output_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return audit


if __name__ == "__main__":
    a = lock_phase3_baselines()
    print("=== PHASE 3 PRE-UNBLINDING BASELINES LOCKED ===")
    print(json.dumps(a, indent=2))
