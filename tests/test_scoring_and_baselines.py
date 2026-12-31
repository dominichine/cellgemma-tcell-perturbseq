"""Synthetic positive/negative control tests for Stage-1 scoring, cis exclusion, state switching, and baselines."""

from __future__ import annotations

import math

import pytest

from tcell_perturb.baselines import (
    build_generic_mean_baseline,
    build_string_kg_baseline_scores,
    parse_string_kg_neighbors,
)
from tcell_perturb.cellgemma_serving import ParsedResidualOutput
from tcell_perturb.scoring import (
    aggregate_stage1_consensus,
    compute_auroc,
    score_activity_and_hallucination,
    score_context_switching,
    score_downstream_recovery,
)


def _parsed(up: tuple[str, ...], down: tuple[str, ...]) -> ParsedResidualOutput:
    return ParsedResidualOutput(
        up_genes=up,
        down_genes=down,
        duplicate_same_sign_count=0,
        sign_conflict_count=0,
        conflicted_genes=(),
        unknown_gene_token_count=0,
        total_signed_tokens=len(up) + len(down),
    )


def test_cis_target_is_strictly_excluded_from_downstream_scoring():
    # Even if CellGemma ONLY predicts -LCK (with huge obs z=-50) and gets every trans gene WRONG,
    # downstream recovery MUST exclude LCK and report negative accuracy!
    agg = aggregate_stage1_consensus(
        [_parsed(up=("G1", "G2"), down=("LCK", "G3")), _parsed(up=("G1",), down=("LCK", "G3"))],
        target_gene="LCK",
    )
    assert agg["on_target_down_rate"] == pytest.approx(1.0)
    assert "LCK" not in agg["consensus_scores"]

    obs = {"LCK": -50.0, "G1": -5.0, "G2": -4.0, "G3": +6.0, "G4": 0.1}
    sc = score_downstream_recovery(agg["consensus_scores"], obs, target_gene="LCK", top_k_values=(50,))
    assert sc["cis_excluded"] is True
    assert sc["n_measured_universe"] == 4
    assert sc["top50_sign_accuracy"] == pytest.approx(0.0)
    assert sc["top50_mean_signed_z"] < 0.0
    assert sc["weighted_signed_enrichment"] == pytest.approx(-1.0)


def test_nonfinite_scores_are_rejected():
    with pytest.raises(ValueError, match="Non-finite"):
        score_downstream_recovery({"G1": 1.0}, {"G1": float("nan"), "G2": 0.5}, target_gene="LCK")
    with pytest.raises(ValueError, match="Non-finite"):
        compute_auroc([1.0, float("inf")], [1, 0])


def test_context_switching_detects_state_specific_signal():
    # SYNTHETIC 6 genes where Rest and Stim8hr have opposite downstream modules
    obs = {}
    pred_state_aware = {}
    pred_state_blind = {}
    for i in range(6):
        g = f"REG_{i}"
        obs[(g, "Rest")] = {f"A{j}": 5.0 for j in range(10)} | {f"B{j}": -5.0 for j in range(10)}
        obs[(g, "Stim8hr")] = {f"A{j}": -5.0 for j in range(10)} | {f"B{j}": 5.0 for j in range(10)}
        obs[(g, "Stim48hr")] = {f"A{j}": -2.0 for j in range(10)} | {f"B{j}": 4.0 for j in range(10)}
        pred_state_aware[(g, "Rest")] = {f"A{j}": 1.0 for j in range(10)} | {f"B{j}": -1.0 for j in range(10)}
        pred_state_aware[(g, "Stim8hr")] = {f"A{j}": -1.0 for j in range(10)} | {f"B{j}": 1.0 for j in range(10)}
        pred_state_aware[(g, "Stim48hr")] = {f"A{j}": -0.8 for j in range(10)} | {f"B{j}": 1.0 for j in range(10)}
        # Blind model predicts identical Rest signature across all 3 states
        for st in ("Rest", "Stim8hr", "Stim48hr"):
            pred_state_blind[(g, st)] = pred_state_aware[(g, "Rest")]

    aware = score_context_switching(pred_state_aware, obs, states=("Rest", "Stim8hr", "Stim48hr"))
    blind = score_context_switching(pred_state_blind, obs, states=("Rest", "Stim8hr", "Stim48hr"))
    assert aware["mean_diagonal_advantage"] > 4.0
    assert aware["paired_wilcoxon_greater_p"] < 0.05
    assert abs(blind["mean_diagonal_advantage"]) < 1e-9


def test_activity_and_hallucination_audit_and_baselines():
    pred_act = {"A1": 500.0, "A2": 450.0, "I1": 20.0, "N1": 5.0, "N2": 10.0}
    obs_nd = {"A1": 100, "A2": 60, "I1": 1, "N1": 0, "N2": 0}
    strata = {
        "A1": "S2_unseen_canonical_tcell",
        "A2": "S2_unseen_canonical_tcell",
        "I1": "S3_unbiased_expressed_unseen",
        "N1": "S4_unexpressed_neg_control",
        "N2": "S4_unexpressed_neg_control",
    }
    res = score_activity_and_hallucination(pred_act, obs_nd, strata)
    assert res["auroc_active_vs_inert"] == pytest.approx(1.0)
    assert res["auroc_S2_expressed_vs_S4_unexpressed"] == pytest.approx(1.0)

    kg = {"LCK": "LCK\nLCK functional ZAP70\nLCK functional CD3E\nZAP70 functional LAT\n"}
    d1, d2 = parse_string_kg_neighbors("LCK", kg)
    assert d1 == ["ZAP70", "CD3E"]
    assert d2 == ["LAT"]
    b1 = build_string_kg_baseline_scores("LCK", kg)
    assert abs(b1["ZAP70"]) > abs(b1["LAT"])

    b4 = build_generic_mean_baseline(
        [{"G1": 2.0, "G2": -4.0}, {"G1": 4.0, "G2": -2.0}],
        measured_genes=["G1", "G2"],
    )
    assert b4 == {"G1": pytest.approx(3.0), "G2": pytest.approx(-3.0)}
    assert math.isfinite(b4["G1"])


def test_d005_both_sides_contrast_and_measured_non_target_activity_count():
    # Unipolar output (only up predictions, zero down predictions): both_sides contrast MUST be None
    agg = aggregate_stage1_consensus(
        [_parsed(up=("LCK", "G1", "UNMEASURED"), down=())],
        target_gene="LCK",
        measured_genes={"LCK", "G1", "G2"},
    )
    # Excludes cis target LCK and UNMEASURED -> only G1 counted
    assert agg["mean_total_degs"] == pytest.approx(3.0)
    assert agg["mean_measured_non_target_degs"] == pytest.approx(1.0)

    sc_uni = score_downstream_recovery(agg["consensus_scores"], {"LCK": -50.0, "G1": 3.0, "G2": -2.0}, "LCK", top_k_values=(50,))
    assert sc_uni["top50_has_both_sides"] is False
    assert sc_uni["top50_up_minus_down_z_both_sides"] is None
    assert sc_uni["top50_up_minus_down_z"] == pytest.approx(3.0)

    # Bipolar output: both_sides contrast matches up_minus_down_z
    sc_bi = score_downstream_recovery({"G1": 1.0, "G2": -1.0}, {"G1": 3.0, "G2": -2.0}, "LCK", top_k_values=(50,))
    assert sc_bi["top50_has_both_sides"] is True
    assert sc_bi["top50_up_minus_down_z_both_sides"] == pytest.approx(5.0)
    assert sc_bi["top50_up_minus_down_z"] == pytest.approx(5.0)


def test_phase3_pre_unblinding_baselines_lock_matches_panel():
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    panel = json.loads((root / "results/study1_prereveal_panel_lock.json").read_text(encoding="utf-8"))
    base = json.loads((root / "results/phase3_baselines_lock.json").read_text(encoding="utf-8"))
    assert base["blinding_status"] == "EVAL_220_OUTCOMES_UNOPENED_BASELINES_LOCKED"
    assert base["panel_sha256"] == panel["panel_sha256"]
    assert base["b1_string_kg_covered_eval_genes"] == 220
    assert base["b2_nadig_jurkat_covered_s1_eval_genes"] == 51
    assert base["b2_nadig_jurkat_missing_s1_eval_genes"] == ["OGT"]
    assert base["b4_dev20_states_locked"] == ["Rest", "Stim8hr", "Stim48hr"]
