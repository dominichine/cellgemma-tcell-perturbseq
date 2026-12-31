"""Unit & blinding tests for CellGemma serving, strict CSR slicing, checkpoints, and pre-reveal panel building."""

from __future__ import annotations

import numpy as np
import pytest

from tcell_perturb.cellgemma_serving import (
    PREAMBLE_JURKAT_GLOBAL,
    PREAMBLE_UNCONDITIONED,
    build_wrapped_knockdown_prompt,
    compute_prompt_sha256,
    compute_run_manifest_sha256,
    derive_task_seed,
    make_task_uid,
    merge_unprobed_rescue_profile,
    parse_and_deduplicate_genes,
    slice_csr_rows_strict_contiguous,
    validate_checkpoint_record,
)
from tcell_perturb.panel_builder import (
    CANONICAL_TCELL_REGULATOR_POOL,
    assert_no_outcome_columns,
    build_prereveal_panel,
)


def test_strict_contiguous_csr_slicer_never_reads_excluded_rows():
    touched_rows: list[int] = []

    class SpyDataset:
        def __init__(self, values: list[float]):
            self.arr = np.asarray(values, dtype=np.float32)

        def __getitem__(self, slc):
            touched_rows.extend(np.arange(6)[slc].reshape(-1).tolist())
            return self.arr[slc]

    x_group = {
        "indptr": np.arange(7, dtype=np.int64),
        "indices": SpyDataset([0, 0, 0, 0, 0, 0]),
        "data": SpyDataset([1.0, 999.0, 2.0, 3.0, 888.0, 4.0]),
    }
    audit: dict = {}
    mat = slice_csr_rows_strict_contiguous(
        x_group, [5, 0, 3, 2], np.array([0], dtype=np.int32), 1, read_audit_out=audit
    )
    np.testing.assert_array_equal(mat.toarray().ravel(), [4.0, 1.0, 3.0, 2.0])
    assert set(touched_rows) == {0, 2, 3, 5}
    assert 1 not in touched_rows and 4 not in touched_rows
    assert audit["n_contiguous_runs"] == 3
    assert audit["n_intervening_excluded_rows_fetched"] == 0


def test_knockdown_prompt_unconditioned_and_jurkat_global():
    genes = ["LCK", "ZAP70", "CD3E", "ZERO"]
    ctrl = np.array([2.0, 5.0, 2.0, 0.0], dtype=np.float32)
    shift = np.array([4.0, -6.0, 0.5, 0.0], dtype=np.float32)
    kg = {"LCK": "LCK\nLCK functional ZAP70\nLCK functional CD3E\n"}

    p_uncond = build_wrapped_knockdown_prompt("lck", kg, genes, ctrl, regime="unconditioned")
    assert p_uncond.startswith(f"<bos><|turn>user\n{PREAMBLE_UNCONDITIONED}")
    assert "Gene knockdown: LCK\nLCK functional ZAP70\nLCK functional CD3E" in p_uncond
    assert "Source: ZAP70 LCK CD3E\nTarget: <turn|>\n<|turn>model\n" in p_uncond
    assert "Mean Global prediction:" not in p_uncond

    p_jurkat = build_wrapped_knockdown_prompt(
        "lck", kg, genes, ctrl, regime="jurkat_global", mean_shift=shift
    )
    assert p_jurkat.startswith(f"<bos><|turn>user\n{PREAMBLE_JURKAT_GLOBAL}")
    assert "Mean Global prediction: LCK CD3E\nTarget: <turn|>\n<|turn>model\n" in p_jurkat


def test_stage1_dedup_first_wins_and_drop_conflicted():
    valid = {"IL2", "IFNG", "TBX21", "GATA3"}
    raw = "+IFNG -IL2 +ifng -IFNG +FAKE +TBX21 -GATA3 -GATA3"
    p1 = parse_and_deduplicate_genes(raw, valid, conflict_policy="first_wins")
    assert p1.up_genes == ("IFNG", "TBX21")
    assert p1.down_genes == ("IL2", "GATA3")
    assert p1.duplicate_same_sign_count == 2
    assert p1.sign_conflict_count == 1
    assert p1.unknown_gene_token_count == 1

    p2 = parse_and_deduplicate_genes(raw, valid, conflict_policy="drop_conflicted")
    assert p2.up_genes == ("TBX21",)
    assert p2.down_genes == ("IL2", "GATA3")


def test_checkpoint_validation_rejects_swapped_inner_task_identity():
    manifest_sha = compute_run_manifest_sha256({"mode": "eval", "regime": "unconditioned"})
    seed = derive_task_seed(20261230, "eval", "LCK", "Stim8hr", "D1", "NTC_01", 0, 0, "unconditioned")
    prompt_sha = compute_prompt_sha256([2, 10, 20], "LCK", "Stim8hr", "D1", "NTC_01", seed, "unconditioned")
    task = {
        "arm": "eval",
        "target_gene": "LCK",
        "culture_condition": "Stim8hr",
        "donor_id": "D1",
        "ntc_guide_id": "NTC_01",
        "ntc_rank": 0,
        "repeat_idx": 0,
        "prompt_regime": "unconditioned",
        "seed": seed,
        "prompt_sha256": prompt_sha,
    }
    good = {
        "uid": make_task_uid(task),
        "run_manifest_sha256": manifest_sha,
        "prompt_sha256": prompt_sha,
        "gen_record": dict(task),
    }
    validate_checkpoint_record(good, expected_manifest_sha=manifest_sha, expected_task=task)

    # Swapping inner target_gene or culture_condition while keeping outer uid & hashes MUST FAIL!
    for field, bad_val in (
        ("target_gene", "ZAP70"),
        ("culture_condition", "Rest"),
        ("prompt_regime", "jurkat_global"),
        ("donor_id", "D2"),
        ("prompt_sha256", "0" * 64),
    ):
        bad = {
            "uid": good["uid"],
            "run_manifest_sha256": manifest_sha,
            "prompt_sha256": prompt_sha,
            "gen_record": {**task, field: bad_val},
        }
        with pytest.raises(ValueError):
            validate_checkpoint_record(bad, expected_manifest_sha=manifest_sha, expected_task=task)


def test_panel_builder_rejects_outcome_columns_and_builds_disjoint_strata():
    with pytest.raises(ValueError, match="BLINDING VIOLATION"):
        assert_no_outcome_columns(["target_gene_name", "zscore", "n_downstream"], context="unit_test")
    assert_no_outcome_columns(["sgRNA", "target_gene_name", "distance_to_closest_target_tss"])

    # SYNTHETIC pre-reveal catalog: 400 genes covering all 4 strata cleanly
    jurkat_genes = {f"JURKAT_{i}" for i in range(80)}
    k562_genes = {f"JURKAT_{i}" for i in range(20)} | set(CANONICAL_TCELL_REGULATOR_POOL[:20])
    s2_genes = list(CANONICAL_TCELL_REGULATOR_POOL[:110])
    s3_genes = [f"UNSEEN_EXPR_{i}" for i in range(120)]
    s4_genes = [f"UNEXPR_NEG_{i}" for i in range(50)]
    all_genes = sorted(set(jurkat_genes) | set(s2_genes) | set(s3_genes) | set(s4_genes))

    def _kg(g: str) -> str:
        lines = [g] + [f"{g} functional PARTNER_{j}" for j in range(12)]
        return "\n".join(lines)

    kg = {g: _kg(g) for g in all_genes}
    expr_rest = {}
    expr_stim = {}
    for idx, g in enumerate(all_genes):
        if g.startswith("UNEXPR_NEG_"):
            expr_rest[g] = 0.001
            expr_stim[g] = 0.002
        else:
            expr_rest[g] = 0.5 + (idx % 20) * 0.2
            expr_stim[g] = 0.6 + (idx % 20) * 0.2
    top1000 = {g for g in all_genes if not g.startswith("UNEXPR_NEG_")}

    panel = build_prereveal_panel(
        eligible_library_genes=all_genes,
        ntc_mean_log1p_by_state={"Rest": expr_rest, "Stim8hr": expr_stim},
        ntc_top1000_union=top1000,
        kg_sentences=kg,
        jurkat_perturbed_genes=jurkat_genes,
        k562_perturbed_genes=k562_genes,
        seed=20261230,
    )
    assert panel["n_total"] == 240
    assert panel["n_dev"] == 20
    assert panel["n_eval"] == 220
    recs = panel["records"]
    assert len({r["gene"] for r in recs}) == 240
    dev_genes = {r["gene"] for r in recs if r["split"] == "dev"}
    eval_genes = {r["gene"] for r in recs if r["split"] == "eval"}
    assert dev_genes.isdisjoint(eval_genes)
    s4_recs = [r for r in recs if r["stratum"] == "S4_unexpressed_neg_control"]
    assert len(s4_recs) == 30
    assert all(not r["in_ntc_top1000_any_state"] and r["n_string_triples"] >= 10 for r in s4_recs)
    # Deterministic reproducibility
    panel2 = build_prereveal_panel(
        eligible_library_genes=all_genes,
        ntc_mean_log1p_by_state={"Rest": expr_rest, "Stim8hr": expr_stim},
        ntc_top1000_union=top1000,
        kg_sentences=kg,
        jurkat_perturbed_genes=jurkat_genes,
        k562_perturbed_genes=k562_genes,
        seed=20261230,
    )
    assert panel["panel_sha256"] == panel2["panel_sha256"]


def test_merge_unprobed_rescue_profile_preserves_all_native_probed_genes():
    native_genes = ["CD3E", "IL7R", "STAT1", "GAP"]
    native_expr = np.array([4.2, 3.1, 1.5, 0.0], dtype=np.float32)
    # Include an overlapping probed gene ("CD3E") with a conflicting value AND a zero/negative unprobed gene
    rescue = {"CD3E": 99.0, "RPS2": 8.05, "EEF1A1": 8.03, "ZERO_GENE": 0.0, "NEG_GENE": -1.0}
    merged_expr, merged_genes = merge_unprobed_rescue_profile(native_expr, native_genes, rescue)

    # All native genes keep exact original indices, values, and relative ordering (CD3E never overwritten!)
    assert merged_genes[: len(native_genes)] == native_genes
    np.testing.assert_allclose(merged_expr[: len(native_genes)], native_expr)
    # Only strictly positive unprobed genes are appended in deterministic sorted order
    assert merged_genes[len(native_genes) :] == ["EEF1A1", "RPS2"]
    np.testing.assert_allclose(merged_expr[len(native_genes) :], [8.03, 8.05], rtol=1e-5)


def test_panel_builder_exclude_from_eval_preserves_dev_and_eliminates_overlap():
    jurkat_genes = {f"JURKAT_{i}" for i in range(80)}
    k562_genes = {f"JURKAT_{i}" for i in range(20)} | set(CANONICAL_TCELL_REGULATOR_POOL[:20])
    s2_genes = list(CANONICAL_TCELL_REGULATOR_POOL[:110])
    s3_genes = [f"UNSEEN_EXPR_{i}" for i in range(120)]
    s4_genes = [f"UNEXPR_NEG_{i}" for i in range(50)]
    all_genes = sorted(set(jurkat_genes) | set(s2_genes) | set(s3_genes) | set(s4_genes))
    kg = {g: "\n".join([g] + [f"{g} functional P_{j}" for j in range(12)]) for g in all_genes}
    expr = {g: (0.001 if g.startswith("UNEXPR_NEG_") else 0.5 + (i % 20) * 0.2) for i, g in enumerate(all_genes)}
    top1000 = {g for g in all_genes if not g.startswith("UNEXPR_NEG_")}

    base = build_prereveal_panel(
        eligible_library_genes=all_genes,
        ntc_mean_log1p_by_state={"Rest": expr, "Stim8hr": expr},
        ntc_top1000_union=top1000,
        kg_sentences=kg,
        jurkat_perturbed_genes=jurkat_genes,
        k562_perturbed_genes=k562_genes,
        seed=20261230,
    )
    base_dev = {r["gene"] for r in base["records"] if r["split"] == "dev"}
    # Pick 1 eval gene from each of S1, S2, S3, S4 to exclude
    to_exclude = set()
    for st in (
        "S1_jurkat_seen",
        "S2_unseen_canonical_tcell",
        "S3_unbiased_expressed_unseen",
        "S4_unexpressed_neg_control",
    ):
        to_exclude.add(next(r["gene"] for r in base["records"] if r["stratum"] == st and r["split"] == "eval"))

    cleaned = build_prereveal_panel(
        eligible_library_genes=all_genes,
        ntc_mean_log1p_by_state={"Rest": expr, "Stim8hr": expr},
        ntc_top1000_union=top1000,
        kg_sentences=kg,
        jurkat_perturbed_genes=jurkat_genes,
        k562_perturbed_genes=k562_genes,
        seed=20261230,
        exclude_from_eval_genes=to_exclude,
    )
    cleaned_dev = {r["gene"] for r in cleaned["records"] if r["split"] == "dev"}
    cleaned_eval = {r["gene"] for r in cleaned["records"] if r["split"] == "eval"}
    assert cleaned_dev == base_dev
    assert cleaned_eval.isdisjoint(to_exclude)
    assert cleaned_eval.isdisjoint(cleaned_dev)
    assert len({r["gene"] for r in cleaned["records"]}) == 240
    assert len(cleaned["eval_exclusion_replacements"]) == 4


def test_committed_phase1_and_phase2_artifacts_preserve_eval_blinding_and_budget():
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    p1 = json.loads((root / "results/phase1_s3_ntc_audit.json").read_text(encoding="utf-8"))
    p1b = json.loads((root / "results/phase1b_qc_and_rescue_ref_audit.json").read_text(encoding="utf-8"))
    panel = json.loads((root / "results/study1_prereveal_panel_lock.json").read_text(encoding="utf-8"))
    p2_ext = json.loads((root / "results/phase2_dev20_extraction_audit.json").read_text(encoding="utf-8"))
    p2_gpu = json.loads((root / "results/phase2_dev20_gpu_audit.json").read_text(encoding="utf-8"))
    p2c = json.loads((root / "results/phase2c_causal_diag_summary.json").read_text(encoding="utf-8"))
    p2d_gpu = json.loads((root / "results/phase2d_dev20_rescue_gpu_audit.json").read_text(encoding="utf-8"))
    p2d_sum = json.loads((root / "results/phase2d_dev_rescue_summary.json").read_text(encoding="utf-8"))
    bill = json.loads((root / "results/phase1_2_modal_billing.json").read_text(encoding="utf-8"))
    cfg = json.loads((root / "configs/study1_config.json").read_text(encoding="utf-8"))

    # Blinding invariants across Phases 1, 1B, 2, 2C, and 2D
    assert p1["targeting_rows_read_count"] == 0
    assert p1["ntc_read_audit"]["n_intervening_excluded_rows_fetched"] == 0
    assert p1b["blinding_status"] == "ZERO_EXPRESSION_TARGETING_ROWS_READ_ZERO_DE_OUTCOMES_ACCESSED"
    assert p2_ext["eval_genes_read_count"] == 0
    assert p2_gpu["eval_genes_touched"] == []
    assert p2d_gpu["eval_genes_touched"] == []
    assert panel["n_total"] == 240 and panel["n_dev"] == 20 and panel["n_eval"] == 220
    assert cfg["panel_design"]["locked_panel_sha256"] == panel["panel_sha256"]

    dev_set = {r["gene"] for r in panel["records"] if r["split"] == "dev"}
    eval_set = {r["gene"] for r in panel["records"] if r["split"] == "eval"}
    old_dev_set = set(p2_gpu["dev_genes_used"])
    assert dev_set.isdisjoint(eval_set)
    assert set(p2d_gpu["dev_genes_used"]) == dev_set
    # Zero overlap between ANY gene exposed in Phase 2A, 2C, or 2D and the 220 held-out eval genes!
    all_historically_exposed = old_dev_set | dev_set | {"MYC"}
    assert all_historically_exposed.isdisjoint(eval_set)
    assert set(panel["excluded_from_eval_genes"]) == (old_dev_set | {"MYC"})

    # Phase 2C causal diagnostic verified 0 RPL/RPS in 10x Flex and 0/10 zero-down collapse on 3' controls
    assert p2c["gwcd4i_flex_rpl_rps_gene_count_in_panel"] == 0
    assert p2c["arms"]["A_k562_3prime_hf"]["zero_down_collapse_count"] == 0
    assert p2c["arms"]["B_jurkat_3prime_hf"]["zero_down_collapse_count"] == 0
    assert p2c["arms"]["C_parse_cd4_3prime_hf"]["zero_down_collapse_count"] == 0
    assert p2c["arms"]["E_gwcd4i_flex_rest_hf"]["zero_down_collapse_count"] >= 7

    # Phase 2D confirmed flex_rescue_10x3p rescues unipolar collapse and beats raw_flex on dev-20
    assert p2d_sum["selected_rescue_arm_for_phase3"] == "flex_rescue_10x3p"
    assert p2d_sum["arm_comparison"]["raw_flex"]["zero_down_collapse_rate"] > 0.75
    assert p2d_sum["arm_comparison"]["flex_rescue_10x3p"]["zero_down_collapse_rate"] < 0.15
    assert (
        p2d_sum["arm_comparison"]["flex_rescue_10x3p"]["active_top100_mean_signed_z"]
        > p2d_sum["arm_comparison"]["raw_flex"]["active_top100_mean_signed_z"]
    )

    # Phase 3 runner static blinding guard: no code line references DE_stats.h5ad
    import ast

    p3_text = (root / "scripts/modal_step3_eval_infer.py").read_text(encoding="utf-8")
    p3_tree = ast.parse(p3_text)
    doc_nodes = set()
    for node in ast.walk(p3_tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                doc_nodes.add(id(first.value))
    for node in ast.walk(p3_tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in doc_nodes:
            assert "DE_stats" not in node.value
    # Phase 3 timeout strictly bounded below $11.50 stall ceiling (15000s * $2.6244/3600 = $10.935)
    assert "timeout=15000" in p3_text

    # Actual Modal spend strictly within authorized Phase 1-2 cap ($2.50) and total Study 1 cap ($15.00)
    assert bill["actual_total_usd"] <= 2.50
    assert bill["actual_total_usd"] <= 15.00


def test_phase2_obs_col_slicer_never_touches_excluded_rows():
    import importlib.util
    from pathlib import Path
    import sys
    from types import SimpleNamespace

    # Load `_read_h5_obs_col` without importing Modal
    p2_path = Path(__file__).resolve().parents[1] / "scripts/modal_step2_dev_calib.py"
    import ast

    tree = ast.parse(p2_path.read_text(encoding="utf-8"))
    fns = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    ns: dict = {"Any": object}
    exec(compile(ast.Module(body=[fns["_decode_str_array"], fns["_read_h5_obs_col"]], type_ignores=[]), str(p2_path), "exec"), ns)
    read_col = ns["_read_h5_obs_col"]

    touched: list[int] = []

    class Spy1D:
        def __init__(self, vals):
            self.arr = np.asarray(vals)

        def __getitem__(self, slc):
            touched.extend(np.arange(len(self.arr))[slc].reshape(-1).tolist())
            return self.arr[slc]

    obs = {"n_downstream": Spy1D([10, 999, 20, 888, 30])}
    fake_h5 = SimpleNamespace(Group=dict)
    orig = sys.modules.get("h5py")
    sys.modules["h5py"] = fake_h5
    try:
        vals = read_col(obs, "n_downstream", [4, 0, 2])
    finally:
        if orig is None:
            sys.modules.pop("h5py", None)
        else:
            sys.modules["h5py"] = orig
    assert vals == [30, 10, 20]
    assert set(touched) == {0, 2, 4}
    assert 1 not in touched and 3 not in touched


def test_committed_phase3_and_phase4_provenance_and_budget_integrity():
    import json
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    panel = json.loads((root / "results/study1_prereveal_panel_lock.json").read_text(encoding="utf-8"))
    base_lock = json.loads((root / "results/phase3_baselines_lock.json").read_text(encoding="utf-8"))
    pred_lock = json.loads((root / "results/phase3_eval_predictions_lock.json").read_text(encoding="utf-8"))
    unblind = json.loads((root / "results/phase4_unblinding_audit.json").read_text(encoding="utf-8"))
    final_sum = json.loads((root / "results/phase4_final_eval_summary.json").read_text(encoding="utf-8"))
    final_bill = json.loads((root / "results/study1_final_modal_billing.json").read_text(encoding="utf-8"))

    # End-to-end cryptographic SHA chain across panel -> baselines -> predictions -> unblinding -> final summary
    assert base_lock["panel_sha256"] == panel["panel_sha256"]
    assert pred_lock["input_hashes"]["panel_sha256"] == panel["panel_sha256"]
    assert pred_lock["throughput_and_cost"]["n_generations"] == 10560
    assert pred_lock["dev_genes_touched"] == []
    assert unblind["unblinding_gate_verified"] is True
    assert unblind["verified_predictions_sha256"] == pred_lock["predictions_sha256"]
    assert unblind["verified_baselines_sha256"] == base_lock["locked_baselines_sha256"]
    assert unblind["nonfinite_z_entries_replaced_total"] == 0
    assert final_sum["provenance"]["panel_sha256"] == panel["panel_sha256"]
    assert final_sum["provenance"]["predictions_sha256"] == pred_lock["predictions_sha256"]
    assert final_sum["provenance"]["baselines_sha256"] == base_lock["locked_baselines_sha256"]
    assert final_sum["provenance"]["eval220_outcomes_sha256"] == unblind["eval220_de_outcomes_sha256"]

    # S4 unexpressed targets verified 0.0% present in actual Phase 3 Source: prompts
    assert final_sum["arms"]["raw_flex"]["diagnostics"]["target_in_source_top1000_rate_by_stratum"]["S4_unexpressed_neg_control"] == 0.0
    assert final_sum["arms"]["flex_rescue_10x3p"]["diagnostics"]["target_in_source_top1000_rate_by_stratum"]["S4_unexpressed_neg_control"] == 0.0

    # Total reconciled Modal spend across all 10 Study 1 apps strictly under $15.00 authorized cap
    assert final_bill["n_apps"] == 10
    assert final_bill["actual_total_usd"] <= 15.00
    assert final_bill["actual_total_usd"] < 8.50

