"""Offline checks at both gates. No Modal imports, raw HDF5 files or study scoring utilities."""

import ast
from collections import Counter, defaultdict
from contextlib import nullcontext
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
from statistics import mean
import sys
from types import SimpleNamespace

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]


def result(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def processed(name):
    path = ROOT / "data" / "processed" / f"{name}.json"
    if not path.exists():
        pytest.skip(f"Local study archive unavailable: {path.name}")
    return json.loads(path.read_text())


def test_lock_and_historical_prompt_targets():
    lock = result("study1_prereveal_panel_lock")
    core = {k: lock[k] for k in (
        "seed", "states_used_for_ntc_expression", "excluded_from_eval_genes",
        "eval_exclusion_replacements", "n_total", "n_dev", "n_eval", "records",
    )}
    payload = json.dumps(core, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(payload).hexdigest() == lock["panel_sha256"]
    dev = {r["gene"] for r in lock["records"] if r["split"] == "dev"}
    held = {r["gene"] for r in lock["records"] if r["split"] == "eval"}
    assert (len(dev), len(held), len(dev | held)) == (20, 220, 240)

    original = processed("phase2_dev20_calib_gpu")["generation_records"]
    diagnostic = processed("phase2c_causal_diag")["records"]
    rescue = processed("phase2d_dev20_rescue_gpu")["generation_records"]
    assert (len(original), len(diagnostic), len(rescue)) == (320, 60, 480)
    past = {r["target_gene"] for r in original} | {r["gene"] for r in diagnostic}
    assert past == set(lock["excluded_from_eval_genes"])
    assert {r["target_gene"] for r in rescue} == dev
    assert len(past | dev) == 41 and held.isdisjoint(past | dev)


def test_billing_reconciles_by_app_and_resource():
    bill = json.loads((ROOT / "results/phase1_2_modal_billing.json").read_text(), parse_float=Decimal)
    costs = Counter()
    for app in bill["by_app_usd"].values():
        assert sum(app["by_resource_usd"].values()) == app["total_usd"]
        costs.update(app["by_resource_usd"])
    assert costs == bill["by_resource_usd"]
    total = sum(costs.values())
    assert total == bill["actual_total_usd"] == Decimal("1.56821971")
    assert Decimal("2.50") - total == bill["actual_remaining_phase1_2_cap_usd"]
    assert Decimal("15") - total == bill["actual_remaining_study1_cap_usd"]


def test_phase2d_signed_means_from_individual_draws():
    archive = processed("dev20_de_outcomes")
    rows = processed("phase2d_dev20_rescue_gpu")["generation_records"]
    dev = {r["gene"] for r in result("study1_prereveal_panel_lock")["records"] if r["split"] == "dev"}
    assert set(archive["dev_genes_requested"]) == dev
    index = {g: i for i, g in enumerate(archive["de_measured_genes"])}
    assert len(index) == 10282
    observed = {}
    for row in archive["dev_outcomes"].values():
        assert row["target_gene"] in dev
        assert len(row["zscore_vec"]) == len(index) and all(map(math.isfinite, row["zscore_vec"]))
        observed[row["target_gene"], row["culture_condition"]] = row
    assert len(observed) == 57

    groups = defaultdict(list)
    for r in rows:
        groups[r["arm"], r["target_gene"], r["culture_condition"]].append(r)
    assert len(groups) == 120
    summary = result("phase2d_dev_rescue_summary")["arm_comparison"]
    for arm in ("raw_flex", "flex_rescue_10x3p", "flex_rescue_parse_cd4"):
        draws = [r for r in rows if r["arm"] == arm]
        assert len(draws) == 160
        expected = summary[arm]
        assert round(mean(not r["down_genes"] for r in draws), 4) == expected["zero_down_collapse_rate"]
        scores, active, hits = [], [], []
        for (name, target, state), group in groups.items():
            if name != arm:
                continue
            assert len(group) == len({r["donor_id"] for r in group}) == 4
            if (target, state) not in observed:
                continue
            obs = observed[target, state]
            consensus = defaultdict(float)
            for r in group:
                hits.append(target in r["down_genes"])
                for sign, field in ((1, "up_genes"), (-1, "down_genes")):
                    for rank, gene in enumerate(r[field]):
                        if gene != target and gene in index:
                            consensus[gene] += sign / math.log2(rank + 2) / 4
            eligible = [g for g in consensus if abs(consensus[g]) > 1e-12]
            top = sorted(eligible, key=lambda g: (-abs(consensus[g]), g))[:100]
            score = mean(math.copysign(1, consensus[g]) * obs["zscore_vec"][index[g]] for g in top)
            scores.append(score)
            if len(set(obs["sig_genes_fdr10"]) - {target}) >= 20:
                active.append(score)
        assert (len(scores), len(active), len(hits)) == (38, 10, 152)
        assert round(mean(hits), 4) == expected["mean_on_target_down_rate"]
        assert round(mean(scores), 6) == expected["all_top100_mean_signed_z"]
        assert round(mean(active), 6) == expected["active_top100_mean_signed_z"]


def test_dev_extractor_restricts_outcome_columns_before_reading(monkeypatch):
    # Exercise the actual DE read block in isolation. No app setup, download or file writes.
    path = ROOT / "scripts/modal_step2_dev_calib.py"
    functions = {n.name: n for n in ast.parse(path.read_text()).body if isinstance(n, ast.FunctionDef)}
    extractor = functions["extract_dev20_and_jurkat_baseline"]
    read = next(n for n in extractor.body if isinstance(n, ast.With))
    helpers = [functions[k] for k in ("_decode_str_array", "_read_h5_obs_col", "_slice_2d_layer_strict_contiguous")]
    requested = defaultdict(set)

    class Field:
        def __init__(self, name, values):
            self.name = name
            self.data = np.asarray(values)

        def __getitem__(self, key):
            rows = key[0] if isinstance(key, tuple) else key
            requested[self.name].update(np.atleast_1d(np.arange(len(self.data))[rows]).tolist())
            return self.data[key]

    obs = {
        "target_contrast_gene_name": Field("target", ["DEV_A", "HELD", "DEV_B"]),
        "culture_condition": Field("state", ["Rest"] * 3),
    }
    restricted = ("n_downstream", "ontarget_significant", "neighboring_gene_KD", "distal_offtarget_flag", "n_cells_target")
    obs.update({k: Field(k, [1, 0, 1]) for k in restricted})
    layers = {k: Field(k, [[0.1], [0.2], [0.3]]) for k in ("zscore", "log_fc", "adj_p_value")}
    data = {"obs": obs, "var": {"gene_name": Field("gene", ["TRANS"])}, "layers": layers}
    fake = SimpleNamespace(Group=dict, File=lambda *args: nullcontext(data))
    monkeypatch.setitem(sys.modules, "h5py", fake)
    env = dict(h5py=fake, de_path=None, dev_set={"DEV_A", "DEV_B"}, eval_set={"HELD"}, Any=object)
    block = ast.Module(body=[*helpers, read], type_ignores=[])
    exec(compile(block, str(path), "exec"), env)
    for name in (*layers, *restricted):
        assert requested[name] == {0, 2}


def test_final_billing_includes_early_apps_and_reconciles():
    def ledger(name):
        return json.loads((ROOT / "results" / f"{name}.json").read_text(), parse_float=Decimal)

    early = ledger("phase1_2_modal_billing")["by_app_usd"]
    bill = ledger("study1_final_modal_billing")
    apps = bill["by_app_usd"]
    assert len(apps) == bill["n_apps"] == 10
    assert all(apps[key] == row for key, row in early.items())
    costs = Counter()
    for row in apps.values():
        assert sum(row["by_resource_usd"].values()) == row["total_usd"]
        costs.update(row["by_resource_usd"])
    assert costs == bill["by_resource_usd"]
    total = sum(costs.values())
    assert total == bill["actual_total_usd"] == Decimal("7.87249503")
    cap = bill["total_study1_authorized_cap_usd"]
    assert cap == Decimal("15") and cap - total == bill["actual_remaining_study1_cap_usd"] > 0


def test_phase4_archive_chain():
    panel = result("study1_prereveal_panel_lock")
    pred = result("phase3_eval_predictions_lock")
    baseline = result("phase3_baselines_lock")
    unblind = result("phase4_unblinding_audit")
    assert panel["panel_sha256"] == pred["input_hashes"]["panel_sha256"] == baseline["panel_sha256"]
    assert panel["panel_sha256"] == unblind["panel_sha256"]
    assert pred["predictions_sha256"] == unblind["verified_predictions_sha256"]
    assert baseline["locked_baselines_sha256"] == unblind["verified_baselines_sha256"]
    for archive, expected in (
        ("phase3_eval_predictions", pred["predictions_sha256"]),
        ("phase3_locked_baselines", baseline["locked_baselines_sha256"]),
        ("eval220_de_outcomes", unblind["eval220_de_outcomes_sha256"]),
        ("dev20_de_outcomes", baseline["input_hashes"]["dev20_de_outcomes_sha256"]),
        ("jurkat_b2_lookup_s1", baseline["input_hashes"]["jurkat_b2_lookup_sha256"]),
    ):
        path = ROOT / "data" / "processed" / f"{archive}.json"
        if not path.exists():
            pytest.skip(f"Local study archive unavailable: {path.name}")
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, archive


def test_eval_draws_and_cis_free_pair_scores():
    panel = result("study1_prereveal_panel_lock")
    held = {r["gene"]: r["stratum"] for r in panel["records"] if r["split"] == "eval"}
    arms = ("raw_flex", "flex_rescue_10x3p")
    states = ("Rest", "Stim8hr", "Stim48hr")
    pred = processed("phase3_eval_predictions")
    draws = pred["generation_records"]
    assert len(draws) == len({r["seed"] for r in draws}) == len({r["prompt_sha256"] for r in draws}) == 10560
    groups = defaultdict(list)
    for r in draws:
        state = r["culture_condition"]
        expected = pred["chosen_ntcs_by_state"][state][r["ntc_rank"]]
        assert (r["donor_id"], r["ntc_guide_id"]) == (expected["donor_id"], expected["guide_id"])
        groups[r["arm"], r["target_gene"], state].append(r)
    assert set(groups) == {(a, g, s) for a in arms for g in held for s in states}

    archive = processed("eval220_de_outcomes")
    index = {g: i for i, g in enumerate(archive["de_measured_genes"])}
    obs = {(r["target_gene"], r["culture_condition"]): r for r in archive["eval_outcomes"].values()}
    assert len(index) == 10282 and len(obs) == 639
    assert all(len(r["zscore_vec"]) == len(index) and np.isfinite(r["zscore_vec"]).all() for r in obs.values())
    with (ROOT / "results/phase4_per_pair_scores.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    scores = {(r["arm"], r["gene"], r["state"]): r for r in rows}
    assert len(rows) == len(scores) == 1278
    s4 = Counter()
    rescue_activity = defaultdict(list)
    rescue_s2 = {}
    for (arm, target, state), group in groups.items():
        assert sorted(r["ntc_rank"] for r in group) == list(range(8))
        assert sorted(Counter(r["donor_id"] for r in group).values()) == [2, 2, 2, 2]
        if held[target] == "S4_unexpressed_neg_control":
            assert not any(r["target_in_source_top1000"] for r in group)
            s4[arm] += len(group)
        if (target, state) not in obs:
            continue
        observed = obs[target, state]
        row = scores[arm, target, state]
        assert int(row["n_downstream_non_target"]) == len(set(observed["sig_genes_fdr10"]) - {target})
        weights = defaultdict(float)
        counts = []
        for r in group:
            emitted = set()
            for sign, field in ((1, "up_genes"), (-1, "down_genes")):
                for i, gene in enumerate(r[field]):
                    if gene in index and gene != target:
                        emitted.add(gene)
                        weights[gene] += sign / math.log2(i + 2) / 8
            counts.append(len(emitted))
        assert round(mean(counts), 2) == float(row["mean_measured_non_target_degs"])
        ranked = sorted((g for g in weights if abs(weights[g]) > 1e-12), key=lambda g: (-abs(weights[g]), g))
        assert len(ranked) == int(row["n_pred_in_universe"])
        if arm == "flex_rescue_10x3p":
            n_sig = len(set(observed["sig_genes_fdr10"]) - {target})
            rescue_activity[state].append((mean(counts), n_sig, held[target]))
            if held[target] == "S2_unseen_canonical_tcell":
                # Keep one spare entry to replace the outcome target in cross-target comparisons.
                rescue_s2[target, state] = [(g, math.copysign(1, weights[g])) for g in ranked[:101]]
        z = observed["zscore_vec"]
        pooled = mean(math.copysign(1, weights[g]) * z[index[g]] for g in ranked[:100])
        up = [z[index[g]] for g in ranked if weights[g] > 0][:50]
        down = [z[index[g]] for g in ranked if weights[g] < 0][:50]
        gap = mean(up or [0]) - mean(down or [0])
        assert pooled == pytest.approx(float(row["top100_mean_signed_z"]), abs=1e-10)
        assert gap == pytest.approx(float(row["top100_up_minus_down_z"]), abs=1e-10)
        complete = row["top100_up_minus_down_z_both_sides"]
        assert row["top100_has_both_sides"] == str(bool(up and down))
        if up and down:
            assert float(complete) == pytest.approx(gap, abs=1e-10)
        else:
            assert complete == ""
    assert s4 == {a: 672 for a in arms}
    summary = result("phase4_final_eval_summary")["arms"]["flex_rescue_10x3p"]
    for state, values in rescue_activity.items():
        reported = summary["activity_and_hallucination_by_state"][state]["measured_non_target"]
        active = [v for v, n, _ in values if n >= 20]
        inert = [v for v, n, _ in values if n <= 2]
        auc = mean((a > b) + 0.5 * (a == b) for a in active for b in inert)
        assert round(auc, 6) == reported["auroc_active_vs_inert"]
        controls = [v for v, _, stratum in values if stratum == "S4_unexpressed_neg_control"]
        assert len(controls) == 26
        assert round(mean(controls), 4) == reported["mean_pred_activity_S4_unexpressed"]
    switching = summary["context_switching_3x3_top100_mean_signed_z"]["S2_canonical_tcell"]
    _check_s2_state_matching(rescue_s2, states, obs, index, switching)


def _check_s2_state_matching(predictions, states, obs, index, reported):
    """Rebuild the locked S2 comparison and a separate post hoc target-label sensitivity check."""
    genes = sorted({g for g, _ in predictions if all((g, s) in predictions for s in states)})
    n = len(genes)
    assert n == reported["n_genes_paired"] == 82
    grid = np.empty((n, n))
    for i, target in enumerate(genes):
        observed = np.array([obs[target, s]["zscore_vec"] for s in states])
        for j, predicted_target in enumerate(genes):
            matrix = []
            for state in states:
                ranked = predictions[predicted_target, state]
                hits = [(index[g], sign) for g, sign in ranked if g != target][:100]
                cols, signs = zip(*hits)
                matrix.append((observed[:, cols] * signs).mean(axis=1))
            # The three matches and six swaps are averaged separately within each gene.
            grid[i, j] = (3 * np.trace(matrix) - np.sum(matrix)) / 6
    gains = grid.diagonal()
    assert round(gains.mean(), 6) == reported["mean_diagonal_advantage"]
    loo = (gains.sum() - gains) / (n - 1)
    assert round(loo.min(), 6) == reported["loo_robustness"]["min_loo_mean"]["loo_mean"]

    # Move whole three-state prediction sets together. Only the identity of the target changes.
    rng = np.random.default_rng(20261231)
    ids = np.arange(n)
    shuffled = rng.permuted(np.tile(ids, (50_000, 1)), axis=1)
    null = grid[ids, shuffled].mean(axis=1)
    assert round(null.mean(), 6) == 0.033764
    assert round((1 + np.count_nonzero(null >= gains.mean())) / (1 + len(null)), 4) == 0.2058
