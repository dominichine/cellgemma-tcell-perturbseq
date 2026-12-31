"""Public and synthetic tests are network-free. Archive verification is separate."""

import csv
import gzip
import json
from types import SimpleNamespace

import pytest

from tcell_perturb.token_budget import (
    BATCH, LOAD, RATE, SAVE, SHUTDOWN, STARTUP, TOTAL, check_budget, check_rates,
    claim_worker, reserve, stop_and_verify, watchdog,
)
from tcell_perturb.token_scores import compare, freeze, public_plan, replay, validate_batch
from tcell_perturb.token_study import (
    ARMS, DATA, IFN, LIMITS, NATIVE, PUBLIC, RESULTS, STATES, SUPPLEMENTED, draw_groups,
    finish_summary, load_result, prefixes, rank_table, read_pairs, selection,
)


def test_figure_coverage_and_independent_ranks():
    pairs = read_pairs()
    assert len(pairs) == 1278
    rows = rank_table(pairs)
    assert [r["scorable"] for r in rows] == [213] * 3 + [214] * 3 + [212] * 3
    assert [r["top100_rank"] for r in rows] == [213, 212, 1, 214, 213, 184, 212, 211, 141]
    assert [r["top50_rank"] for r in rows] == [213, 212, 1, 214, 213, 185, 212, 211, 196]
    assert [round(r["top100_mean_signed_z"], 3) for r in rows] == [
        -1.976, -1.209, 1.548, -2.317, -1.065, -.255, -1.539, -.938, -.075]
    assert all(r["qc_verified"] == "True" for r in rows if r["target"] in IFN[:2])
    assert pairs[SUPPLEMENTED, "IFNAR2", STATES[-1]]["n_downstream_non_target"] == "16"


def test_invalid_pairs(tmp_path):
    path = tmp_path / "pairs.csv"
    header = "arm,gene,state,top100_mean_signed_z,top50_mean_signed_z,top100_sign_accuracy\n"
    row = "raw_flex,X,Rest,0,1,0.1\n"
    for invalid in (row + row, row.replace(",1,", ",nan,")):
        path.write_text(header + invalid)
        with pytest.raises(ValueError):
            read_pairs(path)


def test_selection_uses_keys_only():
    panel = load_result("study1_prereveal_panel_lock")
    keys = set(read_pairs())
    assert selection(panel, keys) == (*IFN, "BCL10", "MALT1", "CST3", "LTBP4", "MAPK8",
                                     "HDAC2", "NFKB2")
    keys.remove((NATIVE, "CST3", "Rest"))
    with pytest.raises(ValueError):
        selection(panel, keys)


def test_token_counts_and_median():
    rows = [dict(arm=NATIVE, finish_reason=reason, output_tokens=n, down_genes=down)
            for reason, n, down in [("stop", 2, []), ("length", 8, ["X"]), ("length", 8, [])]]
    assert finish_summary(rows, 8) == [dict(arm=NATIVE, generations=3, stop_none=1,
        stop_any=0, length_none=1, length_any=1, no_negative=2, median_tokens_no_negative=5)]
    rows[-1]["output_tokens"] = 7
    with pytest.raises(ValueError):
        finish_summary(rows, 8)


def test_token_boundaries_and_first_sign():
    pieces = {1: "+AAA -B", 2: "BB -AAA", 3: " +BBB"}
    calls = []

    def decode(ids, skip_special_tokens):
        calls.append(ids)
        assert skip_special_tokens
        return "".join(pieces[i] for i in ids)

    def parse(ids, reason):
        return prefixes(ids, reason, SimpleNamespace(decode=decode), {"AAA", "BBB"}, (1, 2, 3))

    a, b, c = parse([1, 2, 3], "length")
    assert calls == [[1], [1, 2], [1, 2, 3]]
    assert a["down_genes"] == [] and a["omitted_tokens"]
    for row in (b, c):
        assert row["up_genes"] == ["AAA"] and row["down_genes"] == ["BBB"]
    assert not c["omitted_tokens"] and c["finish_reason"] == "length"
    early = parse([1], "stop")
    assert all(not p["omitted_tokens"] and p["output_tokens"] == 1 for p in early)
    assert parse([1, 2, 3], "stop")[-1]["finish_reason"] == "stop"


def test_missing_or_duplicate_draws():
    rows = [dict(arm=NATIVE, target_gene="X", culture_condition="Rest", ntc_rank=i,
                 donor_id=i % 4, ntc_guide_id=i) for i in range(8)]
    assert len(draw_groups(rows)) == 1
    for invalid in (rows[:-1], rows + [rows[0]], rows[:-1] + [rows[0]]):
        with pytest.raises(ValueError):
            draw_groups(invalid)


def test_replay_cannot_enter_length_difference():
    def metrics(value):
        return {f"top{k}_{m}": value for k in (50, 100) for m in ("sign_accuracy", "mean_signed_z")}
    old = [dict(up_genes=[], down_genes=["G"])]
    new = [dict(up_genes=["G"], down_genes=[])]
    drift = replay(new, old, metrics(.5), metrics(0))
    assert drift["identical_lists"] == 0 and drift["replay_minus_archived_top100_mean_signed_z"] == .5
    change = compare(metrics(.25), {"G": -1}, ["G"], (metrics(.5), {"G": 1}, ["G"]), 100)
    assert change["delta_mean_signed_z"] == -.25 and change["sign_changes"] == 1
    assert change["depth"] == change["jaccard"] == 1


def ledger(tmp_path, cost=0, checked=100):
    return reserve(tmp_path / "one.json", "one", checked, cost, "test", "image", 2.6244,
                   clock=lambda: 100)


def test_duplicate_submission_and_preemption(tmp_path):
    record = ledger(tmp_path)
    with pytest.raises(FileExistsError):
        ledger(tmp_path)
    claimed = []

    def put(key, value, skip_if_exists):
        assert skip_if_exists
        claimed.append(value)
        return len(claimed) == 1

    store = SimpleNamespace(put=put)
    claim_worker(store, record, 110)
    with pytest.raises(ValueError, match="preemption"):
        claim_worker(store, record, 130)
    assert record["deadline"] == 100 + TOTAL


def test_clock_reservations_and_stall(tmp_path):
    record = ledger(tmp_path)
    watchdog(record, None, 101)
    with pytest.raises(ValueError):
        watchdog(record, None, 100 + STARTUP)
    with pytest.raises(ValueError):
        check_budget(record, 100 + STARTUP, 1, startup=True)
    progress = dict(stage="generate", at=300, run_id="one")
    with pytest.raises(ValueError):
        watchdog(record, progress, 310 + BATCH)
    with pytest.raises(ValueError):
        watchdog(record, dict(progress, run_id="other"), 301)
    for duration in (LOAD + BATCH + SAVE, BATCH + SAVE, SAVE):
        last = record["deadline"] - SHUTDOWN - duration
        check_budget(record, last, duration)
        with pytest.raises(ValueError):
            check_budget(record, last + 1, duration)
    with pytest.raises(ValueError):
        validate_batch(gzip.compress(json.dumps({"records": [{}] * 119}).encode()), 0, {})


def test_reject_before_submission(tmp_path):
    for cost, checked in [(0, 39), (0, 101), (float("nan"), 100), (float("inf"), 100),
                          (-1, 100), (.18, 100)]:
        with pytest.raises(ValueError):
            ledger(tmp_path, cost, checked)
        assert not (tmp_path / "one.json").exists()
    rates = dict(cpu_hour_cost=".0473", gpu_hour_cost_l40s="1.99", mem_gib_hour_cost=".008",
                 egress_gib_cost=".04", volume_storage_gib_month_cost=".09")
    assert check_rates(rates) < RATE * 3600
    for bad in ("nan", "inf", "3.0", "-1"):
        with pytest.raises(ValueError):
            check_rates(dict(rates, gpu_hour_cost_l40s=bad))


def test_shutdown_scoped_and_verified():
    stops = []

    def info(uid):
        return dict(app_id=uid, description="correct",
                    lifecycle=dict(state="stopped" if stops else "ephemeral"))

    with pytest.raises(ValueError):
        stop_and_verify("target", "wrong", info, stops.append, lambda _: [])
    assert stops == []
    stop_and_verify("target", "correct", info, stops.append, lambda _: [], lambda _: None)
    assert stops == ["target"]
    with pytest.raises(RuntimeError):
        stop_and_verify("target", "correct", info, stops.append, lambda _: ["running"], lambda _: None)


def test_historical_archives_and_frozen_tasks():
    if not (DATA / "phase3_eval_predictions.json").is_file():
        pytest.skip("Requires ignored Phase 3 and 4 archives")
    manifest, history, _, _ = freeze()
    tasks = manifest["tasks"]
    assert len(tasks) == len({r["seed"] for r in tasks}) == 480
    assert [t["arm"] for t in tasks[::120]] == list(ARMS) * 2
    assert [t["target_gene"] for t in tasks[::120]] == ["STAT2", "STAT2", "CST3", "CST3"]
    assert len(history) == 60 and manifest["limits"] == list(LIMITS)
    assert json.loads((PUBLIC / "plan.json").read_text()) == public_plan(manifest)
    with (RESULTS / "phase3_finish_reasons.csv").open() as f:
        assert [list(r.values())[1:] for r in csv.DictReader(f)] == [
            ["5280", "4012", "371", "26", "871", "4038", "23.0"],
            ["5280", "382", "513", "3", "4382", "385", "25"]]
    with (RESULTS / "ifn_transcripts.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 24 and all(r["sign"] == "+" and int(r["rank"]) <= 36 for r in rows)
    z = [float(r["measured_z"]) for r in rows]
    assert (min(z), max(z)) == (-11.3652, -2.4008)
