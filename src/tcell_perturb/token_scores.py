"""Freeze offline inputs and score only validated complete paired trajectories."""

import gzip
import json
from math import isfinite
from statistics import mean

from .cellgemma_serving import (
    CELLGEMMA_PINNED_SHA, CELLGEMMA_REPO_ID, compute_run_manifest_sha256,
    validate_checkpoint_record,
)
from .scoring import score_downstream_recovery
from .token_budget import POLICY, save_json
from .token_study import (
    ARMS, IFN, LIMITS, NAMED, PAIR_FILE, PRIVATE, PUBLIC, ROOT, SUPPLEMENTED,
    archives, build_tasks, digest, draw_groups, finish_summary, read_pairs, require,
    score, selection, transcripts, write_csv,
)


def freeze():
    panel, lock, hashes, records, b4, obs = archives()
    pairs = read_pairs()
    genes = selection(panel, pairs.keys())
    tasks = build_tasks(genes, records, lock)
    selected = [r for r in records if r["target_gene"] in genes]
    counts = finish_summary(selected)
    require([(r["generations"], r["length_any"] + r["length_none"], r["no_negative"])
             for r in counts] == [(240, 45, 174), (240, 199, 22)], "Historical subset mismatch")
    history = {}
    for key, group in draw_groups(selected).items():
        _, g, s = key
        metrics, _, _ = score(group, g, obs[g, s])
        for col in ("top100_mean_signed_z", "top50_mean_signed_z", "top100_sign_accuracy"):
            require(abs(metrics[col] - pairs[key][col]) < 1e-10, "Historical score drift")
        baseline = score_downstream_recovery(b4[s], obs[g, s], g, compute_spearman=False)
        require(all(isfinite(baseline[f"top{k}_{m}"]) for k in (50, 100)
                    for m in ("mean_signed_z", "sign_accuracy")), "Unscorable B4")
        history[key] = (group, metrics, baseline)
    require(len(history) == 60, "Missing historical groups")
    old = {k: lock[k] for k in ("model_repo", "model_pinned_sha", "input_hashes", "arms",
                                "states", "n_ntc_per_state")}
    old.update(phase="phase3_eval_locked_inference", sampling=lock["sampling_config"])
    require(old["model_repo"] == CELLGEMMA_REPO_ID and old["model_pinned_sha"] == CELLGEMMA_PINNED_SHA
            and old["sampling"] == dict(base_seed=20261231, temperature=.7, top_k=-1, top_p=1.,
                                        stop_token_ids=[1, 106], max_tokens=2048), "Model or sampling")
    files = [*sorted((ROOT / "src/tcell_perturb").glob("token_*.py")),
             ROOT / "src/tcell_perturb/cellgemma_serving.py", ROOT / "src/tcell_perturb/scoring.py",
             ROOT / "scripts/run_token_sensitivity.py", ROOT / "scripts/score_token_sensitivity.py"]
    manifest = dict(phase3=old, phase3_sha256=lock["run_manifest_sha256"], archives=hashes,
                    pair_sha256=digest(PAIR_FILE), policy=POLICY, tasks=tasks, genes=list(genes),
                    limits=list(LIMITS), primary="supplemented 8192 minus 2048 STAT2 and IFNAR2",
                    code={str(p.relative_to(ROOT)): digest(p) for p in files})
    return manifest, history, pairs, obs


def public_plan(manifest):
    return {**{k: v for k, v in manifest.items() if k != "tasks"},
            "manifest_sha256": compute_run_manifest_sha256(manifest),
            "prompts": len(manifest["tasks"]), "max_input": max(t["prompt_tokens"]
                                                               for t in manifest["tasks"])}


def validate_batch(blob, batch, manifest):
    payload = json.loads(gzip.decompress(blob))
    records = payload["records"]
    require(0 <= batch < 4 and len(records) == 120, "Incomplete batch")
    sha = compute_run_manifest_sha256(manifest)
    for i, item in enumerate(records):
        t = manifest["tasks"][120 * batch + i]
        validate_checkpoint_record(item, expected_manifest_sha=sha, expected_task=t)
        r = item["gen_record"]
        ids, reason = r["token_ids"], r["finish_reason"]
        require(r["prompt_tokens"] == t["prompt_tokens"] and reason in ("stop", "length")
                and len(ids) <= 8192 and (reason == "stop" or len(ids) == 8192)
                and all(type(n) is int and n >= 0 for n in ids), "Invalid generated IDs")
        for limit, p in zip(LIMITS, r["prefixes"], strict=True):
            symbols = p["up_genes"] + p["down_genes"]
            require(p["limit"] == limit and p["output_tokens"] == min(len(ids), limit)
                    and p["omitted_tokens"] == (len(ids) > limit) and p["finish_reason"] == reason
                    and len(set(symbols)) == len(symbols), "Invalid prefix")
            if len(ids) <= limit:
                require(all(p[k] == r["prefixes"][-1][k] for k in ("up_genes", "down_genes")),
                        "Natural stop changed")
    return payload


def delta(new, old):
    return None if new is None or old is None else new - old


def compare(metrics, weights, order, ref, k):
    """Only the new trajectory at 2,048 may be the reference for length effects."""
    short, w0, order0 = ref
    a, b = set(order[:k]), set(order0[:k])
    shared = a & b
    result = dict(depth=len(a), shared=len(shared),
                  jaccard=len(shared) / len(a | b) if a | b else None,
                  sign_changes=sum(weights[g] * w0[g] < 0 for g in shared))
    for m in ("mean_signed_z", "sign_accuracy"):
        col = f"top{k}_{m}"
        result[m] = metrics[col]
        result["delta_" + m] = delta(metrics[col], short[col])
    return result


def replay(rows, original, metrics, historical):
    result = dict(draws=len(rows), identical_lists=sum(
        all(r[k] == o[k] for k in ("up_genes", "down_genes"))
        for r, o in zip(rows, original, strict=True)))
    for k in (100, 50):
        for m in ("mean_signed_z", "sign_accuracy"):
            col = f"top{k}_{m}"
            result["archived_" + col] = historical[col]
            result["replay_minus_archived_" + col] = delta(metrics[col], historical[col])
    return result


def summarize(records, history, pairs, obs):
    tables = {name: [] for name in ("top100", "top50", "replay", "isgs", "outputs")}
    for key, records8 in draw_groups(records).items():
        arm, g, state = key
        z = obs[g, state]
        original, historical, b4 = history[key]
        pair = pairs[key]
        label = dict(arm=arm, target=g, state=state, block="named" if g in NAMED else "expression",
                     qc_verified=pair["qc_verified"], non_target_de=int(pair["n_downstream_non_target"]),
                     active=int(pair["n_downstream_non_target"]) >= 20)
        for j, limit in enumerate(LIMITS):
            rows = [r["prefixes"][j] for r in records8]
            current = score(rows, g, z)
            metrics, weights, order = current
            if j == 0:
                short, ref = rows, current
                tables["replay"].append({**label, **replay(rows, original, metrics, historical)})
            omitted = sum(r["omitted_tokens"] for r in rows)
            final_length = sum(r["finish_reason"] == "length" and not r["omitted_tokens"] for r in rows)
            tables["outputs"].append(dict(
                **label, limit=limit, draws=len(rows), omitted=omitted, final_length=final_length,
                stopped=len(rows) - omitted - final_length, mean_tokens=mean(r["output_tokens"] for r in rows),
                mean_parsed=mean(len(r["up_genes"]) + len(r["down_genes"]) for r in rows),
                no_negative=sum(not r["down_genes"] for r in rows),
                acquired_negative=sum(not s["down_genes"] and bool(r["down_genes"])
                                      for s, r in zip(short, rows)),
                on_target_negative=sum(g in r["down_genes"] for r in rows)))
            for k in (100, 50):
                tables[f"top{k}"].append(dict(
                    **label, limit=limit, **compare(metrics, weights, order, ref, k),
                    b4_mean_signed_z=b4[f"top{k}_mean_signed_z"],
                    b4_sign_accuracy=b4[f"top{k}_sign_accuracy"]))
            if arm == SUPPLEMENTED and g in IFN[:2]:
                tables["isgs"].extend(dict(limit=limit, **r) for r in
                                      transcripts(g, state, weights, order, z))
    require(len(tables["top100"]) * 8 == len(records) * 3, "Consensus coverage")
    return tables


def score_checkpoints():
    manifest, history, pairs, obs = freeze()
    require(public_plan(manifest) == json.loads((PUBLIC / "plan.json").read_text()),
            "Frozen plan mismatch")
    records, batches = [], []
    for i in range(4):
        path = PRIVATE / f"batch{i}.json.gz"
        if not path.exists():
            continue
        payload = validate_batch(path.read_bytes(), i, manifest)
        records.extend(r["gen_record"] for r in payload["records"])
        batches.append(dict(batch=i, sha256=digest(path), runtime=payload["runtime"],
                            generation_seconds=payload["generation_seconds"]))
    require(records, "No complete checkpoints")
    tables = summarize(records, history, pairs, obs)
    for name, rows in tables.items():
        if rows:
            write_csv(PUBLIC / f"{name}.csv", rows)
    counts = dict(generations=len(records), prefixes=3 * len(records),
                  consensus=len(tables["top100"]), complete=len(records) == 480)
    save_json(PUBLIC / "provenance.json", dict(**counts, batches=batches,
              manifest_sha256=compute_run_manifest_sha256(manifest)))
    print(counts)
