"""Retrospective replay checks for the ten-target study. All computations are local."""

import csv
from itertools import product
import json
from math import isclose, isfinite
from statistics import mean, median

from .cellgemma_serving import compute_run_manifest_sha256, make_task_uid
from .token_scores import freeze, public_plan, validate_batch
from .token_study import (
    ARMS, IFN, ISGS, LIMITS, PRIVATE, PUBLIC, ROOT, STATES, SUPPLEMENTED,
    digest, draw_groups, read_pairs, require, score, write_csv,
)

OUT = PUBLIC / "replay_diagnostic"
SIGNS = ("up_genes", "down_genes")
DEPTHS = (1, 5, 10, 25, 50, 100)
KEY = ("arm", "target", "state")


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def index(rows, fields):
    by_key = {tuple(row[k] for k in fields): row for row in rows}
    require(len(by_key) == len(rows), "Duplicate diagnostic key")
    return by_key


def checked_groups():
    """Check the original locks, then join follow-up batches by complete task identity."""
    manifest, history, _, obs = freeze()
    require(public_plan(manifest) == json.loads((PUBLIC / "plan.json").read_text()), "Plan mismatch")
    require(manifest == json.loads((PRIVATE / "manifest.json").read_text()), "Private manifest mismatch")
    require(json.loads((PRIVATE / "validation.json").read_text())["prompts"] == 480, "Prompt count")
    original = manifest["phase3"]
    require(digest(ROOT / "scripts/modal_step3_eval_infer.py") == original["input_hashes"]["script_sha256"],
            "Original runner changed")
    provenance = json.loads((PUBLIC / "provenance.json").read_text())
    require(provenance["complete"] and provenance["manifest_sha256"] == compute_run_manifest_sha256(manifest)
            and sorted(b["batch"] for b in provenance["batches"]) == list(range(4)), "Incomplete run")
    replayed = {}
    for batch in provenance["batches"]:
        i = batch["batch"]
        path = PRIVATE / f"batch{i}.json.gz"
        require(digest(path) == batch["sha256"], "Checkpoint hash mismatch")
        payload = validate_batch(path.read_bytes(), i, manifest)
        runtime = payload["runtime"]
        packages = {k: runtime[k] for k in ("vllm", "torch", "transformers")}
        require(runtime == batch["runtime"] and compute_run_manifest_sha256(dict(original, packages=packages))
                == manifest["phase3_sha256"], "Historical runtime manifest mismatch")
        for item in payload["records"]:
            record = item["gen_record"]
            uid = make_task_uid(record)
            require(uid not in replayed, "Duplicate replay task")
            replayed[uid] = record
    historical = {make_task_uid(r): r for group, _, _ in history.values() for r in group}
    require(len(historical) == len(replayed) == 480 and historical.keys() == replayed.keys(), "Draw coverage")
    for uid, old in historical.items():
        require(all(old[k] == replayed[uid][k] for k in ("seed", "prompt_sha256", "prompt_tokens")),
                "Draw identity mismatch")
    return history, obs, draw_groups(replayed.values())


def equal_prefix(old, new, depth):
    """Compare ordered parsed lists separately within each sign, retaining short lists."""
    return all(old[k][:depth] == new[k][:depth] for k in SIGNS)


def signed_genes(record):
    return {(k, gene) for k in SIGNS for gene in record[k]}


def agree_until_end(left, right):
    """Allow one entry of length difference and ignore the last shared rank."""
    depth = max(0, min(len(left), len(right)) - 1)
    return abs(len(left) - len(right)) <= 1 and left[:depth] == right[:depth]


def draw_stats(old, record, others):
    new = record["prefixes"][0]
    require(new["limit"] == LIMITS[0], "Unexpected prefix order")
    left, right = signed_genes(old), signed_genes(new)
    exact = all(old[k] == new[k] for k in SIGNS)
    # A deliberately generous bound on disagreements confined to the list ends.
    terminal = all(agree_until_end(old[k], new[k]) for k in SIGNS)
    return dict(
        original=old["finish_reason"], continued=len(record["token_ids"]) > LIMITS[0],
        genes_old=len(left), genes_replay=len(right),
        signed_jaccard=len(left & right) / len(left | right) if left | right else 1.0,
        other5=sum(equal_prefix(old, other, 5) for other in others),
        exact=exact, up_exact=old["up_genes"] == new["up_genes"],
        down_exact=old["down_genes"] == new["down_genes"],
        same_count=old["output_tokens"] == new["output_tokens"], same_set=left == right,
        terminal_only=not exact and terminal,
        **{f"first_{n}": equal_prefix(old, new, n) for n in DEPTHS},
        **{f"first_up_{n}": len(old["up_genes"]) >= n and len(new["up_genes"]) >= n
           and old["up_genes"][:n] == new["up_genes"][:n] for n in DEPTHS},
    )


def draw_summary(arm, draws):
    for kind in ("all", "length", "stop"):
        sub = [r for r in draws if kind == "all" or r["original"] == kind]
        counts = {k: sum(r[k] for r in sub) for k in sub[0]
                  if isinstance(sub[0][k], bool) and k != "continued"}
        yield dict(
            arm=arm, original=kind, n=len(sub), replay_continued=sum(r["continued"] for r in sub),
            other_draw_first5_matches=sum(r["other5"] for r in sub), other_draw_n=7 * len(sub),
            median_original_size=median(r["genes_old"] for r in sub),
            median_replayed_size=median(r["genes_replay"] for r in sub),
            median_signed_jaccard=median(r["signed_jaccard"] for r in sub), **counts,
        )


def compare_pair(left, right):
    a, w0, order0 = left
    b, w1, order1 = right
    original, new = set(order0[:100]), set(order1[:100])
    shared = original & new
    require(original and new, "Empty consensus in replay comparison")
    return dict(old_z=a["top100_mean_signed_z"], new_z=b["top100_mean_signed_z"],
                dz=b["top100_mean_signed_z"] - a["top100_mean_signed_z"],
                pp=100 * (b["top100_sign_accuracy"] - a["top100_sign_accuracy"]),
                shared=len(shared), jaccard=len(shared) / len(original | new),
                flips=sum(w0[g] * w1[g] < 0 for g in shared))


def from_archives():
    history, obs, groups = checked_groups()
    replay = index(read_rows(PUBLIC / "replay.csv"), KEY)
    pairs, summaries = [], []
    for arm in ARMS:
        draws = []
        for key, group in sorted(groups.items()):
            a, gene, state = key
            if a != arm:
                continue
            old, _, b4 = history[key]
            require(list(map(make_task_uid, old)) == list(map(make_task_uid, group)), "Draw order")
            stats = [draw_stats(x, y, [other["prefixes"][0] for k, other in enumerate(group) if k != i])
                     for i, (x, y) in enumerate(zip(old, group, strict=True))]
            require(sum(r["exact"] for r in stats) == int(replay[key]["identical_lists"]), "Replay tally")
            draws.extend(stats)
            z = obs[gene, state]
            historical = score(old, gene, z)
            short, middle, long = [score([r["prefixes"][j] for r in group], gene, z)
                                   for j in range(len(LIMITS))]
            if arm == SUPPLEMENTED and gene in IFN[:2]:
                for _, weights, order in (historical, short, middle, long):
                    require(all(g in order[:100] and weights[g] > 0 and z[g] < 0 for g in ISGS),
                            "IFN sign or membership changed")
            for label, left, right in (("replay", historical, short), ("length", short, long)):
                pairs.append(dict(arm=arm, target=gene, state=state, comparison=label,
                                  b4_z=b4["top100_mean_signed_z"], **compare_pair(left, right)))
        summaries.extend(draw_summary(arm, draws))
    return summaries, pairs


def check_draws(draws, replay, outputs):
    """Cross-check public denominators and totals. Ordered lists require private records."""
    lookup = index(draws, ("arm", "original"))
    require(set(lookup) == set(product(ARMS, ("all", "length", "stop"))), "Draw strata")
    for arm in ARMS:
        total, capped, early = [lookup[arm, kind] for kind in ("all", "length", "stop")]
        matches = sum(int(r["identical_lists"]) for key, r in replay.items() if key[0] == arm)
        continued = sum(int(r["omitted"]) for key, r in outputs.items()
                        if key[0] == arm and key[-1] == "2048")
        require(int(total["n"]) == 240 and int(total["exact"]) == matches
                and int(total["replay_continued"]) == continued, "Public draw totals")
        for field in total:
            if field not in ("arm", "original") and not field.startswith("median_"):
                require(int(total[field]) == int(capped[field]) + int(early[field]), "Reason totals")
        for row in (total, capped, early):
            n = int(row["n"])
            counts = [n, *(int(row[f"first_{k}"]) for k in DEPTHS), int(row["exact"]), 0]
            sizes = [float(row[k]) for k in ("median_original_size", "median_replayed_size")]
            require(all(isfinite(size) and size >= 0 for size in sizes), "Invalid median size")
            require(counts == sorted(counts, reverse=True) and int(row["other_draw_n"]) == 7 * n
                    and 0 <= int(row["other_draw_first5_matches"]) <= 7 * n
                    and 0 <= float(row["median_signed_jaccard"]) <= 1, "Prefix diagnostics")


def summarize(draws, pairs):
    """Verify the two contrasts against the public scores and compute means over pairs."""
    historical = read_pairs()
    replay = index(read_rows(PUBLIC / "replay.csv"), KEY)
    scores = index(read_rows(PUBLIC / "top100.csv"), (*KEY, "limit"))
    outputs = index(read_rows(PUBLIC / "outputs.csv"), (*KEY, "limit"))
    expected = set(product(ARMS, json.loads((PUBLIC / "plan.json").read_text())["genes"], STATES))
    require(set(replay) == expected and len(expected) == 60, "Replay coverage")
    expected_limits = {(*key, str(limit)) for key in expected for limit in LIMITS}
    require(outputs.keys() == scores.keys() == expected_limits, "Prefix coverage")
    check_draws(draws, replay, outputs)
    rows = index(pairs, (*KEY, "comparison"))
    require(set(rows) == {(*key, label) for key in expected for label in ("replay", "length")},
            "Pair coverage")
    for key in expected:
        short, long = scores[(*key, "2048")], scores[(*key, "8192")]
        original = historical[key]
        for label in ("replay", "length"):
            row = rows[(*key, label)]
            left_z, left_acc = ((original["top100_mean_signed_z"], original["top100_sign_accuracy"])
                                if label == "replay" else
                                (float(short["mean_signed_z"]), float(short["sign_accuracy"])))
            right = short if label == "replay" else long
            right_z = float(right["mean_signed_z"])
            checks = dict(old_z=left_z, new_z=right_z, dz=right_z - left_z,
                          pp=100 * (float(right["sign_accuracy"]) - left_acc),
                          b4_z=float(short["b4_mean_signed_z"]))
            recorded = replay[key] if label == "replay" else long
            prefix = "replay_minus_archived_top100_" if label == "replay" else "delta_"
            require(isclose(checks["dz"], float(recorded[prefix + "mean_signed_z"]), abs_tol=1e-9)
                    and isclose(checks["pp"], 100 * float(recorded[prefix + "sign_accuracy"]),
                                abs_tol=1e-9), "Recorded change mismatch")
            if label == "length":
                checks.update(shared=int(long["shared"]), flips=int(long["sign_changes"]),
                              jaccard=float(long["jaccard"]))
            require(all(isfinite(float(row[k])) and isclose(float(row[k]), v, abs_tol=1e-9)
                        for k, v in checks.items()), "Score or pairing mismatch")
            require(0 <= int(row["flips"]) <= int(row["shared"]) <= 100
                    and 0 <= float(row["jaccard"]) <= 1, "Invalid consensus overlap")

    summary = []
    for arm, label in product(ARMS, ("replay", "length")):
        sub = [r for r in pairs if r["arm"] == arm and r["comparison"] == label]
        summary.append(dict(
            arm=arm, comparison=label, pairs=len(sub),
            same_z_sign=sum(float(r["old_z"]) * float(r["new_z"]) > 0 for r in sub),
            b4_winner_changes=sum((float(r["old_z"]) - float(r["b4_z"])) *
                                  (float(r["new_z"]) - float(r["b4_z"])) < 0 for r in sub),
            shared=sum(int(r["shared"]) for r in sub), flips=sum(int(r["flips"]) for r in sub),
            mean_shared=mean(int(r["shared"]) for r in sub),
            mean_jaccard=mean(float(r["jaccard"]) for r in sub),
            mean_dz=mean(float(r["dz"]) for r in sub), mean_abs_dz=mean(abs(float(r["dz"])) for r in sub),
            mean_pp=mean(float(r["pp"]) for r in sub), mean_abs_pp=mean(abs(float(r["pp"])) for r in sub),
        ))
    return summary


def reproduce(use_archives=False, output=OUT):
    if use_archives:
        draws, pairs = from_archives()
    else:
        draws = read_rows(OUT / "draw_summary.csv")
        pairs = read_rows(OUT / "pair_comparisons.csv")
    summary = summarize(draws, pairs)
    if use_archives:
        write_csv(output / "draw_summary.csv", draws)
        write_csv(output / "pair_comparisons.csv", pairs)
    write_csv(output / "comparison_summary.csv", summary)
