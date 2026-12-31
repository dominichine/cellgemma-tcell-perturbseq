"""Verify the derived tables and reproduce aggregate comparisons without private inputs."""

from collections import defaultdict
from csv import DictReader
from itertools import product
import json
from math import isclose, isfinite
from statistics import mean

from tcell_perturb.token_study import (
    ARMS, IFN, ISGS, LIMITS, NAMED, PUBLIC, STATES, SUPPLEMENTED, read_pairs, require, write_csv,
)


def read(name, fields):
    index = {}
    with (PUBLIC / f"{name}.csv").open(newline="") as stream:
        for row in DictReader(stream):
            key = tuple(row[field] for field in fields)
            require(key not in index, f"Duplicate key in {name}")
            index[key] = row
    return index


def average(rows, field):
    values = [float(r[field]) for r in rows if r[field] != ""]
    require(all(map(isfinite, values)), f"Nonfinite {field}")
    return mean(values) if values else None


def check_score(row, ref, k):
    depth, shared = int(row["depth"]), int(row["shared"])
    union = depth + int(ref["depth"]) - shared
    require(0 <= int(row["sign_changes"]) <= shared <= min(depth, int(ref["depth"])) <= k
            and depth <= k, "Depth or intersection")
    if union:
        require(isclose(float(row["jaccard"]), shared / union), "Set overlap")
    else:
        require(row["jaccard"] == "", "Undefined overlap")
    for field in ("mean_signed_z", "sign_accuracy"):
        require(row["b4_" + field] == ref["b4_" + field], "B4 changed")
        diff = row["delta_" + field]
        if row[field] and ref[field]:
            require(isclose(float(row[field]) - float(ref[field]), float(diff), abs_tol=1e-12),
                    "Wrong pairing")
        else:
            require(diff == "", "Undefined delta")


def main():
    public = read_pairs()
    plan = json.loads((PUBLIC / "plan.json").read_text())
    provenance = json.loads((PUBLIC / "provenance.json").read_text())
    require(provenance["manifest_sha256"] == plan["manifest_sha256"], "Plan mismatch")
    keys = ("arm", "target", "state", "limit")
    outputs = read("outputs", keys)
    scores = {k: read(f"top{k}", keys) for k in (100, 50)}
    replay = read("replay", keys[:3])
    expected = set()
    for batch in provenance["batches"]:
        block, arm = divmod(batch["batch"], 2)
        expected.update(product([ARMS[arm]], plan["genes"][block*5:block*5+5], STATES))
    require(expected == replay.keys() and provenance["generations"] == len(expected) * 8,
            "Replay coverage")
    all_keys = {(*key, str(limit)) for key in expected for limit in LIMITS}
    require(outputs.keys() == scores[100].keys() == scores[50].keys() == all_keys
            and len(outputs) == provenance["consensus"] == provenance["prefixes"] // 8,
            "Unequal tables")
    groups = defaultdict(list)
    for key in sorted(outputs):
        arm, gene, state, limit = key
        short = arm, gene, state, "2048"
        row = outputs[key]
        historic = public[key[:3]]
        require(int(row["draws"]) == 8 == sum(int(row[f]) for f in ("omitted", "final_length", "stopped"))
                and int(row["acquired_negative"]) <= int(outputs[short]["no_negative"])
                and 0 <= float(row["mean_tokens"]) <= int(limit), "Draw accounting")
        require(row["qc_verified"] == historic["qc_verified"] and
                row["non_target_de"] == historic["n_downstream_non_target"], "QC or activity")
        require(row["block"] == ("named" if gene in NAMED else "expression"), "Wrong block")
        for k, index in scores.items():
            check_score(index[key], index[short], k)
            col = f"top{k}_mean_signed_z"
            base = replay[key[:3]]
            require(isclose(float(base["archived_" + col]), historic[col], abs_tol=1e-10),
                    "Replay history")
            if index[short]["mean_signed_z"]:
                require(isclose(float(index[short]["mean_signed_z"]) - historic[col],
                                float(base["replay_minus_archived_" + col]), abs_tol=1e-10),
                        "Replay delta")
        for block in ("all", row["block"]):
            groups[arm, block, limit].append(key)
    rows = []
    for (arm, block, limit), group in sorted(groups.items()):
        draws = [outputs[key] for key in group]
        totals = {col: sum(int(d[col]) for d in draws) for col in (
            "draws", "omitted", "final_length", "stopped", "no_negative",
            "acquired_negative", "on_target_negative")}
        for k, index in scores.items():
            sub = [index[key] for key in group]
            metrics = {col: average(sub, col) for col in (
                "mean_signed_z", "sign_accuracy", "delta_mean_signed_z", "delta_sign_accuracy",
                "b4_mean_signed_z", "b4_sign_accuracy", "jaccard")}
            rows.append(dict(arm=arm, block=block, limit=limit, k=k, pairs=len(sub), **totals,
                             mean_tokens=average(draws, "mean_tokens"),
                             mean_parsed=average(draws, "mean_parsed"),
                             min_depth=min(int(r["depth"]) for r in sub),
                             scored_z=sum(bool(r["mean_signed_z"]) for r in sub),
                             scored_sign=sum(bool(r["sign_accuracy"]) for r in sub),
                             shared=sum(int(r["shared"]) for r in sub),
                             sign_changes=sum(int(r["sign_changes"]) for r in sub), **metrics))
    if (SUPPLEMENTED, IFN[0], STATES[0]) in expected:
        isgs = read("isgs", ("target", "state", "transcript", "limit"))
        require(isgs.keys() == set(product(IFN[:2], STATES, ISGS, map(str, LIMITS))),
                "Incomplete ISG denominator")
        for (gene, state, symbol, limit), row in isgs.items():
            require(row["measured_z"] == isgs[gene, state, symbol, "2048"]["measured_z"]
                    and float(row["measured_z"]) < 0, "Observed z drift")
            inside = bool(row["rank"] and 1 <= int(row["rank"]) <= 100)
            require(row["in_top100"] == str(inside), "Top-100 flag")
    write_csv(PUBLIC / "summary.csv", rows)
    print("Verified", len(outputs), "paired score rows at each scoring depth")


if __name__ == "__main__":
    main()
