"""Post hoc analysis only. The public ranks need just the Phase 4 CSV."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

from .cellgemma_serving import (
    ParsedResidualOutput, compute_run_manifest_sha256, derive_task_seed, make_task_uid,
    parse_and_deduplicate_genes,
)

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"
PUBLIC = RESULTS / "token_sensitivity"
DATA = ROOT / "data" / "processed"
PRIVATE = DATA / "token_sensitivity"
ARMS = NATIVE, SUPPLEMENTED = ("raw_flex", "flex_rescue_10x3p")
STATES = ("Rest", "Stim8hr", "Stim48hr")
IFN = ("STAT2", "IFNAR2", "IRF2")
ISGS = ("IFI44L", "MX1", "IFI6", "XAF1")
NAMED = IFN + ("BCL10", "MALT1")
LIMITS = (2048, 4096, 8192)
IDENTITY = ("arm", "target_gene", "culture_condition", "donor_id", "ntc_guide_id",
            "ntc_rank", "repeat_idx", "prompt_regime")
PAIR_FILE = RESULTS / "phase4_per_pair_scores.csv"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_csv(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_pairs(path=PAIR_FILE):
    pairs = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            arm, gene, state = key = row["arm"], row["gene"], row["state"]
            require(arm in ARMS and state in STATES and gene and key not in pairs,
                    "Invalid or duplicate arm/gene/state")
            for col in ("top100_mean_signed_z", "top50_mean_signed_z", "top100_sign_accuracy"):
                row[col] = float(row[col])
                require(math.isfinite(row[col]), f"Nonfinite {col}")
            pairs[key] = row
    return pairs


def rank_table(pairs):
    table = []
    for state in STATES:
        rows = {g: row for (a, g, s), row in pairs.items() if a == SUPPLEMENTED and s == state}
        ranks = {}
        for k in (100, 50):
            order = sorted(rows, key=lambda g: (-rows[g][f"top{k}_mean_signed_z"], g))
            ranks[k] = {g: i for i, g in enumerate(order, 1)}
        for gene in IFN:
            r = rows[gene]
            table.append(dict(state=state, target=gene, scorable=len(rows),
                              top100_mean_signed_z=r["top100_mean_signed_z"],
                              top100_rank=ranks[100][gene],
                              top50_mean_signed_z=r["top50_mean_signed_z"],
                              top50_rank=ranks[50][gene],
                              top100_sign_accuracy=r["top100_sign_accuracy"],
                              qc_verified=r["qc_verified"]))
    return table


def selection(panel, pairs):
    """Choose by availability and expression only. Keys suffice for the second argument."""
    eligible = [(float(r["ntc_mean_log1p"]), r["gene"]) for r in panel["records"]
                if r["split"] == "eval" and all((a, r["gene"], s) in pairs
                                               for a in ARMS for s in STATES)]
    require(len({g for _, g in eligible}) == len(eligible) == 212 and
            all(math.isfinite(x) for x, _ in eligible), "Complete panel mismatch")
    pool = sorted((x, g) for x, g in eligible if g not in NAMED)
    require(len(pool) == 207, "Comparator denominator")
    controls = tuple(pool[len(pool) * p // 10][1] for p in (1, 3, 5, 7, 9))
    require(controls == ("CST3", "LTBP4", "MAPK8", "HDAC2", "NFKB2"), "Comparator mismatch")
    return NAMED + controls


def load_result(name):
    return json.loads((RESULTS / f"{name}.json").read_text())


def archives():
    panel = load_result("study1_prereveal_panel_lock")
    lock = load_result("phase3_eval_predictions_lock")
    base = load_result("phase3_baselines_lock")
    audit = load_result("phase4_unblinding_audit")
    fields = ("seed", "states_used_for_ntc_expression", "excluded_from_eval_genes",
              "eval_exclusion_replacements", "n_total", "n_dev", "n_eval", "records")
    require(compute_run_manifest_sha256({k: panel[k] for k in fields}) == panel["panel_sha256"]
            == lock["input_hashes"]["panel_sha256"] == base["panel_sha256"]
            == audit["panel_sha256"], "Panel lock mismatch")
    require(lock["predictions_sha256"] == audit["verified_predictions_sha256"] and
            base["locked_baselines_sha256"] == audit["verified_baselines_sha256"],
            "Unblinding chain mismatch")
    hashes = {"phase3_eval_predictions": lock["predictions_sha256"],
              "phase3_locked_baselines": base["locked_baselines_sha256"],
              "eval220_de_outcomes": audit["eval220_de_outcomes_sha256"]}
    paths = [DATA / f"{name}.json" for name in hashes]
    for path in paths:
        require(digest(path) == hashes[path.stem], f"Bad archive hash for {path.name}")
    pred, baselines, outcomes = (json.loads(p.read_bytes()) for p in paths)
    require(pred["run_manifest_sha256"] == lock["run_manifest_sha256"], "Prediction manifest")
    measured = outcomes["de_measured_genes"]
    b4 = baselines["B4_dev20_generic_mean_by_state"]
    require(len(measured) == len(set(measured)) == 10282, "Measured universe")
    for state in STATES:
        require(b4[state].keys() == set(measured) and all(map(math.isfinite, b4[state].values())),
                "Invalid B4 vector")
    obs = {}
    for row in outcomes["eval_outcomes"].values():
        key = row["target_gene"], row["culture_condition"]
        z = row["zscore_vec"]
        require(key not in obs and len(z) == len(measured) and all(map(math.isfinite, z)),
                "Invalid observed vector")
        obs[key] = dict(zip(measured, z))
    return panel, lock, hashes, pred["generation_records"], b4, obs


def finish_summary(records, cap=2048):
    counts, empty = defaultdict(Counter), defaultdict(list)
    for r in records:
        arm, reason, n = r["arm"], r["finish_reason"], r["output_tokens"]
        require(arm in ARMS and type(n) is int and 0 <= n <= cap and
                ((reason == "stop" and n < cap) or (reason == "length" and n == cap)),
                "Phase 3 reason/token mismatch")
        absent = not r["down_genes"]
        counts[arm][reason, absent] += 1
        if absent:
            empty[arm].append(n)
    return [dict(arm=a, generations=sum(c.values()), stop_none=c["stop", True],
                 stop_any=c["stop", False], length_none=c["length", True],
                 length_any=c["length", False], no_negative=len(empty[a]),
                 median_tokens_no_negative=median(empty[a]) if empty[a] else None)
            for a in ARMS if (c := counts.get(a))]


def draw_groups(records):
    groups = defaultdict(list)
    for r in records:
        groups[r["arm"], r["target_gene"], r["culture_condition"]].append(r)
    for group in groups.values():
        group.sort(key=lambda r: r["ntc_rank"])
        require([r["ntc_rank"] for r in group] == list(range(8)) and
                sorted(Counter(r["donor_id"] for r in group).values()) == [2] * 4 and
                len({(r["donor_id"], r["ntc_guide_id"]) for r in group}) == 8,
                "Missing, imbalanced or duplicate draws")
    return groups


def build_tasks(genes, records, lock):
    groups = draw_groups(records)
    tasks = []
    for block in (genes[:5], genes[5:]):
        for arm in ARMS:
            for gene in block:
                for state in STATES:
                    for r, ntc in zip(groups[arm, gene, state], lock["chosen_ntcs_by_state"][state],
                                      strict=True):
                        identity = {k: r[k] for k in IDENTITY}
                        seed = derive_task_seed(base_seed=20261231, **identity)
                        require(r["prompt_regime"] == "jurkat_global" and r["repeat_idx"] == 0
                                and r["donor_id"] == ntc["donor_id"]
                                and r["ntc_guide_id"] == ntc["guide_id"] and r["seed"] == seed,
                                "Archived identity or seed mismatch")
                        tasks.append({**identity, "seed": seed, "prompt_sha256": r["prompt_sha256"],
                                      "prompt_tokens": r["prompt_tokens"]})
    require(len(tasks) == len(set(map(make_task_uid, tasks))) == len({t["seed"] for t in tasks})
            == len({t["prompt_sha256"] for t in tasks}) == 480, "Task collision or count")
    require(max(t["prompt_tokens"] for t in tasks) == 4824, "Prompt lengths changed")
    return tasks


def prefixes(ids, reason, tokenizer, vocabulary, limits=LIMITS):
    require(reason in ("length", "stop") and len(ids) <= limits[-1] and
            (reason == "stop" or len(ids) == limits[-1]), "Invalid completion length")
    rows = []
    for limit in limits:
        text = tokenizer.decode(ids[:limit], skip_special_tokens=True).strip()
        parsed = parse_and_deduplicate_genes(text, vocabulary, conflict_policy="first_wins")
        rows.append(dict(limit=limit, output_tokens=min(len(ids), limit),
                         omitted_tokens=len(ids) > limit, finish_reason=reason,
                         up_genes=list(parsed.up_genes), down_genes=list(parsed.down_genes)))
    return rows


def score(group, gene, z):
    from .scoring import aggregate_stage1_consensus, score_downstream_recovery
    require(len(group) == 8, "Incomplete draw group")
    parsed = [ParsedResidualOutput(tuple(r["up_genes"]), tuple(r["down_genes"]),
                                   0, 0, (), 0, len(r["up_genes"]) + len(r["down_genes"]))
              for r in group]
    weights = aggregate_stage1_consensus(parsed, gene, measured_genes=set(z))["consensus_scores"]
    metrics = score_downstream_recovery(weights, z, gene, compute_spearman=False)
    order = sorted((g for g, w in weights.items() if g in z and g != gene and abs(w) > 1e-12),
                   key=lambda g: (-abs(weights[g]), g))
    return metrics, weights, order


def transcripts(gene, state, weights, order, z):
    for g in ISGS:
        w = weights.get(g)
        rank = order.index(g) + 1 if g in order else None
        sign = "missing" if w is None else "zero" if not rank else "+" if w > 0 else "-"
        yield dict(target=gene, state=state, transcript=g, rank=rank, signed_weight=w,
                   sign=sign, measured_z=z[g], agreement=w * z[g] > 0 if rank else None,
                   in_top100=bool(rank and rank <= 100))
