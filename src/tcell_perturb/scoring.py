"""Stage-1 decoder-free scoring for Study 1 (GSE314342 primary human CD4+ T-cell Perturb-seq).

Key scientific & reliability invariants:
  1. Strict cis-target exclusion: the knocked-down target gene is ALWAYS excluded from
     downstream recovery metrics (on-target `-TARGET` recall is returned separately).
  2. Strict `np.isfinite` validation on all numeric vectors before scoring.
  3. Exact deterministic Stage-1 replicate aggregation (`1 / log2(rank + 2)` + replicate
     consistency Z-score), Top-K signed DESeq2 z-score contrast, sign accuracy, weighted
     signed rank correlation, directional enrichment (NES-like normalized signed enrichment),
     cross-state diagonal switching specificity, and activity / hallucination AUROC.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import spearmanr, wilcoxon

from .cellgemma_serving import ParsedResidualOutput


def aggregate_stage1_consensus(
    parsed_runs: Sequence[ParsedResidualOutput],
    target_gene: str,
    string_neighbors: set[str] | frozenset[str] = frozenset(),
    measured_genes: set[str] | frozenset[str] | None = None,
) -> dict[str, Any]:
    """Aggregate `M` Stage-1 replicate outputs into a continuous rank-weighted consensus score.

    For each gene `g` emitted in run `m` at zero-based sign-specific rank `r`:
      `signed_weight[m, g] = (+1 or -1) / log2(r + 2)` (0 if omitted in run `m`).
    Returns:
      - `consensus_scores`: dict[gene -> mean signed weight across M runs] (cis target EXCLUDED)
      - `consistency_z`: dict[gene -> mean / (std/sqrt(M) + 1e-6)] (CellGemma §M.4.1 style)
      - `on_target_down_rate`: fraction of runs predicting `-TARGET`
      - `on_target_up_rate`: fraction of runs predicting `+TARGET`
      - `mean_n_up`, `mean_n_down`, `mean_total_degs`, `string_neighbor_hit_rate`
    """
    m = len(parsed_runs)
    if m == 0:
        raise ValueError("parsed_runs must be non-empty.")
    target_up = target_gene.strip().upper()
    nbrs = {g.upper() for g in string_neighbors} - {target_up}
    meas_up = {g.upper() for g in measured_genes} if measured_genes is not None else None

    per_gene_vals: dict[str, list[float]] = {}
    on_down = 0
    on_up = 0
    n_ups: list[int] = []
    n_downs: list[int] = []
    n_meas_non_cis: list[int] = []
    nbr_fracs: list[float] = []

    for run_idx, parsed in enumerate(parsed_runs):
        n_ups.append(len(parsed.up_genes))
        n_downs.append(len(parsed.down_genes))
        emitted_non_cis: set[str] = set()

        for rank, g in enumerate(parsed.up_genes):
            gu = g.upper()
            if gu == target_up:
                on_up += 1
                continue
            emitted_non_cis.add(gu)
            arr = per_gene_vals.setdefault(gu, [0.0] * m)
            arr[run_idx] = 1.0 / math.log2(rank + 2.0)

        for rank, g in enumerate(parsed.down_genes):
            gu = g.upper()
            if gu == target_up:
                on_down += 1
                continue
            emitted_non_cis.add(gu)
            arr = per_gene_vals.setdefault(gu, [0.0] * m)
            arr[run_idx] = -1.0 / math.log2(rank + 2.0)

        if meas_up is not None:
            n_meas_non_cis.append(len(emitted_non_cis & meas_up))
        else:
            n_meas_non_cis.append(len(emitted_non_cis))

        if nbrs:
            nbr_fracs.append(len(emitted_non_cis & nbrs) / len(nbrs))

    consensus: dict[str, float] = {}
    consistency_z: dict[str, float] = {}
    for g, vals in per_gene_vals.items():
        a = np.asarray(vals, dtype=np.float64)
        mean_v = float(a.mean())
        consensus[g] = mean_v
        if m > 1:
            se = float(a.std(ddof=1) / math.sqrt(m))
            consistency_z[g] = float(mean_v / (se + 1e-6))
        else:
            consistency_z[g] = mean_v

    return {
        "target_gene": target_up,
        "n_replicates": m,
        "consensus_scores": consensus,
        "consistency_z": consistency_z,
        "on_target_down_rate": on_down / m,
        "on_target_up_rate": on_up / m,
        "mean_n_up": float(np.mean(n_ups)),
        "mean_n_down": float(np.mean(n_downs)),
        "mean_total_degs": float(np.mean([u + d for u, d in zip(n_ups, n_downs)])),
        "mean_measured_non_target_degs": float(np.mean(n_meas_non_cis)),
        "n_unique_consensus_genes": len(consensus),
        "string_neighbor_recall": float(np.mean(nbr_fracs)) if nbr_fracs else None,
    }


def _weighted_signed_enrichment(
    pred_scores: Mapping[str, float],
    obs_zscores: Mapping[str, float],
    target_gene: str,
) -> float | None:
    """Normalized signed enrichment dot-product in [-1, 1] excluding cis target gene."""
    target_up = target_gene.strip().upper()
    shared = [g for g in pred_scores if g != target_up and g in obs_zscores]
    if not shared:
        return None
    p = np.array([float(pred_scores[g]) for g in shared], dtype=np.float64)
    z = np.array([float(obs_zscores[g]) for g in shared], dtype=np.float64)
    if not (np.all(np.isfinite(p)) and np.all(np.isfinite(z))):
        raise ValueError("Non-finite prediction or observed DESeq2 z-score encountered.")
    denom = float(np.sum(np.abs(p) * np.abs(z)))
    if denom <= 1e-12:
        return 0.0
    return float(np.sum(p * z) / denom)


def score_downstream_recovery(
    pred_scores: Mapping[str, float],
    obs_zscores: Mapping[str, float],
    target_gene: str,
    *,
    top_k_values: Sequence[int] = (50, 100),
    obs_sig_genes: set[str] | frozenset[str] | None = None,
) -> dict[str, Any]:
    """Score one `(target_gene, state)` prediction against observed DESeq2 z-scores (cis excluded)."""
    target_up = target_gene.strip().upper()
    # Strictly filter out cis target gene AND verify finiteness of all observed scores
    obs_clean: dict[str, float] = {}
    for g, v in obs_zscores.items():
        gu = g.upper()
        if gu == target_up:
            continue
        vf = float(v)
        if not math.isfinite(vf):
            raise ValueError(f"Non-finite observed DESeq2 z-score for gene '{gu}' under target '{target_up}'.")
        obs_clean[gu] = vf

    pred_clean: dict[str, float] = {}
    for g, v in pred_scores.items():
        gu = g.upper()
        if gu == target_up or gu not in obs_clean:
            continue
        vf = float(v)
        if not math.isfinite(vf):
            raise ValueError(f"Non-finite predicted score for gene '{gu}' under target '{target_up}'.")
        if abs(vf) > 1e-12:
            pred_clean[gu] = vf

    # Rank predicted up and predicted down genes strictly by magnitude within the measured universe
    ranked_all = sorted(pred_clean.items(), key=lambda kv: (-abs(kv[1]), kv[0]))
    ranked_up = sorted([(g, s) for g, s in pred_clean.items() if s > 0.0], key=lambda kv: (-kv[1], kv[0]))
    ranked_down = sorted([(g, s) for g, s in pred_clean.items() if s < 0.0], key=lambda kv: (kv[1], kv[0]))

    out: dict[str, Any] = {
        "target_gene": target_up,
        "cis_excluded": True,
        "n_measured_universe": len(obs_clean),
        "n_pred_in_universe": len(pred_clean),
        "n_pred_up_in_universe": len(ranked_up),
        "n_pred_down_in_universe": len(ranked_down),
        "weighted_signed_enrichment": _weighted_signed_enrichment(pred_clean, obs_clean, target_up),
    }

    # Full-universe Spearman on all measured genes (unpredicted genes = 0.0)
    universe_genes = sorted(obs_clean.keys())
    p_vec = np.array([pred_clean.get(g, 0.0) for g in universe_genes], dtype=np.float64)
    z_vec = np.array([obs_clean[g] for g in universe_genes], dtype=np.float64)
    if np.allclose(p_vec, p_vec[0]) or np.allclose(z_vec, z_vec[0]):
        out["universe_spearman_rho"] = None
    else:
        rho = float(spearmanr(p_vec, z_vec).statistic)
        out["universe_spearman_rho"] = rho if math.isfinite(rho) else None

    for k in top_k_values:
        top_k_items = ranked_all[:k]
        half_k = max(1, k // 2)
        top_up_k = ranked_up[:half_k]
        top_down_k = ranked_down[:half_k]

        if top_k_items:
            nz = [(s, obs_clean[g]) for g, s in top_k_items if abs(obs_clean[g]) > 1e-12]
            sign_acc = (
                sum(1 for s, z in nz if (s > 0 and z > 0) or (s < 0 and z < 0)) / len(nz)
                if nz
                else None
            )
            mean_signed_z = float(np.mean([math.copysign(1.0, s) * obs_clean[g] for g, s in top_k_items]))
        else:
            sign_acc = None
            mean_signed_z = None

        z_up = float(np.mean([obs_clean[g] for g, _ in top_up_k])) if top_up_k else 0.0
        z_dn = float(np.mean([obs_clean[g] for g, _ in top_down_k])) if top_down_k else 0.0
        both_sides = bool(top_up_k and top_down_k)
        z_contrast = (z_up - z_dn) if (top_up_k or top_down_k) else None
        z_contrast_both_sides = (z_up - z_dn) if both_sides else None

        prec_sig = None
        if obs_sig_genes is not None and top_k_items:
            sig_clean = {g.upper() for g in obs_sig_genes} - {target_up}
            prec_sig = sum(1 for g, _ in top_k_items if g in sig_clean) / len(top_k_items)

        out[f"top{k}_sign_accuracy"] = sign_acc
        out[f"top{k}_mean_signed_z"] = mean_signed_z
        out[f"top{k}_up_minus_down_z"] = z_contrast
        out[f"top{k}_up_minus_down_z_both_sides"] = z_contrast_both_sides
        out[f"top{k}_has_both_sides"] = both_sides
        out[f"top{k}_sig_precision"] = prec_sig

    return out


def compute_auroc(scores: Sequence[float], labels: Sequence[int]) -> float | None:
    """Exact tie-aware AUROC (Mann-Whitney U equivalence) with strict finite validation."""
    s = np.asarray(scores, dtype=np.float64)
    y = np.asarray(labels, dtype=np.int64)
    if len(s) != len(y) or len(s) == 0:
        raise ValueError("scores and labels must be non-empty and equal length.")
    if not np.all(np.isfinite(s)):
        raise ValueError("Non-finite score passed to compute_auroc.")
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return None
    diff = pos[:, None] - neg[None, :]
    wins = float(np.sum(diff > 1e-12) + 0.5 * np.sum(np.abs(diff) <= 1e-12))
    return wins / float(len(pos) * len(neg))


def score_context_switching(
    preds_by_gene_state: Mapping[tuple[str, str], Mapping[str, float]],
    obs_by_gene_state: Mapping[tuple[str, str], Mapping[str, float]],
    *,
    states: Sequence[str] = ("Rest", "Stim8hr", "Stim48hr"),
    metric_key: str = "top100_mean_signed_z",
) -> dict[str, Any]:
    """Evaluate whether predictions match their own activation state better than swapped states."""
    genes = sorted({g for (g, _) in preds_by_gene_state if all((g, st) in obs_by_gene_state for st in states)})
    matrix_sum: dict[str, dict[str, list[float]]] = {
        sp: {so: [] for so in states} for sp in states
    }
    matched_vals: list[float] = []
    swapped_vals: list[float] = []

    for g in genes:
        for sp in states:
            for so in states:
                res = score_downstream_recovery(
                    preds_by_gene_state[(g, sp)],
                    obs_by_gene_state[(g, so)],
                    g,
                    top_k_values=(50, 100),
                )
                val = res[metric_key]
                if val is not None:
                    matrix_sum[sp][so].append(float(val))
        # Per-gene diagonal minus off-diagonal paired comparison
        diag = []
        off = []
        for sp in states:
            for so in states:
                res = score_downstream_recovery(
                    preds_by_gene_state[(g, sp)],
                    obs_by_gene_state[(g, so)],
                    g,
                    top_k_values=(50, 100),
                )
                val = res[metric_key]
                if val is not None:
                    if sp == so:
                        diag.append(float(val))
                    else:
                        off.append(float(val))
        if diag and off:
            matched_vals.append(float(np.mean(diag)))
            swapped_vals.append(float(np.mean(off)))

    mean_matrix = {
        sp: {
            so: (round(float(np.mean(vals)), 6) if vals else None)
            for so, vals in row.items()
        }
        for sp, row in matrix_sum.items()
    }
    deltas = [m - sw for m, sw in zip(matched_vals, swapped_vals)]
    pval = None
    if len(deltas) >= 5 and not np.allclose(deltas, 0.0):
        pval = float(wilcoxon(deltas, alternative="greater").pvalue)

    return {
        "metric": metric_key,
        "n_genes_complete_across_states": len(genes),
        "n_genes_paired": len(deltas),
        "pred_state_x_obs_state_mean": mean_matrix,
        "mean_matched_state": round(float(np.mean(matched_vals)), 6) if matched_vals else None,
        "mean_swapped_state": round(float(np.mean(swapped_vals)), 6) if swapped_vals else None,
        "mean_diagonal_advantage": round(float(np.mean(deltas)), 6) if deltas else None,
        "paired_wilcoxon_greater_p": pval,
    }


def score_activity_and_hallucination(
    pred_activity_scores: Mapping[str, float],
    obs_n_downstream: Mapping[str, int],
    strata_by_gene: Mapping[str, str],
    *,
    active_min: int = 20,
    inert_max: int = 2,
) -> dict[str, Any]:
    """Audit whether predicted response activity separates active regulators from inert & S4 controls."""
    shared = sorted(g for g in pred_activity_scores if g in obs_n_downstream)
    p_all = [float(pred_activity_scores[g]) for g in shared]
    o_all = [math.log1p(int(obs_n_downstream[g])) for g in shared]
    if not (np.all(np.isfinite(p_all)) and np.all(np.isfinite(o_all))):
        raise ValueError("Non-finite activity score encountered.")

    rho = (
        float(spearmanr(p_all, o_all).statistic)
        if len(shared) >= 2 and not np.allclose(p_all, p_all[0]) and not np.allclose(o_all, o_all[0])
        else None
    )

    # Binary AUROC: truly active (>= active_min) vs inert (<= inert_max)
    bin_scores: list[float] = []
    bin_labels: list[int] = []
    for g in shared:
        nd = int(obs_n_downstream[g])
        if nd >= active_min:
            bin_scores.append(float(pred_activity_scores[g]))
            bin_labels.append(1)
        elif nd <= inert_max:
            bin_scores.append(float(pred_activity_scores[g]))
            bin_labels.append(0)

    # Unexpressed negative control (S4) vs Expressed canonical (S2) separation
    s2_vals = [float(pred_activity_scores[g]) for g in shared if strata_by_gene.get(g) == "S2_unseen_canonical_tcell"]
    s4_vals = [float(pred_activity_scores[g]) for g in shared if strata_by_gene.get(g) == "S4_unexpressed_neg_control"]
    s2_vs_s4_auroc = (
        compute_auroc(s2_vals + s4_vals, [1] * len(s2_vals) + [0] * len(s4_vals))
        if s2_vals and s4_vals
        else None
    )

    return {
        "n_genes": len(shared),
        "spearman_pred_activity_vs_log1p_n_downstream": round(rho, 6) if rho is not None and math.isfinite(rho) else None,
        "auroc_active_vs_inert": round(auroc, 6) if (auroc := compute_auroc(bin_scores, bin_labels)) is not None else None,
        "n_active": sum(bin_labels),
        "n_inert": len(bin_labels) - sum(bin_labels),
        "mean_pred_activity_S2_expressed": round(float(np.mean(s2_vals)), 4) if s2_vals else None,
        "mean_pred_activity_S4_unexpressed": round(float(np.mean(s4_vals)), 4) if s4_vals else None,
        "auroc_S2_expressed_vs_S4_unexpressed": round(s2_vs_s4_auroc, 6) if s2_vs_s4_auroc is not None else None,
    }
