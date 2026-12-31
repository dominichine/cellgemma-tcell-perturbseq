"""Deterministic local Phase 4 unblinded evaluator & figure generator for Study 1 (GSE314342).

RUN ONLY AFTER:
  1. Phase 3 held-out predictions (`10,560` generations) are cryptographically locked
     (`results/phase3_eval_predictions_lock.json`),
  2. Pre-unblinding baselines (`B1`, `B2`, `B4`) are cryptographically locked
     (`results/phase3_baselines_lock.json`), and
  3. Phase 4A post-lock extraction (`results/phase4_unblinding_audit.json`) completes.

Implements every frozen endpoint in `protocol.md §5` and `DECISIONS.md` (`D002`–`D005`),
including strict cis-target exclusion, both pooled `top100_mean_signed_z` and paired
`top100_up_minus_down_z` (+ complete-both-sides coverage), gene-clustered paired inference,
3x3 cross-state switching with leave-one-gene-out leverage audit, measured non-target
activity calibration + S4 unexpressed hallucination audit, technical QC sensitivity
(without backfilling), per-prompt displacement & target retention stats, and 3 figures.
"""

from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import math
import os
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr, wilcoxon

from tcell_perturb.baselines import parse_string_kg_neighbors
from tcell_perturb.cellgemma_serving import ParsedResidualOutput
from tcell_perturb.scoring import (
    aggregate_stage1_consensus,
    compute_auroc,
    score_activity_and_hallucination,
    score_context_switching,
    score_downstream_recovery,
)

DEFAULT_KG_PATH = Path(os.environ.get("CELLGEMMA_KG_PATH", "data/reference_docs/kg_sentences.json"))
STATES = ("Rest", "Stim8hr", "Stim48hr")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _to_parsed(up: Sequence[str], down: Sequence[str]) -> ParsedResidualOutput:
    return ParsedResidualOutput(
        up_genes=tuple(up),
        down_genes=tuple(down),
        duplicate_same_sign_count=0,
        sign_conflict_count=0,
        conflicted_genes=(),
        unknown_gene_token_count=0,
        total_signed_tokens=len(up) + len(down),
    )


def _mean_or_none(vals: Sequence[float | None]) -> float | None:
    clean = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    return round(float(np.mean(clean)), 6) if clean else None


def paired_delta_stats(
    pairs: Sequence[tuple[str, float, float]],
    *,
    seed: int = 20261231,
    n_boot: int = 2000,
) -> dict[str, Any]:
    """Paired delta (A - B) statistics both across pairs AND clustered by gene (independent units)."""
    if not pairs:
        return {"n_pairs": 0, "n_genes": 0}
    a_vals = np.array([x[1] for x in pairs], dtype=np.float64)
    b_vals = np.array([x[2] for x in pairs], dtype=np.float64)
    deltas = a_vals - b_vals

    # Gene-clustered average (averaging states within each gene so genes are strictly independent)
    by_gene: dict[str, list[float]] = defaultdict(list)
    by_gene_a: dict[str, list[float]] = defaultdict(list)
    by_gene_b: dict[str, list[float]] = defaultdict(list)
    for g, av, bv in pairs:
        by_gene[g].append(av - bv)
        by_gene_a[g].append(av)
        by_gene_b[g].append(bv)
    genes_sorted = sorted(by_gene.keys())
    g_deltas = np.array([float(np.mean(by_gene[g])) for g in genes_sorted], dtype=np.float64)
    g_a = np.array([float(np.mean(by_gene_a[g])) for g in genes_sorted], dtype=np.float64)
    g_b = np.array([float(np.mean(by_gene_b[g])) for g in genes_sorted], dtype=np.float64)

    rng = np.random.default_rng(seed)
    boot_means = []
    n_g = len(g_deltas)
    if n_g >= 2:
        idx = rng.integers(0, n_g, size=(n_boot, n_g))
        boot_means = np.mean(g_deltas[idx], axis=1)
        ci_lo, ci_hi = float(np.percentile(boot_means, 2.5)), float(np.percentile(boot_means, 97.5))
    else:
        ci_lo = ci_hi = float(g_deltas[0])

    p_two_gene = None
    p_gt_gene = None
    if n_g >= 5 and not np.allclose(g_deltas, 0.0):
        p_two_gene = float(wilcoxon(g_deltas, alternative="two-sided").pvalue)
        p_gt_gene = float(wilcoxon(g_deltas, alternative="greater").pvalue)

    p_two_pair = None
    if len(deltas) >= 5 and not np.allclose(deltas, 0.0):
        p_two_pair = float(wilcoxon(deltas, alternative="two-sided").pvalue)

    return {
        "n_pairs": int(len(pairs)),
        "n_genes": int(n_g),
        "pair_mean_a": round(float(np.mean(a_vals)), 6),
        "pair_mean_b": round(float(np.mean(b_vals)), 6),
        "pair_mean_delta": round(float(np.mean(deltas)), 6),
        "pair_wilcoxon_two_sided_p": p_two_pair,
        "gene_mean_a": round(float(np.mean(g_a)), 6),
        "gene_mean_b": round(float(np.mean(g_b)), 6),
        "gene_mean_delta": round(float(np.mean(g_deltas)), 6),
        "gene_boot_95ci": [round(ci_lo, 6), round(ci_hi, 6)],
        "gene_frac_positive": round(float(np.mean(g_deltas > 0.0)), 4),
        "gene_wilcoxon_two_sided_p": p_two_gene,
        "gene_wilcoxon_greater_p": p_gt_gene,
    }


def summarize_scored_rows(rows: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Aggregate all frozen Endpoint 1 metrics across a subset of `(gene, state)` rows."""
    n = len(rows)
    if n == 0:
        return {"n_pairs": 0, "n_genes": 0}
    both_flags = [bool(r["top100_has_both_sides"]) for r in rows]
    return {
        "n_pairs": n,
        "n_genes": len({r["gene"] for r in rows}),
        "top100_mean_signed_z": _mean_or_none([r["top100_mean_signed_z"] for r in rows]),
        "top50_mean_signed_z": _mean_or_none([r["top50_mean_signed_z"] for r in rows]),
        "top100_up_minus_down_z_zero_imp": _mean_or_none([r["top100_up_minus_down_z"] for r in rows]),
        "top100_up_minus_down_z_both_sides": _mean_or_none([r["top100_up_minus_down_z_both_sides"] for r in rows]),
        "top100_both_sides_coverage": round(sum(both_flags) / n, 4),
        "top100_sign_accuracy": _mean_or_none([r["top100_sign_accuracy"] for r in rows]),
        "weighted_signed_enrichment": _mean_or_none([r["weighted_signed_enrichment"] for r in rows]),
        "universe_spearman_rho": _mean_or_none([r["universe_spearman_rho"] for r in rows]),
        "top100_sig_precision": _mean_or_none([r["top100_sig_precision"] for r in rows]),
    }


def leave_one_gene_out_switching(
    preds_by_gs: Mapping[tuple[str, str], Mapping[str, float]],
    obs_by_gs: Mapping[tuple[str, str], Mapping[str, float]],
    *,
    states: Sequence[str] = STATES,
    metric_key: str = "top100_mean_signed_z",
) -> dict[str, Any]:
    """Compute per-gene matched-minus-swapped diagonal advantage + leave-one-gene-out robustness."""
    genes = sorted({g for (g, _) in preds_by_gs if all((g, st) in obs_by_gs and (g, st) in preds_by_gs for st in states)})
    per_gene_delta: dict[str, float] = {}
    for g in genes:
        diag, off = [], []
        for sp in states:
            for so in states:
                sc = score_downstream_recovery(
                    preds_by_gs[(g, sp)],
                    obs_by_gs[(g, so)],
                    g,
                    top_k_values=(50, 100),
                    compute_spearman=False,
                )
                val = sc[metric_key]
                if val is not None:
                    (diag if sp == so else off).append(float(val))
        if diag and off:
            per_gene_delta[g] = float(np.mean(diag) - np.mean(off))

    if not per_gene_delta:
        return {"n_genes": 0}
    items = sorted(per_gene_delta.items(), key=lambda kv: -kv[1])
    vals = np.array([v for _, v in items], dtype=np.float64)
    full_mean = float(np.mean(vals))
    if len(vals) > 1:
        loo_means = [(g, float((np.sum(vals) - v) / (len(vals) - 1))) for g, v in items]
        min_loo = min(loo_means, key=lambda x: x[1])
        max_loo = max(loo_means, key=lambda x: x[1])
    else:
        min_loo = max_loo = (items[0][0], full_mean)

    return {
        "n_genes": len(items),
        "n_positive": int(np.sum(vals > 0.0)),
        "frac_positive": round(float(np.mean(vals > 0.0)), 4),
        "mean_diagonal_advantage": round(full_mean, 6),
        "median_diagonal_advantage": round(float(np.median(vals)), 6),
        "min_loo_mean": {"omitted_gene": min_loo[0], "loo_mean": round(min_loo[1], 6)},
        "max_loo_mean": {"omitted_gene": max_loo[0], "loo_mean": round(max_loo[1], 6)},
        "top5_context_switching_genes": [{"gene": g, "diag_advantage": round(v, 4)} for g, v in items[:5]],
    }


def _generate_figures(summary: Mapping[str, Any], fig_dir: Path) -> list[str]:
    """Create 3 clean publication-ready PNG figures for Study 1 Phase 4."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: list[str] = []

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 180,
        }
    )

    # --- Figure 1: Rescue vs Raw Flex & Baselines across Strata ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), gridspec_kw={"width_ratios": [1.0, 1.45]})
    ax0, ax1 = axes

    # Panel A: Output collapse & on-target recall
    arms_order = ["raw_flex", "flex_rescue_10x3p"]
    arm_labels = ["Native 10x Flex\n(raw_flex)", "10x-3' Unprobed Rescue\n(flex_rescue_10x3p)"]
    collapse_pct = [summary["arms"][a]["diagnostics"]["zero_down_collapse_rate"] * 100 for a in arms_order]
    ontarget_pct = [summary["arms"][a]["diagnostics"]["mean_on_target_down_rate"] * 100 for a in arms_order]
    x = np.arange(2)
    w = 0.34
    b1 = ax0.bar(x - w / 2, collapse_pct, width=w, color="#C8524D", label="Zero-Down Collapse (%)")
    b2 = ax0.bar(x + w / 2, ontarget_pct, width=w, color="#2B6CB0", label="On-Target -TARGET Recall (%)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax0.text(bar.get_x() + bar.get_width() / 2, h + 1.5, f"{h:.1f}%", ha="center", va="bottom", fontsize=9)
    ax0.set_xticks(x)
    ax0.set_xticklabels(arm_labels)
    ax0.set_ylabel("Percentage of Prompts / Draws (%)")
    ax0.set_ylim(0, max(max(collapse_pct), max(ontarget_pct)) + 15)
    ax0.set_title("A. 10x Flex Probe-Drop Collapse vs. Rescue")
    ax0.legend(frameon=False, loc="upper right", fontsize=8.5)

    # Panel B: Downstream recovery (top100_mean_signed_z) across strata vs baselines
    cats = [
        ("all", "All Scorable\n(214g, 639p)"),
        ("active_ge20", "Active\n(>=20 DE)"),
        ("S1_jurkat_seen", "S1 Jurkat\n(50g, 148p)"),
        ("S2a_k562_seen", "S2a T-Cell\n(K562 roster)"),
        ("S2b_never_perturbed_in_SFT", "S2b T-Cell\n(Outside rosters)"),
        ("S3_unbiased_expressed_unseen", "S3 Random\nUnseen"),
    ]
    x2 = np.arange(len(cats))
    bw = 0.21
    raw_v = [summary["arms"]["raw_flex"]["by_subset"][k]["top100_mean_signed_z"] or 0.0 for k, _ in cats]
    res_v = [summary["arms"]["flex_rescue_10x3p"]["by_subset"][k]["top100_mean_signed_z"] or 0.0 for k, _ in cats]
    b1_v = [summary["baselines"]["B1_string_kg"]["by_subset"][k]["top100_mean_signed_z"] or 0.0 for k, _ in cats]
    b4_v = [summary["baselines"]["B4_dev20_generic_mean"]["by_subset"][k]["top100_mean_signed_z"] or 0.0 for k, _ in cats]

    ax1.axhline(0.0, color="#666666", lw=0.8, ls="--")
    ax1.bar(x2 - 1.5 * bw, raw_v, width=bw, color="#D98B87", label="CellGemma raw_flex")
    ax1.bar(x2 - 0.5 * bw, res_v, width=bw, color="#1F77B4", label="CellGemma flex_rescue_10x3p")
    ax1.bar(x2 + 0.5 * bw, b1_v, width=bw, color="#718096", label="B1 STRING-KG (all-neg)")
    ax1.bar(x2 + 1.5 * bw, b4_v, width=bw, color="#CBD5E0", edgecolor="#4A5568", lw=0.5, label="B4 Dev Generic Mean")
    # Overlay B2 Jurkat lookup diamond on S1 (exact 49-gene, 145-pair paired coverage)
    b2_s1 = summary["baselines"]["B2_nadig_jurkat_S1_paired"]["B2_nadig_jurkat"]["top100_mean_signed_z"]
    if b2_s1 is not None:
        ax1.scatter([2], [b2_s1], marker="D", s=58, color="#D69E2E", edgecolor="black", zorder=5, label=f"B2 Jurkat S1 (49g/145p: {b2_s1:+.3f})")
    ax1.set_xticks(x2)
    ax1.set_xticklabels([lbl for _, lbl in cats], fontsize=8.0)
    ax1.set_ylabel("Top-100 Mean Signed DESeq2 z-score\n(cis target excluded)")
    ax1.set_title("B. Zero-Shot Downstream Recovery Across Strata (3 States Pooled)")
    ax1.legend(frameon=False, fontsize=7.6, ncol=2, loc="upper right")

    fig.suptitle("Study 1 (GSE314342 Primary Human CD4+ T Cells): 220 Locked (214 Scorable) Held-Out Eval Genes", fontsize=11.0, fontweight="bold")
    fig.tight_layout()
    p1 = fig_dir / "fig1_rescue_and_strata.png"
    fig.savefig(p1)
    plt.close(fig)
    saved.append(str(p1))

    # --- Figure 2: 3x3 Cross-State Context Switching Heatmap (flex_rescue_10x3p vs raw_flex) ---
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    for ax, (arm_key, subset_key, title) in zip(
        axes,
        [
            ("flex_rescue_10x3p", "all_complete", "flex_rescue_10x3p — All Complete Eval Genes"),
            ("flex_rescue_10x3p", "active_any_state", "flex_rescue_10x3p — Active Eval Genes (>=20 DE)"),
        ],
    ):
        sw = summary["arms"][arm_key]["context_switching_3x3_top100_mean_signed_z"][subset_key]
        mat_dict = sw["pred_state_x_obs_state_mean"]
        mat = np.array([[mat_dict[sp][so] or 0.0 for so in STATES] for sp in STATES], dtype=np.float64)
        im = ax.imshow(mat, cmap="YlGnBu", aspect="auto")
        for i in range(3):
            for j in range(3):
                val = mat[i, j]
                ax.text(j, i, f"{val:+.3f}", ha="center", va="center", color="white" if val > np.mean(mat) else "black", fontweight="bold" if i == j else "normal")
        ax.set_xticks(range(3))
        ax.set_yticks(range(3))
        ax.set_xticklabels(STATES)
        ax.set_yticklabels(STATES)
        ax.set_xlabel("Observed GSE314342 State")
        ax.set_ylabel("Prompted Source: State")
        diag_adv = sw.get("mean_diagonal_advantage")
        pval = sw.get("paired_wilcoxon_greater_p")
        p_txt = f"p={pval:.3g}" if pval is not None else "p=n/a"
        ax.set_title(f"{title}\nDiag adv = {diag_adv:+.4f} ({p_txt}, n={sw['n_genes_paired']})")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle("Study 1 Endpoint 2: Cross-State Context Switching (Rest vs. Stim8hr vs. Stim48hr)", fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    p2 = fig_dir / "fig2_context_switching_3x3.png"
    fig.savefig(p2)
    plt.close(fig)
    saved.append(str(p2))

    # --- Figure 3: Endpoint 3 Activity Calibration & S4 Unexpressed Hallucination Audit ---
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    ax0, ax1 = axes
    act_res = summary["arms"]["flex_rescue_10x3p"]["activity_and_hallucination_by_state"]
    act_raw = summary["arms"]["raw_flex"]["activity_and_hallucination_by_state"]
    x3 = np.arange(len(STATES))
    w3 = 0.25
    au_all = [act_res[st]["measured_non_target"]["auroc_active_vs_inert"] or 0.5 for st in STATES]
    au_s3 = [act_res[st]["s3_only_measured_non_target"]["auroc_active_vs_inert"] or 0.5 for st in STATES]
    au_s2s4 = [act_res[st]["measured_non_target"]["auroc_S2_expressed_vs_S4_unexpressed"] or 0.5 for st in STATES]
    ax0.axhline(0.5, color="#888888", ls="--", lw=0.9)
    ax0.bar(x3 - w3, au_all, width=w3, color="#2B6CB0", label="Active vs Inert (All Eval)")
    ax0.bar(x3, au_s3, width=w3, color="#63B3ED", label="Active vs Inert (S3: n=2/2/3 act)")
    ax0.bar(x3 + w3, au_s2s4, width=w3, color="#2F855A", label="S2 Expressed vs S4 Low-Expr")
    for offs, vals in ((-w3, au_all), (0, au_s3), (w3, au_s2s4)):
        for xi, v in zip(x3, vals):
            ax0.text(xi + offs, v + 0.015, f"{v:.2f}", ha="center", va="bottom", fontsize=8.5)
    ax0.set_xticks(x3)
    ax0.set_xticklabels(STATES)
    ax0.set_ylim(0.0, 1.18)
    ax0.set_ylabel("AUROC (Measured Non-Target Residual Count)")
    ax0.set_title("A. List-Length Calibration & Low-Expr Abstention\n(flex_rescue_10x3p)")
    ax0.legend(frameon=False, fontsize=8, loc="upper left", ncol=1)

    # Panel B: Mean measured non-target gene count by group (S2 vs S4) across states
    s2_res = [act_res[st]["measured_non_target"]["mean_pred_activity_S2_expressed"] or 0.0 for st in STATES]
    s4_res = [act_res[st]["measured_non_target"]["mean_pred_activity_S4_unexpressed"] or 0.0 for st in STATES]
    s2_raw = [act_raw[st]["measured_non_target"]["mean_pred_activity_S2_expressed"] or 0.0 for st in STATES]
    s4_raw = [act_raw[st]["measured_non_target"]["mean_pred_activity_S4_unexpressed"] or 0.0 for st in STATES]
    ax1.bar(x3 - 1.5 * 0.19, s2_res, width=0.19, color="#2B6CB0", label="Rescue S2 (Expressed)")
    ax1.bar(x3 - 0.5 * 0.19, s4_res, width=0.19, color="#ED8936", label="Rescue S4 (Low-Expr)")
    ax1.bar(x3 + 0.5 * 0.19, s2_raw, width=0.19, color="#A0AEC0", label="Raw Flex S2")
    ax1.bar(x3 + 1.5 * 0.19, s4_raw, width=0.19, color="#FEB2B2", label="Raw Flex S4")
    ax1.set_xticks(x3)
    ax1.set_xticklabels(STATES)
    ax1.set_ylim(0, max(s2_res) * 1.25)
    ax1.set_ylabel("Mean Measured Non-Target Residual Genes")
    ax1.set_title("B. Residual List Length: S2 vs. S4 Low-Expression Controls")
    ax1.legend(frameon=False, fontsize=8, loc="upper left", ncol=2)

    fig.suptitle("Study 1 Endpoint 3: List-Length Calibration & Low-Expression Control Audit", fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    p3 = fig_dir / "fig3_activity_and_s4_audit.png"
    fig.savefig(p3)
    plt.close(fig)
    saved.append(str(p3))
    return saved


def analyze_phase4(
    *,
    panel_path: Path = Path("results/study1_prereveal_panel_lock.json"),
    pred_lock_path: Path = Path("results/phase3_eval_predictions_lock.json"),
    base_lock_path: Path = Path("results/phase3_baselines_lock.json"),
    unblind_audit_path: Path = Path("results/phase4_unblinding_audit.json"),
    pred_full_path: Path = Path("data/processed/phase3_eval_predictions.json"),
    baselines_full_path: Path = Path("data/processed/phase3_locked_baselines.json"),
    eval_outcomes_path: Path = Path("data/processed/eval220_de_outcomes.json"),
    kg_path: Path = DEFAULT_KG_PATH,
    output_summary_path: Path = Path("results/phase4_final_eval_summary.json"),
    output_per_pair_csv: Path = Path("results/phase4_per_pair_scores.csv"),
    fig_dir: Path = Path("results/figures"),
) -> dict[str, Any]:
    panel = json.loads(panel_path.read_text(encoding="utf-8"))
    pred_lock = json.loads(pred_lock_path.read_text(encoding="utf-8"))
    base_lock = json.loads(base_lock_path.read_text(encoding="utf-8"))
    unblind_audit = json.loads(unblind_audit_path.read_text(encoding="utf-8"))

    # Strict cryptographic provenance verification across all locked inputs
    assert _sha256_file(pred_full_path) == pred_lock["predictions_sha256"]
    assert _sha256_file(baselines_full_path) == base_lock["locked_baselines_sha256"]
    assert _sha256_file(eval_outcomes_path) == unblind_audit["eval220_de_outcomes_sha256"]
    assert pred_lock["input_hashes"]["panel_sha256"] == panel["panel_sha256"]
    assert base_lock["panel_sha256"] == panel["panel_sha256"]
    assert unblind_audit["panel_sha256"] == panel["panel_sha256"]

    preds_full = json.loads(pred_full_path.read_text(encoding="utf-8"))
    baselines_full = json.loads(baselines_full_path.read_text(encoding="utf-8"))
    eval_out = json.loads(eval_outcomes_path.read_text(encoding="utf-8"))
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))

    eval_records = [r for r in panel["records"] if r["split"] == "eval"]
    dev_genes = {r["gene"] for r in panel["records"] if r["split"] == "dev"}
    hist_genes = set(panel.get("excluded_from_eval_genes", []))
    eval_genes = sorted(r["gene"] for r in eval_records)
    assert len(eval_genes) == 220
    assert set(eval_genes).isdisjoint(dev_genes | hist_genes)
    strata_by_gene = {r["gene"]: r["stratum"] for r in eval_records}
    subtag_by_gene = {r["gene"]: r["subtag"] for r in eval_records}

    de_genes: list[str] = list(eval_out["de_measured_genes"])
    de_gene_set = frozenset(de_genes)
    obs_z: dict[tuple[str, str], dict[str, float]] = {}
    obs_sig: dict[tuple[str, str], set[str]] = {}
    obs_meta: dict[tuple[str, str], dict[str, Any]] = {}
    for row in eval_out["eval_outcomes"].values():
        g, st = row["target_gene"], row["culture_condition"]
        assert g in strata_by_gene and st in STATES
        zvec = row["zscore_vec"]
        assert len(zvec) == len(de_genes) and all(math.isfinite(float(x)) for x in zvec)
        obs_z[(g, st)] = {de_genes[i]: float(zvec[i]) for i in range(len(de_genes))}
        sig_non_cis = set(row["sig_genes_fdr10"]) - {g}
        obs_sig[(g, st)] = sig_non_cis
        obs_meta[(g, st)] = {
            "n_cells_target": int(row["n_cells_target"]),
            "n_downstream_obs_raw": int(row["n_downstream_fdr10"]),
            "n_downstream_non_target_fdr10": len(sig_non_cis),
            "ontarget_significant": bool(row["ontarget_significant"]),
            "neighboring_gene_KD": bool(row["neighboring_gene_KD"]),
            "distal_offtarget_flag": bool(row["distal_offtarget_flag"]),
            "qc_verified": (
                bool(row["ontarget_significant"])
                and not bool(row["neighboring_gene_KD"])
                and not bool(row["distal_offtarget_flag"])
                and int(row["n_cells_target"]) >= 50
            ),
        }

    # Index Phase 3 generation records by (arm, target_gene, state)
    gen_records: list[dict[str, Any]] = preds_full["generation_records"]
    arms = list(preds_full["arms"])
    by_ags: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in gen_records:
        by_ags[(r["arm"], r["target_gene"], r["culture_condition"])].append(r)

    # Helper to slice subsets cleanly
    def _subset_filter(rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
        out_sub: dict[str, dict[str, Any]] = {}
        predicates = {
            "all": lambda r: True,
            "active_ge20": lambda r: r["n_downstream_non_target"] >= 20,
            "inert_le2": lambda r: r["n_downstream_non_target"] <= 2,
            "qc_verified": lambda r: r["qc_verified"],
            "qc_verified_active_ge20": lambda r: r["qc_verified"] and r["n_downstream_non_target"] >= 20,
            "Rest": lambda r: r["state"] == "Rest",
            "Stim8hr": lambda r: r["state"] == "Stim8hr",
            "Stim48hr": lambda r: r["state"] == "Stim48hr",
            "S1_jurkat_seen": lambda r: r["stratum"] == "S1_jurkat_seen",
            "S2_unseen_canonical_tcell": lambda r: r["stratum"] == "S2_unseen_canonical_tcell",
            "S2a_k562_seen": lambda r: r["subtag"] == "S2a_k562_seen",
            "S2b_never_perturbed_in_SFT": lambda r: r["subtag"] == "S2b_never_perturbed_in_SFT",
            "S3_unbiased_expressed_unseen": lambda r: r["stratum"] == "S3_unbiased_expressed_unseen",
            "S3_tercile_1": lambda r: r["subtag"] == "S3_tercile_1",
            "S3_tercile_2": lambda r: r["subtag"] == "S3_tercile_2",
            "S3_tercile_3": lambda r: r["subtag"] == "S3_tercile_3",
            "S4_unexpressed_neg_control": lambda r: r["stratum"] == "S4_unexpressed_neg_control",
        }
        for name, fn in predicates.items():
            out_sub[name] = summarize_scored_rows([r for r in rows if fn(r)])
        return out_sub

    arm_outputs: dict[str, Any] = {}
    arm_pair_rows: dict[str, dict[tuple[str, str], dict[str, Any]]] = {}
    arm_consensus: dict[str, dict[tuple[str, str], dict[str, float]]] = {}
    per_pair_export_rows: list[dict[str, Any]] = []

    for arm in arms:
        arm_recs = [r for r in gen_records if r["arm"] == arm]
        zero_dn_rate = sum(1 for r in arm_recs if len(r["down_genes"]) == 0) / max(len(arm_recs), 1)
        mean_tok = float(np.mean([r["output_tokens"] for r in arm_recs]))
        mean_up = float(np.mean([len(r["up_genes"]) for r in arm_recs]))
        mean_dn = float(np.mean([len(r["down_genes"]) for r in arm_recs]))
        mean_unprobed_src = float(np.mean([r.get("n_unprobed_in_source_top1000", 0) for r in arm_recs]))
        mean_unprobed_mg = float(np.mean([r.get("n_unprobed_in_mg_top1000", 0) for r in arm_recs]))

        # Actual-prompt target presence in Source top-1000 by stratum (answers Codex [C-001] & S4 check!)
        tgt_in_src_by_stratum: dict[str, float] = {}
        for st_name in sorted(set(strata_by_gene.values())):
            sub_r = [r for r in arm_recs if strata_by_gene[r["target_gene"]] == st_name]
            tgt_in_src_by_stratum[st_name] = round(
                sum(1 for r in sub_r if r.get("target_in_source_top1000", False)) / max(len(sub_r), 1), 4
            )

        rows_list: list[dict[str, Any]] = []
        row_map: dict[tuple[str, str], dict[str, Any]] = {}
        preds_gs: dict[tuple[str, str], dict[str, float]] = {}
        on_tgt_rates: list[float] = []
        nbr_recalls_all: list[float] = []
        nbr_recalls_by_stratum: dict[str, list[float]] = defaultdict(list)
        act_meas_by_state: dict[str, dict[str, float]] = {st: {} for st in STATES}
        act_raw_by_state: dict[str, dict[str, float]] = {st: {} for st in STATES}
        donor_scores_map: dict[str, list[float]] = defaultdict(list)

        for g in eval_genes:
            d1, _ = parse_string_kg_neighbors(g, kg_sentences)
            d1_set = set(d1)
            for st in STATES:
                sub = by_ags[(arm, g, st)]
                assert len(sub) == 8, f"Expected 8 draws for {(arm, g, st)}, got {len(sub)}"
                # Verify exact 2 draws per donor
                donor_counts = defaultdict(int)
                for r in sub:
                    donor_counts[r["donor_id"]] += 1
                assert len(donor_counts) == 4 and all(c == 2 for c in donor_counts.values())

                agg = aggregate_stage1_consensus(
                    [_to_parsed(r["up_genes"], r["down_genes"]) for r in sub],
                    target_gene=g,
                    string_neighbors=d1_set,
                    measured_genes=de_gene_set,
                )
                preds_gs[(g, st)] = agg["consensus_scores"]
                act_meas_by_state[st][g] = agg["mean_measured_non_target_degs"]
                act_raw_by_state[st][g] = agg["mean_total_degs"]

                if (g, st) not in obs_z:
                    continue
                on_tgt_rates.append(agg["on_target_down_rate"])
                if agg["string_neighbor_recall"] is not None:
                    nbr_recalls_all.append(agg["string_neighbor_recall"])
                    nbr_recalls_by_stratum[strata_by_gene[g]].append(agg["string_neighbor_recall"])

                sc = score_downstream_recovery(
                    agg["consensus_scores"],
                    obs_z[(g, st)],
                    target_gene=g,
                    top_k_values=(50, 100),
                    obs_sig_genes=obs_sig[(g, st)],
                )
                meta = obs_meta[(g, st)]
                rec_row = {
                    "arm": arm,
                    "gene": g,
                    "stratum": strata_by_gene[g],
                    "subtag": subtag_by_gene[g],
                    "state": st,
                    "n_cells_target": meta["n_cells_target"],
                    "n_downstream_non_target": meta["n_downstream_non_target_fdr10"],
                    "qc_verified": meta["qc_verified"],
                    "on_target_down_rate": round(agg["on_target_down_rate"], 4),
                    "mean_measured_non_target_degs": round(agg["mean_measured_non_target_degs"], 2),
                    "mean_total_degs": round(agg["mean_total_degs"], 2),
                    "string_1hop_recall": round(agg["string_neighbor_recall"], 4) if agg["string_neighbor_recall"] is not None else None,
                    **sc,
                }
                rows_list.append(rec_row)
                row_map[(g, st)] = rec_row
                per_pair_export_rows.append(rec_row)

                # Per-donor 2-draw consensus score for donor consistency check
                for d_id in sorted(donor_counts.keys()):
                    sub_d = [r for r in sub if r["donor_id"] == d_id]
                    agg_d = aggregate_stage1_consensus([_to_parsed(r["up_genes"], r["down_genes"]) for r in sub_d], g)
                    sc_d = score_downstream_recovery(
                        agg_d["consensus_scores"], obs_z[(g, st)], g, top_k_values=(100,), compute_spearman=False
                    )
                    if sc_d["top100_mean_signed_z"] is not None:
                        donor_scores_map[d_id].append(float(sc_d["top100_mean_signed_z"]))

        arm_pair_rows[arm] = row_map
        arm_consensus[arm] = preds_gs

        # Endpoint 2: 3x3 Cross-State Context Switching (all complete, active-in-any-state, S2)
        active_any_genes = {
            g for g in eval_genes if any((g, st) in obs_meta and obs_meta[(g, st)]["n_downstream_non_target_fdr10"] >= 20 for st in STATES)
        }
        s2_genes_set = {g for g in eval_genes if strata_by_gene[g] == "S2_unseen_canonical_tcell"}

        def _sw_block(metric_k: str) -> dict[str, Any]:
            all_sw = score_context_switching(preds_gs, obs_z, states=STATES, metric_key=metric_k)
            all_sw["loo_robustness"] = leave_one_gene_out_switching(preds_gs, obs_z, states=STATES, metric_key=metric_k)
            act_preds = {k: v for k, v in preds_gs.items() if k[0] in active_any_genes}
            act_sw = score_context_switching(act_preds, obs_z, states=STATES, metric_key=metric_k)
            act_sw["loo_robustness"] = leave_one_gene_out_switching(act_preds, obs_z, states=STATES, metric_key=metric_k)
            s2_preds = {k: v for k, v in preds_gs.items() if k[0] in s2_genes_set}
            s2_sw = score_context_switching(s2_preds, obs_z, states=STATES, metric_key=metric_k)
            s2_sw["loo_robustness"] = leave_one_gene_out_switching(s2_preds, obs_z, states=STATES, metric_key=metric_k)
            return {"all_complete": all_sw, "active_any_state": act_sw, "S2_canonical_tcell": s2_sw}

        # Stimulation-gain ranking (Stim8hr vs Rest, Stim48hr vs Rest)
        stim_gain_audit: dict[str, Any] = {}
        for stim_st in ("Stim8hr", "Stim48hr"):
            shared_g = [g for g in eval_genes if (g, "Rest") in obs_meta and (g, stim_st) in obs_meta]
            obs_gain = [
                math.log1p(obs_meta[(g, stim_st)]["n_downstream_non_target_fdr10"])
                - math.log1p(obs_meta[(g, "Rest")]["n_downstream_non_target_fdr10"])
                for g in shared_g
            ]
            pred_gain = [
                math.log1p(act_meas_by_state[stim_st][g]) - math.log1p(act_meas_by_state["Rest"][g])
                for g in shared_g
            ]
            rho_g = float(spearmanr(pred_gain, obs_gain).statistic) if len(shared_g) >= 5 else None
            # Binary AUROC: strong activation gain (>= +1.0 log1p units) vs minimal (<= 0.25)
            b_sc, b_lb = [], []
            for pg, og in zip(pred_gain, obs_gain):
                if og >= 1.0:
                    b_sc.append(pg)
                    b_lb.append(1)
                elif og <= 0.25:
                    b_sc.append(pg)
                    b_lb.append(0)
            stim_gain_audit[f"{stim_st}_minus_Rest"] = {
                "n_genes": len(shared_g),
                "spearman_rho": round(rho_g, 6) if rho_g is not None and math.isfinite(rho_g) else None,
                "auroc_strong_gain_vs_flat": round(au, 6) if (b_sc and (au := compute_auroc(b_sc, b_lb)) is not None) else None,
                "n_strong_gain": sum(b_lb),
                "n_flat": len(b_lb) - sum(b_lb),
            }

        # Endpoint 3: Activity Calibration & S4 Non-Expression Hallucination Audit (D005)
        act_by_state: dict[str, Any] = {}
        s3_genes_set = {g for g in eval_genes if strata_by_gene[g] == "S3_unbiased_expressed_unseen"}
        for st in STATES:
            obs_nd_st = {g: obs_meta[(g, st)]["n_downstream_non_target_fdr10"] for g in eval_genes if (g, st) in obs_meta}
            act_by_state[st] = {
                "measured_non_target": score_activity_and_hallucination(act_meas_by_state[st], obs_nd_st, strata_by_gene),
                "raw_total_length_diagnostic": score_activity_and_hallucination(act_raw_by_state[st], obs_nd_st, strata_by_gene),
                "s3_only_measured_non_target": score_activity_and_hallucination(
                    {g: v for g, v in act_meas_by_state[st].items() if g in s3_genes_set},
                    {g: v for g, v in obs_nd_st.items() if g in s3_genes_set},
                    strata_by_gene,
                ),
            }

        arm_outputs[arm] = {
            "diagnostics": {
                "n_generations": len(arm_recs),
                "n_scorable_gene_state_pairs": len(rows_list),
                "n_locked_gene_state_pairs": len(eval_genes) * len(STATES),
                "scorability_coverage": round(len(rows_list) / (len(eval_genes) * len(STATES)), 4),
                "mean_output_tokens": round(mean_tok, 2),
                "mean_n_up": round(mean_up, 2),
                "mean_n_down": round(mean_dn, 2),
                "zero_down_collapse_rate": round(zero_dn_rate, 4),
                "mean_on_target_down_rate": round(float(np.mean(on_tgt_rates)), 4) if on_tgt_rates else None,
                "mean_string_1hop_recall": round(float(np.mean(nbr_recalls_all)), 4) if nbr_recalls_all else None,
                "mean_string_1hop_recall_by_stratum": {
                    k: round(float(np.mean(v)), 4) for k, v in sorted(nbr_recalls_by_stratum.items())
                },
                "mean_unprobed_in_source_top1000": round(mean_unprobed_src, 2),
                "mean_unprobed_in_mg_top1000": round(mean_unprobed_mg, 2),
                "target_in_source_top1000_rate_by_stratum": tgt_in_src_by_stratum,
                "donor_consistency_mean_top100_z": {
                    d: round(float(np.mean(v)), 6) for d, v in sorted(donor_scores_map.items())
                },
            },
            "by_subset": _subset_filter(rows_list),
            "context_switching_3x3_top100_mean_signed_z": _sw_block("top100_mean_signed_z"),
            "context_switching_3x3_top100_up_minus_down_z": _sw_block("top100_up_minus_down_z"),
            "stimulation_gain_ranking": stim_gain_audit,
            "activity_and_hallucination_by_state": act_by_state,
        }

    # Score locked Baselines B1, B2 (paired on covered S1!), and B4
    def _score_baseline(score_fn_by_gs) -> tuple[list[dict[str, Any]], dict[tuple[str, str], dict[str, Any]]]:
        rlist: list[dict[str, Any]] = []
        rmap: dict[tuple[str, str], dict[str, Any]] = {}
        for g in eval_genes:
            for st in STATES:
                if (g, st) not in obs_z:
                    continue
                pred_vec = score_fn_by_gs(g, st)
                if pred_vec is None:
                    continue
                sc = score_downstream_recovery(pred_vec, obs_z[(g, st)], g, top_k_values=(50, 100), obs_sig_genes=obs_sig[(g, st)])
                meta = obs_meta[(g, st)]
                rec = {
                    "gene": g,
                    "stratum": strata_by_gene[g],
                    "subtag": subtag_by_gene[g],
                    "state": st,
                    "n_downstream_non_target": meta["n_downstream_non_target_fdr10"],
                    "qc_verified": meta["qc_verified"],
                    **sc,
                }
                rlist.append(rec)
                rmap[(g, st)] = rec
        return rlist, rmap

    b1_rows, b1_map = _score_baseline(lambda g, st: baselines_full["B1_string_kg_negative"].get(g))
    b2_rows, b2_map = _score_baseline(lambda g, st: baselines_full["B2_nadig_jurkat_s1"].get(g))
    b4_rows, b4_map = _score_baseline(lambda g, st: baselines_full["B4_dev20_generic_mean_by_state"][st])

    # Paired head-to-head statistical tests (gene-clustered bootstrap 95% CI + Wilcoxon)
    def _paired_subset_tests(
        map_a: Mapping[tuple[str, str], Mapping[str, Any]],
        map_b: Mapping[tuple[str, str], Mapping[str, Any]],
        metric_k: str = "top100_mean_signed_z",
    ) -> dict[str, Any]:
        shared_keys = sorted(set(map_a.keys()) & set(map_b.keys()))
        subsets = {
            "all": lambda k: True,
            "active_ge20": lambda k: obs_meta[k]["n_downstream_non_target_fdr10"] >= 20,
            "qc_verified": lambda k: obs_meta[k]["qc_verified"],
            "S1_jurkat_seen": lambda k: strata_by_gene[k[0]] == "S1_jurkat_seen",
            "S2_unseen_canonical_tcell": lambda k: strata_by_gene[k[0]] == "S2_unseen_canonical_tcell",
            "S2a_k562_seen": lambda k: subtag_by_gene[k[0]] == "S2a_k562_seen",
            "S2b_never_perturbed_in_SFT": lambda k: subtag_by_gene[k[0]] == "S2b_never_perturbed_in_SFT",
            "S3_unbiased_expressed_unseen": lambda k: strata_by_gene[k[0]] == "S3_unbiased_expressed_unseen",
        }
        out_t: dict[str, Any] = {}
        for sname, fn in subsets.items():
            pairs = []
            for k in shared_keys:
                if not fn(k):
                    continue
                va = map_a[k].get(metric_k)
                vb = map_b[k].get(metric_k)
                if va is not None and vb is not None:
                    pairs.append((k[0], float(va), float(vb)))
            if pairs:
                out_t[sname] = paired_delta_stats(pairs)
        return out_t

    # Exact paired S1 comparison vs B2 Jurkat lookup (exact same 51 covered S1 genes!)
    s1_paired_keys = sorted(b2_map.keys())
    b2_paired_summary = {
        "n_s1_eval_genes_locked": 52,
        "n_s1_eval_genes_in_b2": len({k[0] for k in s1_paired_keys}),
        "missing_s1_eval_genes": baselines_full["B2_missing_s1_eval_genes"],
        "B2_nadig_jurkat": summarize_scored_rows([b2_map[k] for k in s1_paired_keys]),
        "flex_rescue_10x3p_on_same_s1_pairs": summarize_scored_rows([arm_pair_rows["flex_rescue_10x3p"][k] for k in s1_paired_keys if k in arm_pair_rows["flex_rescue_10x3p"]]),
        "raw_flex_on_same_s1_pairs": summarize_scored_rows([arm_pair_rows["raw_flex"][k] for k in s1_paired_keys if k in arm_pair_rows["raw_flex"]]),
        "paired_test_rescue_vs_B2_top100_z": paired_delta_stats(
            [
                (k[0], float(arm_pair_rows["flex_rescue_10x3p"][k]["top100_mean_signed_z"]), float(b2_map[k]["top100_mean_signed_z"]))
                for k in s1_paired_keys
                if k in arm_pair_rows["flex_rescue_10x3p"]
                and arm_pair_rows["flex_rescue_10x3p"][k]["top100_mean_signed_z"] is not None
                and b2_map[k]["top100_mean_signed_z"] is not None
            ]
        ),
        "paired_test_rescue_vs_B2_active_top100_z": paired_delta_stats(
            [
                (k[0], float(arm_pair_rows["flex_rescue_10x3p"][k]["top100_mean_signed_z"]), float(b2_map[k]["top100_mean_signed_z"]))
                for k in s1_paired_keys
                if obs_meta[k]["n_downstream_non_target_fdr10"] >= 20
                and k in arm_pair_rows["flex_rescue_10x3p"]
                and arm_pair_rows["flex_rescue_10x3p"][k]["top100_mean_signed_z"] is not None
                and b2_map[k]["top100_mean_signed_z"] is not None
            ]
        ),
    }

    # Case study table: Top 15 wins & Bottom 10 misses among active S2 canonical T-cell regulators (flex_rescue_10x3p)
    s2_active_rows = [
        r for r in arm_pair_rows["flex_rescue_10x3p"].values()
        if r["stratum"] == "S2_unseen_canonical_tcell"
        and r["n_downstream_non_target"] >= 20
        and r["top100_mean_signed_z"] is not None
    ]
    s2_active_sorted = sorted(s2_active_rows, key=lambda r: -float(r["top100_mean_signed_z"]))

    def _pack_case(r: Mapping[str, Any]) -> dict[str, Any]:
        k = (r["gene"], r["state"])
        return {
            "gene": r["gene"],
            "subtag": r["subtag"],
            "state": r["state"],
            "n_downstream_obs": r["n_downstream_non_target"],
            "qc_verified": r["qc_verified"],
            "rescue_top100_z": round(float(r["top100_mean_signed_z"]), 4),
            "rescue_sign_acc": round(float(r["top100_sign_accuracy"]), 4) if r["top100_sign_accuracy"] is not None else None,
            "rescue_on_target_down": r["on_target_down_rate"],
            "raw_flex_top100_z": round(float(arm_pair_rows["raw_flex"][k]["top100_mean_signed_z"]), 4) if k in arm_pair_rows["raw_flex"] and arm_pair_rows["raw_flex"][k]["top100_mean_signed_z"] is not None else None,
            "B1_string_top100_z": round(float(b1_map[k]["top100_mean_signed_z"]), 4) if k in b1_map and b1_map[k]["top100_mean_signed_z"] is not None else None,
        }

    summary = {
        "phase": "Study 1 Phase 4 (Final Unblinded Evaluation on 220 Held-Out Primary Human CD4+ T-Cell Genes)",
        "provenance": {
            "panel_sha256": panel["panel_sha256"],
            "predictions_sha256": pred_lock["predictions_sha256"],
            "baselines_sha256": base_lock["locked_baselines_sha256"],
            "eval220_outcomes_sha256": unblind_audit["eval220_de_outcomes_sha256"],
            "model_repo": preds_full["model_repo"],
            "model_pinned_sha": preds_full["model_pinned_sha"],
            "phase3_throughput_and_cost": pred_lock["throughput_and_cost"],
        },
        "eval_coverage": {
            "n_eval_genes_locked": len(eval_genes),
            "n_eval_gene_state_pairs_locked": len(eval_genes) * len(STATES),
            "n_scorable_pairs": len(obs_z),
            "scorability_rate": round(len(obs_z) / (len(eval_genes) * len(STATES)), 4),
            "n_qc_verified_pairs": sum(1 for m in obs_meta.values() if m["qc_verified"]),
            "n_active_ge20_pairs": sum(1 for m in obs_meta.values() if m["n_downstream_non_target_fdr10"] >= 20),
            "n_inert_le2_pairs": sum(1 for m in obs_meta.values() if m["n_downstream_non_target_fdr10"] <= 2),
        },
        "arms": arm_outputs,
        "baselines": {
            "B1_string_kg": {"by_subset": _subset_filter(b1_rows)},
            "B2_nadig_jurkat_S1_paired": b2_paired_summary,
            "B4_dev20_generic_mean": {"by_subset": _subset_filter(b4_rows)},
        },
        "paired_head_to_head_top100_mean_signed_z": {
            "flex_rescue_10x3p_vs_raw_flex": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], arm_pair_rows["raw_flex"], "top100_mean_signed_z"),
            "flex_rescue_10x3p_vs_B1_string_kg": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], b1_map, "top100_mean_signed_z"),
            "flex_rescue_10x3p_vs_B4_generic_mean": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], b4_map, "top100_mean_signed_z"),
            "raw_flex_vs_B1_string_kg": _paired_subset_tests(arm_pair_rows["raw_flex"], b1_map, "top100_mean_signed_z"),
        },
        "paired_head_to_head_up_minus_down_z": {
            "flex_rescue_10x3p_vs_raw_flex": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], arm_pair_rows["raw_flex"], "top100_up_minus_down_z"),
            "flex_rescue_10x3p_vs_B1_string_kg": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], b1_map, "top100_up_minus_down_z"),
            "flex_rescue_10x3p_vs_B4_generic_mean": _paired_subset_tests(arm_pair_rows["flex_rescue_10x3p"], b4_map, "top100_up_minus_down_z"),
        },
        "case_studies_active_S2_canonical_tcell": {
            "n_active_s2_pairs": len(s2_active_sorted),
            "top15_best_predicted": [_pack_case(r) for r in s2_active_sorted[:15]],
            "bottom10_worst_predicted": [_pack_case(r) for r in s2_active_sorted[-10:]],
        },
    }

    fig_paths = _generate_figures(summary, fig_dir)
    summary["figures"] = [str(Path(p).relative_to(Path.cwd())) if Path(p).is_absolute() else str(p) for p in fig_paths]

    output_summary_path.parent.mkdir(parents=True, exist_ok=True)
    output_summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Export clean per-pair CSV for transparent downstream inspection & Gate 2 audit
    import csv

    cols = [
        "arm", "gene", "stratum", "subtag", "state", "n_cells_target",
        "n_downstream_non_target", "qc_verified", "on_target_down_rate",
        "mean_measured_non_target_degs", "mean_total_degs", "string_1hop_recall",
        "n_pred_in_universe", "top100_mean_signed_z", "top50_mean_signed_z",
        "top100_up_minus_down_z", "top100_up_minus_down_z_both_sides",
        "top100_has_both_sides", "top100_sign_accuracy", "weighted_signed_enrichment",
        "universe_spearman_rho", "top100_sig_precision",
    ]
    with output_per_pair_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for row in per_pair_export_rows:
            w.writerow(row)
    return summary


if __name__ == "__main__":
    import sys

    if "--figures-only" in sys.argv:
        summary_data = json.loads(Path("results/phase4_final_eval_summary.json").read_text(encoding="utf-8"))
        paths = _generate_figures(summary_data, Path("results/figures"))
        print("Regenerated figures:", paths)
        sys.exit(0)
    s = analyze_phase4()
    print("=== STUDY 1 PHASE 4 FINAL EVALUATION COMPLETE ===")
    print(f"Scorable pairs: {s['eval_coverage']['n_scorable_pairs']}/{s['eval_coverage']['n_eval_gene_state_pairs_locked']} "
          f"(QC-verified={s['eval_coverage']['n_qc_verified_pairs']}, Active>=20={s['eval_coverage']['n_active_ge20_pairs']})")
    for arm in ("raw_flex", "flex_rescue_10x3p"):
        d = s["arms"][arm]["diagnostics"]
        sub = s["arms"][arm]["by_subset"]
        sw = s["arms"][arm]["context_switching_3x3_top100_mean_signed_z"]["all_complete"]
        print(
            f"  {arm:20s} | collapse={d['zero_down_collapse_rate']*100:4.1f}% | -TGT={d['mean_on_target_down_rate']*100:4.1f}% | "
            f"all_z={sub['all']['top100_mean_signed_z']} | act_z={sub['active_ge20']['top100_mean_signed_z']} | "
            f"S2b_z={sub['S2b_never_perturbed_in_SFT']['top100_mean_signed_z']} | "
            f"diag={sw['mean_diagonal_advantage']} (p={sw['paired_wilcoxon_greater_p']})"
        )
    print("  B1 STRING-KG         | all_z=", s["baselines"]["B1_string_kg"]["by_subset"]["all"]["top100_mean_signed_z"],
          "| act_z=", s["baselines"]["B1_string_kg"]["by_subset"]["active_ge20"]["top100_mean_signed_z"])
    print("  B2 Jurkat S1 paired  | B2_z=", s["baselines"]["B2_nadig_jurkat_S1_paired"]["B2_nadig_jurkat"]["top100_mean_signed_z"],
          "| rescue_z=", s["baselines"]["B2_nadig_jurkat_S1_paired"]["flex_rescue_10x3p_on_same_s1_pairs"]["top100_mean_signed_z"])
    print("  B4 Generic Mean      | all_z=", s["baselines"]["B4_dev20_generic_mean"]["by_subset"]["all"]["top100_mean_signed_z"],
          "| act_z=", s["baselines"]["B4_dev20_generic_mean"]["by_subset"]["active_ge20"]["top100_mean_signed_z"])
