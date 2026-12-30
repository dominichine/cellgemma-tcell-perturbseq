"""Deterministic local analysis of Study 1 Phase 2 (20-gene dev prompt calibration).

Compares:
  - Prompt Regime A (`unconditioned`, Delta = 0) vs. Regime B (`jurkat_global` prior)
  - Token budget `2048` vs. `4096` (paired exact truncation on the same 320 generations)
  - Stage-1 cis-excluded downstream recovery, Rest-vs-Stim8hr diagonal switching,
    and B1 STRING-KG / B2 Nadig Jurkat / B3 state-swapped baselines (strictly on the 20 dev genes!)
  - Projects exact all-resource Modal costs for Phase 3 (220 held-out eval genes x 3 states).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from tcell_perturb.baselines import build_string_kg_baseline_scores, parse_string_kg_neighbors
from tcell_perturb.cellgemma_serving import L40S_ALL_RESOURCE_USD_PER_HOUR, ParsedResidualOutput
from tcell_perturb.scoring import (
    aggregate_stage1_consensus,
    score_activity_and_hallucination,
    score_context_switching,
    score_downstream_recovery,
)

DEFAULT_KG_PATH = Path("/Users/dom/Projects/biological-counterexamples/data/reference_docs/hf_kg_sentences_resolved.json")


def _to_parsed(up: list[str], down: list[str]) -> ParsedResidualOutput:
    return ParsedResidualOutput(
        up_genes=tuple(up),
        down_genes=tuple(down),
        duplicate_same_sign_count=0,
        sign_conflict_count=0,
        conflicted_genes=(),
        unknown_gene_token_count=0,
        total_signed_tokens=len(up) + len(down),
    )


def analyze_phase2(
    *,
    panel_path: Path = Path("results/study1_prereveal_panel_lock.json"),
    dev20_outcomes_path: Path = Path("data/processed/dev20_de_outcomes.json"),
    jurkat_b2_path: Path = Path("data/processed/jurkat_b2_lookup_s1.json"),
    gpu_calib_path: Path = Path("data/processed/phase2_dev20_calib_gpu.json"),
    kg_path: Path = DEFAULT_KG_PATH,
    output_path: Path = Path("results/phase2_dev_calibration_summary.json"),
) -> dict[str, Any]:
    panel = json.loads(panel_path.read_text(encoding="utf-8"))
    dev_out = json.loads(dev20_outcomes_path.read_text(encoding="utf-8"))
    jurkat_b2 = json.loads(jurkat_b2_path.read_text(encoding="utf-8"))
    gpu = json.loads(gpu_calib_path.read_text(encoding="utf-8"))
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))

    # Blinding assertions: strictly dev20 only!
    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    eval_genes = {r["gene"] for r in panel["records"] if r["split"] == "eval"}
    strata_by_gene = {r["gene"]: r["stratum"] for r in panel["records"]}
    assert dev_out["eval_genes_read_count"] == 0
    assert gpu["eval_genes_touched"] == []
    assert set(gpu["dev_genes_used"]) == set(dev_genes)
    assert all(r["target_gene"] not in eval_genes for r in gpu["generation_records"])

    de_genes = dev_out["de_measured_genes"]
    obs_z_by_gs: dict[tuple[str, str], dict[str, float]] = {}
    obs_sig_by_gs: dict[tuple[str, str], set[str]] = {}
    obs_nd_by_gs: dict[tuple[str, str], int] = {}
    for _, row in dev_out["dev_outcomes"].items():
        g = row["target_gene"]
        st = row["culture_condition"]
        if g in eval_genes:
            raise RuntimeError(f"BLINDING VIOLATION: eval gene {g} in dev_outcomes!")
        obs_z_by_gs[(g, st)] = {de_genes[i]: float(z) for i, z in enumerate(row["zscore_vec"])}
        obs_sig_by_gs[(g, st)] = set(row["sig_genes_fdr10"])
        obs_nd_by_gs[(g, st)] = int(row["n_downstream_fdr10"])

    states = ["Rest", "Stim8hr"]
    recs = gpu["generation_records"]

    # Evaluate all 4 combinations: regime in (unconditioned, jurkat_global) x tok_cap in (2048, 4096)
    arm_summaries: dict[str, Any] = {}
    for regime in ("unconditioned", "jurkat_global"):
        for tok_cap in (2048, 4096):
            arm_name = f"{regime}__tok{tok_cap}"
            up_key = f"up_genes_{tok_cap}"
            dn_key = f"down_genes_{tok_cap}"

            preds_by_gs: dict[tuple[str, str], dict[str, float]] = {}
            per_gs_rows: list[dict[str, Any]] = []
            pred_activity_by_g_stim: dict[str, float] = {}
            on_target_rates: list[float] = []
            nbr_recalls: list[float] = []

            for st in states:
                for g in dev_genes:
                    sub_recs = [
                        r
                        for r in recs
                        if r["prompt_regime"] == regime and r["culture_condition"] == st and r["target_gene"] == g
                    ]
                    if not sub_recs or (g, st) not in obs_z_by_gs:
                        continue
                    d1, _ = parse_string_kg_neighbors(g, kg_sentences)
                    agg = aggregate_stage1_consensus(
                        [_to_parsed(r[up_key], r[dn_key]) for r in sub_recs],
                        target_gene=g,
                        string_neighbors=set(d1),
                    )
                    preds_by_gs[(g, st)] = agg["consensus_scores"]
                    on_target_rates.append(agg["on_target_down_rate"])
                    if agg["string_neighbor_recall"] is not None:
                        nbr_recalls.append(agg["string_neighbor_recall"])
                    if st == "Stim8hr":
                        pred_activity_by_g_stim[g] = agg["mean_total_degs"]

                    sc = score_downstream_recovery(
                        agg["consensus_scores"],
                        obs_z_by_gs[(g, st)],
                        target_gene=g,
                        top_k_values=(50, 100),
                        obs_sig_genes=obs_sig_by_gs[(g, st)],
                    )
                    per_gs_rows.append(
                        {
                            "gene": g,
                            "stratum": strata_by_gene[g],
                            "state": st,
                            "n_downstream_obs": obs_nd_by_gs[(g, st)],
                            "on_target_down_rate": agg["on_target_down_rate"],
                            "mean_total_degs_pred": round(agg["mean_total_degs"], 2),
                            "top100_sign_accuracy": sc["top100_sign_accuracy"],
                            "top100_mean_signed_z": sc["top100_mean_signed_z"],
                            "top50_mean_signed_z": sc["top50_mean_signed_z"],
                            "weighted_signed_enrichment": sc["weighted_signed_enrichment"],
                            "top100_sig_precision": sc["top100_sig_precision"],
                        }
                    )

            def _mean_key(rows_l: list[dict[str, Any]], k: str) -> float | None:
                vals = [float(r[k]) for r in rows_l if r[k] is not None]
                return round(float(np.mean(vals)), 6) if vals else None

            active_rows = [r for r in per_gs_rows if r["n_downstream_obs"] >= 20]
            switching = score_context_switching(
                preds_by_gs, obs_z_by_gs, states=states, metric_key="top100_mean_signed_z"
            )
            act_audit = score_activity_and_hallucination(
                pred_activity_by_g_stim,
                {g: obs_nd_by_gs[(g, "Stim8hr")] for g in dev_genes if (g, "Stim8hr") in obs_nd_by_gs},
                strata_by_gene,
            )

            arm_summaries[arm_name] = {
                "n_gene_state_pairs": len(per_gs_rows),
                "n_active_pairs_ge20_degs": len(active_rows),
                "mean_on_target_down_rate": round(float(np.mean(on_target_rates)), 4) if on_target_rates else None,
                "mean_string_1hop_recall": round(float(np.mean(nbr_recalls)), 4) if nbr_recalls else None,
                "all_pairs_top100_sign_accuracy": _mean_key(per_gs_rows, "top100_sign_accuracy"),
                "all_pairs_top100_mean_signed_z": _mean_key(per_gs_rows, "top100_mean_signed_z"),
                "all_pairs_top50_mean_signed_z": _mean_key(per_gs_rows, "top50_mean_signed_z"),
                "all_pairs_weighted_signed_enrichment": _mean_key(per_gs_rows, "weighted_signed_enrichment"),
                "active_pairs_top100_sign_accuracy": _mean_key(active_rows, "top100_sign_accuracy"),
                "active_pairs_top100_mean_signed_z": _mean_key(active_rows, "top100_mean_signed_z"),
                "active_pairs_weighted_signed_enrichment": _mean_key(active_rows, "weighted_signed_enrichment"),
                "context_switching_rest_vs_stim8hr": switching,
                "activity_hallucination_stim8hr": act_audit,
            }

    # Dev baselines (B1 STRING-KG & B2 Nadig Jurkat on S1 dev genes)
    b1_rows = []
    b2_rows = []
    for st in states:
        for g in dev_genes:
            if (g, st) not in obs_z_by_gs:
                continue
            b1_scores = build_string_kg_baseline_scores(g, kg_sentences)
            sc1 = score_downstream_recovery(b1_scores, obs_z_by_gs[(g, st)], g, top_k_values=(50, 100))
            b1_rows.append(sc1)
            if g in jurkat_b2:
                sc2 = score_downstream_recovery(
                    jurkat_b2[g]["top300_tstat"], obs_z_by_gs[(g, st)], g, top_k_values=(50, 100)
                )
                b2_rows.append(sc2)

    def _agg_sc(lst: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "n_pairs": len(lst),
            "top100_sign_accuracy": round(
                float(np.mean([x["top100_sign_accuracy"] for x in lst if x["top100_sign_accuracy"] is not None])), 6
            ) if lst else None,
            "top100_mean_signed_z": round(
                float(np.mean([x["top100_mean_signed_z"] for x in lst if x["top100_mean_signed_z"] is not None])), 6
            ) if lst else None,
            "weighted_signed_enrichment": round(
                float(np.mean([x["weighted_signed_enrichment"] for x in lst if x["weighted_signed_enrichment"] is not None])), 6
            ) if lst else None,
        }

    # Select winning regime by active-pair top100_mean_signed_z (tie-break: all-pair top100_mean_signed_z)
    ranked_arms = sorted(
        arm_summaries.items(),
        key=lambda kv: (
            kv[1]["active_pairs_top100_mean_signed_z"] if kv[1]["active_pairs_top100_mean_signed_z"] is not None else -1e9,
            kv[1]["all_pairs_top100_mean_signed_z"] if kv[1]["all_pairs_top100_mean_signed_z"] is not None else -1e9,
        ),
        reverse=True,
    )
    best_arm_name = ranked_arms[0][0]
    best_regime, best_tok_str = best_arm_name.split("__tok")

    # Project Phase 3 all-resource Modal costs (220 eval genes x 3 states = 660 pairs)
    tc = gpu["throughput_and_cost"]
    tok_per_sec = float(tc["aggregate_tok_per_sec"])
    regime_recs = [r for r in recs if r["prompt_regime"] == best_regime]
    mean_tok_4096 = float(np.mean([r["output_tokens"] for r in regime_recs]))
    mean_tok_2048 = float(np.mean([min(2048, int(r["output_tokens"])) for r in regime_recs]))
    phase3_scenarios = []
    for label, m_ntc, cap_tok, mean_t in (
        ("M6_3states_tok2048", 6, 2048, mean_tok_2048),
        ("M6_3states_tok4096", 6, 4096, mean_tok_4096),
        ("M8_3states_tok2048", 8, 2048, mean_tok_2048),
        ("M8_3states_tok4096", 8, 4096, mean_tok_4096),
    ):
        n_prompts = 220 * 3 * m_ntc
        est_sec = (n_prompts * mean_t) / max(tok_per_sec, 1e-6) + 90.0
        est_usd = (est_sec / 3600.0) * L40S_ALL_RESOURCE_USD_PER_HOUR
        phase3_scenarios.append(
            {
                "scenario": label,
                "m_ntc_per_state": m_ntc,
                "max_tokens": cap_tok,
                "total_eval_prompts": n_prompts,
                "est_hours": round(est_sec / 3600.0, 2),
                "est_all_resource_usd": round(est_usd, 2),
            }
        )

    summary = {
        "phase": "Study 1 Phase 2 Dev Calibration Summary (20 Dev Genes Only; 220 Eval Genes Sealed)",
        "blinding_status": "EVAL_220_GENES_100PCT_SEALED",
        "panel_sha256": panel["panel_sha256"],
        "gpu_throughput_and_cost": tc,
        "recommended_frozen_arm": best_arm_name,
        "recommended_regime": best_regime,
        "recommended_max_tokens": int(best_tok_str),
        "dev_arm_comparison": arm_summaries,
        "dev_baselines": {
            "B1_string_kg_lookup": _agg_sc(b1_rows),
            "B2_nadig_jurkat_lookup_S1_dev": _agg_sc(b2_rows),
        },
        "phase3_all_resource_cost_scenarios": phase3_scenarios,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    s = analyze_phase2()
    print("=== STUDY 1 PHASE 2 DEV CALIBRATION SUMMARY (20 DEV GENES ONLY) ===")
    print(f"Recommended arm: {s['recommended_frozen_arm']} (est GPU cost=${s['gpu_throughput_and_cost']['estimated_all_resource_usd']:.4f})")
    for name, a in s["dev_arm_comparison"].items():
        print(
            f"  {name:24s} | on-target={a['mean_on_target_down_rate']} | "
            f"all top100 z={a['all_pairs_top100_mean_signed_z']} (acc={a['all_pairs_top100_sign_accuracy']}) | "
            f"active top100 z={a['active_pairs_top100_mean_signed_z']} | "
            f"diag adv={a['context_switching_rest_vs_stim8hr']['mean_diagonal_advantage']}"
        )
    print(f"  B1 STRING-KG lookup      | top100 z={s['dev_baselines']['B1_string_kg_lookup']['top100_mean_signed_z']} (acc={s['dev_baselines']['B1_string_kg_lookup']['top100_sign_accuracy']})")
    print(f"  B2 Jurkat lookup (S1 dev)| top100 z={s['dev_baselines']['B2_nadig_jurkat_lookup_S1_dev']['top100_mean_signed_z']} (acc={s['dev_baselines']['B2_nadig_jurkat_lookup_S1_dev']['top100_sign_accuracy']})")
    print("Phase 3 Cost Scenarios (220 eval genes x 3 states @ $2.6244/hr):")
    for sc in s["phase3_all_resource_cost_scenarios"]:
        print(f"  {sc['scenario']:22s}: {sc['total_eval_prompts']:5d} prompts | {sc['est_hours']:.2f} hr | ${sc['est_all_resource_usd']:.2f}")
