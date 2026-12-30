"""Deterministic local analyzer for Phase 2D (3-arm dev-20 ribosomal-rescue calibration)."""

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


def analyze_phase2d(
    *,
    panel_path: Path = Path("results/study1_prereveal_panel_lock.json"),
    dev20_outcomes_path: Path = Path("data/processed/dev20_de_outcomes.json"),
    jurkat_b2_path: Path = Path("data/processed/jurkat_b2_lookup_s1.json"),
    gpu_path: Path = Path("data/processed/phase2d_dev20_rescue_gpu.json"),
    kg_path: Path = DEFAULT_KG_PATH,
    output_path: Path = Path("results/phase2d_dev_rescue_summary.json"),
) -> dict[str, Any]:
    panel = json.loads(panel_path.read_text(encoding="utf-8"))
    dev_out = json.loads(dev20_outcomes_path.read_text(encoding="utf-8"))
    jurkat_b2 = json.loads(jurkat_b2_path.read_text(encoding="utf-8"))
    gpu = json.loads(gpu_path.read_text(encoding="utf-8"))
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))

    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    eval_genes = {r["gene"] for r in panel["records"] if r["split"] == "eval"}
    strata_by_gene = {r["gene"]: r["stratum"] for r in panel["records"]}
    assert dev_out["eval_genes_read_count"] == 0
    assert gpu["eval_genes_touched"] == []
    assert set(gpu["dev_genes_used"]) == set(dev_genes)
    assert set(dev_out["dev_genes_requested"]) == set(dev_genes)
    assert set(dev_genes).isdisjoint(eval_genes)

    de_genes = dev_out["de_measured_genes"]
    obs_z: dict[tuple[str, str], dict[str, float]] = {}
    obs_sig: dict[tuple[str, str], set[str]] = {}
    obs_nd: dict[tuple[str, str], int] = {}
    for row in dev_out["dev_outcomes"].values():
        g, st = row["target_gene"], row["culture_condition"]
        assert g not in eval_genes
        obs_z[(g, st)] = {de_genes[i]: float(z) for i, z in enumerate(row["zscore_vec"])}
        obs_sig[(g, st)] = set(row["sig_genes_fdr10"])
        obs_nd[(g, st)] = int(row["n_downstream_fdr10"])

    states = ["Rest", "Stim8hr"]
    recs = gpu["generation_records"]
    arms = sorted({r["arm"] for r in recs})

    arm_summaries: dict[str, Any] = {}
    for arm_name in arms:
        arm_recs = [r for r in recs if r["arm"] == arm_name]
        zero_dn_rate = sum(1 for r in arm_recs if len(r["down_genes"]) == 0) / max(len(arm_recs), 1)
        mean_toks = float(np.mean([r["output_tokens"] for r in arm_recs]))
        mean_up = float(np.mean([len(r["up_genes"]) for r in arm_recs]))
        mean_dn = float(np.mean([len(r["down_genes"]) for r in arm_recs]))

        preds_by_gs: dict[tuple[str, str], dict[str, float]] = {}
        rows_gs: list[dict[str, Any]] = []
        pred_act_stim: dict[str, float] = {}
        on_tgt_rates: list[float] = []
        nbr_recalls: list[float] = []

        for st in states:
            for g in dev_genes:
                sub = [r for r in arm_recs if r["culture_condition"] == st and r["target_gene"] == g]
                if not sub or (g, st) not in obs_z:
                    continue
                d1, _ = parse_string_kg_neighbors(g, kg_sentences)
                agg = aggregate_stage1_consensus(
                    [_to_parsed(r["up_genes"], r["down_genes"]) for r in sub],
                    target_gene=g,
                    string_neighbors=set(d1),
                )
                preds_by_gs[(g, st)] = agg["consensus_scores"]
                on_tgt_rates.append(agg["on_target_down_rate"])
                if agg["string_neighbor_recall"] is not None:
                    nbr_recalls.append(agg["string_neighbor_recall"])
                if st == "Stim8hr":
                    pred_act_stim[g] = agg["mean_total_degs"]
                sc = score_downstream_recovery(
                    agg["consensus_scores"],
                    obs_z[(g, st)],
                    target_gene=g,
                    top_k_values=(50, 100),
                    obs_sig_genes=obs_sig[(g, st)],
                )
                rows_gs.append(
                    {
                        "gene": g,
                        "stratum": strata_by_gene[g],
                        "state": st,
                        "n_downstream_obs": obs_nd[(g, st)],
                        "top100_sign_accuracy": sc["top100_sign_accuracy"],
                        "top100_mean_signed_z": sc["top100_mean_signed_z"],
                        "top50_mean_signed_z": sc["top50_mean_signed_z"],
                        "weighted_signed_enrichment": sc["weighted_signed_enrichment"],
                    }
                )

        def _mk(lst: list[dict[str, Any]], k: str) -> float | None:
            v = [float(x[k]) for x in lst if x[k] is not None]
            return round(float(np.mean(v)), 6) if v else None

        active_rows = [r for r in rows_gs if r["n_downstream_obs"] >= 20]
        s1_rows = [r for r in rows_gs if r["stratum"] == "S1_jurkat_seen"]
        s2_rows = [r for r in rows_gs if r["stratum"] == "S2_unseen_canonical_tcell"]
        switching = score_context_switching(preds_by_gs, obs_z, states=states, metric_key="top100_mean_signed_z")
        act_audit = score_activity_and_hallucination(
            pred_act_stim,
            {g: obs_nd[(g, "Stim8hr")] for g in dev_genes if (g, "Stim8hr") in obs_nd},
            strata_by_gene,
        )

        arm_summaries[arm_name] = {
            "n_generations": len(arm_recs),
            "n_gene_state_pairs_scored": len(rows_gs),
            "n_active_pairs_ge20": len(active_rows),
            "mean_output_tokens": round(mean_toks, 1),
            "mean_n_up": round(mean_up, 1),
            "mean_n_down": round(mean_dn, 1),
            "zero_down_collapse_rate": round(zero_dn_rate, 4),
            "mean_on_target_down_rate": round(float(np.mean(on_tgt_rates)), 4) if on_tgt_rates else None,
            "mean_string_1hop_recall": round(float(np.mean(nbr_recalls)), 4) if nbr_recalls else None,
            "all_top100_sign_accuracy": _mk(rows_gs, "top100_sign_accuracy"),
            "all_top100_mean_signed_z": _mk(rows_gs, "top100_mean_signed_z"),
            "all_weighted_signed_enrichment": _mk(rows_gs, "weighted_signed_enrichment"),
            "active_top100_sign_accuracy": _mk(active_rows, "top100_sign_accuracy"),
            "active_top100_mean_signed_z": _mk(active_rows, "top100_mean_signed_z"),
            "active_weighted_signed_enrichment": _mk(active_rows, "weighted_signed_enrichment"),
            "S1_jurkat_seen_top100_mean_signed_z": _mk(s1_rows, "top100_mean_signed_z"),
            "S2_unseen_tcell_top100_mean_signed_z": _mk(s2_rows, "top100_mean_signed_z"),
            "context_switching_rest_vs_stim8hr": switching,
            "activity_hallucination_stim8hr": act_audit,
        }

    # Dev baselines
    b1_rows, b2_rows = [], []
    for st in states:
        for g in dev_genes:
            if (g, st) not in obs_z:
                continue
            b1_rows.append(
                score_downstream_recovery(
                    build_string_kg_baseline_scores(g, kg_sentences), obs_z[(g, st)], g, top_k_values=(100,)
                )
            )
            if g in jurkat_b2:
                b2_rows.append(
                    score_downstream_recovery(
                        jurkat_b2[g]["top300_tstat"], obs_z[(g, st)], g, top_k_values=(100,)
                    )
                )

    def _agg_b(lst: list[dict[str, Any]]) -> dict[str, Any]:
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

    # Pick best rescue arm (between flex_rescue_10x3p and flex_rescue_parse_cd4)
    rescue_candidates = [a for a in arms if a != "raw_flex"]
    best_rescue = max(
        rescue_candidates,
        key=lambda a: (
            arm_summaries[a]["active_top100_mean_signed_z"] if arm_summaries[a]["active_top100_mean_signed_z"] is not None else -1e9,
            arm_summaries[a]["all_top100_mean_signed_z"] if arm_summaries[a]["all_top100_mean_signed_z"] is not None else -1e9,
        ),
    )

    # Exact Phase 3 two-arm cost estimates (220 eval genes x 3 states x M draws x 2 arms @ tok2048)
    tc = gpu["throughput_and_cost"]
    tps = float(tc["aggregate_tok_per_sec"])
    raw_tok = arm_summaries["raw_flex"]["mean_output_tokens"]
    res_tok = arm_summaries[best_rescue]["mean_output_tokens"]

    def _project_phase3(m_draws: int) -> dict[str, Any]:
        n_prompts_per_arm = 220 * 3 * m_draws
        est_raw_sec = (n_prompts_per_arm * raw_tok) / max(tps, 1e-6) + 90.0
        est_res_sec = (n_prompts_per_arm * res_tok) / max(tps, 1e-6) + 90.0
        est_both_usd = ((est_raw_sec + est_res_sec) / 3600.0) * L40S_ALL_RESOURCE_USD_PER_HOUR
        return {
            "eval_genes": 220,
            "states": ["Rest", "Stim8hr", "Stim48hr"],
            "m_ntc_per_state": m_draws,
            "prompts_per_arm": n_prompts_per_arm,
            "total_prompts_two_arms": 2 * n_prompts_per_arm,
            "est_raw_flex_usd": round((est_raw_sec / 3600.0) * L40S_ALL_RESOURCE_USD_PER_HOUR, 2),
            "est_rescue_arm_usd": round((est_res_sec / 3600.0) * L40S_ALL_RESOURCE_USD_PER_HOUR, 2),
            "est_combined_two_arms_usd": round(est_both_usd, 2),
            "est_combined_hours": round((est_raw_sec + est_res_sec) / 3600.0, 2),
        }

    summary = {
        "phase": "Study 1 Phase 2D (3-Arm Dev-20 Ribosomal-Rescue Calibration)",
        "blinding_status": "EVAL_220_GENES_100PCT_SEALED",
        "panel_sha256": panel["panel_sha256"],
        "dev20_extraction_panel_sha256": dev_out["panel_sha256"],
        "dev20_gpu_panel_sha256": gpu["input_hashes"]["panel_sha256"],
        "dev20_genes_identical_to_final_lock": set(dev_out["dev_genes_requested"]) == set(dev_genes),
        "dev_pair_coverage_of_40": f"{arm_summaries['raw_flex']['n_gene_state_pairs_scored']}/40",
        "gpu_throughput_and_cost": tc,
        "selected_rescue_arm_for_phase3": best_rescue,
        "arm_comparison": arm_summaries,
        "dev_baselines": {
            "B1_string_kg_lookup": _agg_b(b1_rows),
            "B2_nadig_jurkat_lookup_S1_dev": _agg_b(b2_rows),
        },
        "phase3_two_arm_projection_M6_3states_tok2048": _project_phase3(6),
        "phase3_two_arm_projection_M8_3states_tok2048": _project_phase3(8),
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    s = analyze_phase2d()
    print(f"=== PHASE 2D DEV-20 RESCUE CALIBRATION (coverage={s['dev_pair_coverage_of_40']}, winner={s['selected_rescue_arm_for_phase3']}) ===")
    for arm, a in s["arm_comparison"].items():
        print(
            f"  {arm:22s} | tok={a['mean_output_tokens']:6.1f} up/dn={a['mean_n_up']:5.1f}/{a['mean_n_down']:5.1f} | "
            f"zero_dn={a['zero_down_collapse_rate']*100:4.1f}% | -TGT={a['mean_on_target_down_rate']:.3f} | "
            f"all_z={a['all_top100_mean_signed_z']} (acc={a['all_top100_sign_accuracy']}) | "
            f"act_z={a['active_top100_mean_signed_z']} | diag={a['context_switching_rest_vs_stim8hr']['mean_diagonal_advantage']}"
        )
    b1 = s["dev_baselines"]["B1_string_kg_lookup"]
    b2 = s["dev_baselines"]["B2_nadig_jurkat_lookup_S1_dev"]
    print(f"  B1 STRING-KG           | z={b1['top100_mean_signed_z']} (acc={b1['top100_sign_accuracy']}, n={b1['n_pairs']})")
    print(f"  B2 Jurkat S1 dev       | z={b2['top100_mean_signed_z']} (acc={b2['top100_sign_accuracy']}, n={b2['n_pairs']})")
    p3 = s["phase3_two_arm_projection_M6_3states_tok2048"]
    print(
        f"Phase 3 2-Arm Projection (M=6, 3 states, tok2048): "
        f"raw=${p3['est_raw_flex_usd']:.2f} + {s['selected_rescue_arm_for_phase3']}=${p3['est_rescue_arm_usd']:.2f} "
        f"= ${p3['est_combined_two_arms_usd']:.2f} ({p3['est_combined_hours']:.2f} hr)"
    )
