"""Build and cryptographically lock the Study 1 240-gene pre-reveal panel (zero outcome peeking)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from tcell_perturb.panel_builder import (
    CANONICAL_TCELL_REGULATOR_POOL,
    build_prereveal_panel,
    count_string_triples,
)

DEFAULT_KG_PATH = Path("/Users/dom/Projects/biological-counterexamples/data/reference_docs/hf_kg_sentences_resolved.json")
EXPECTED_KG_SHA256 = "789851c4a58e60f2affce93b10bcafddb6b30000aeba1f62714a02afd1e697d3"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def run_build_panel(
    *,
    catalog_path: Path = Path("data/processed/prereveal_gene_catalog.json"),
    phase1_audit_path: Path = Path("results/phase1b_qc_and_rescue_ref_audit.json"),
    kg_path: Path = DEFAULT_KG_PATH,
    config_path: Path = Path("configs/study1_config.json"),
    historical_dev_audit_path: Path = Path("results/phase2_dev20_gpu_audit.json"),
    output_path: Path = Path("results/study1_prereveal_panel_lock.json"),
) -> dict[str, Any]:
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    p1 = json.loads(phase1_audit_path.read_text(encoding="utf-8"))

    # Verify SHA-256 of both downloaded catalog and cached kg_sentences.json
    cat_sha = _sha256_file(catalog_path)
    expected_cat_sha = p1.get("updated_catalog_sha256") or p1["extracted_file_sha256s"]["prereveal_gene_catalog_json"]
    if cat_sha != expected_cat_sha:
        raise ValueError(f"Catalog SHA mismatch: {cat_sha} != {expected_cat_sha}")
    kg_sha = _sha256_file(kg_path)
    if kg_sha != EXPECTED_KG_SHA256:
        raise ValueError(f"kg_sentences.json SHA mismatch: {kg_sha} != {EXPECTED_KG_SHA256}")

    # Collect every gene whose DE outcome or diagnostic prompt was ever inspected in Phase 2 / 2C
    # so ZERO historically exposed genes can enter the locked 220-gene held-out eval split.
    exclude_from_eval: set[str] = {"MYC"}
    if historical_dev_audit_path.exists():
        old_dev_audit = json.loads(historical_dev_audit_path.read_text(encoding="utf-8"))
        exclude_from_eval.update(str(g).upper() for g in old_dev_audit.get("dev_genes_used", []))

    catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))

    # Strictly pre-reveal eligibility: clean non-bidirectional sgRNA + purely technical surviving cell count
    # (`keep_min_cells` & `keep_total_counts`, >=2 donors & >=100 cells across all 3 states; ZERO DE outcomes!) + in KG
    tech_qc_genes = set(
        catalog.get("genes_passing_tech_min_cells_all3_states")
        or catalog["genes_present_all3_states_in_pb_obs"]
    )
    eligible = sorted(
        set(catalog["clean_library_genes"])
        & tech_qc_genes
        & set(catalog["canonical_genes"])
    )
    ntc_expr = catalog["ntc_mean_log1p_by_state"]
    top1000_union = set(catalog["ntc_top1000_union"])
    jurkat_genes = set(catalog["nadig_jurkat_perturbed_genes"])
    k562_genes = set(catalog["replogle_k562_perturbed_genes"])

    # Diagnostics on candidate pool sizes BEFORE drawing (purely NTC baseline + external training overlap)
    states = sorted(ntc_expr.keys())
    max_expr = {g: max(float(ntc_expr[s].get(g, 0.0)) for s in states) for g in eligible}

    # Check how many canonical T-cell regulators are expressed at threshold 0.15 vs 0.05
    s2_at_015 = [
        g for g in CANONICAL_TCELL_REGULATOR_POOL
        if g in max_expr and g not in jurkat_genes and max_expr[g] >= 0.15
    ]
    min_expr_thr = 0.15 if len(set(s2_at_015)) >= 90 else 0.05

    s4_at_001 = [
        g for g in eligible
        if g not in top1000_union and max_expr[g] <= 0.01 and count_string_triples(kg_sentences[g]) >= 10
    ]
    max_unexpr_thr = 0.01 if len(s4_at_001) >= 30 else 0.03

    strata_cfg = cfg["panel_design"]["strata"]
    panel = build_prereveal_panel(
        eligible_library_genes=eligible,
        ntc_mean_log1p_by_state=ntc_expr,
        ntc_top1000_union=top1000_union,
        kg_sentences=kg_sentences,
        jurkat_perturbed_genes=jurkat_genes,
        k562_perturbed_genes=k562_genes,
        seed=int(cfg["panel_design"]["random_seed"]),
        s1_counts=(strata_cfg["S1_jurkat_seen"]["dev"], strata_cfg["S1_jurkat_seen"]["eval"]),
        s2_counts=(strata_cfg["S2_unseen_canonical_tcell"]["dev"], strata_cfg["S2_unseen_canonical_tcell"]["eval"]),
        s3_counts=(strata_cfg["S3_unbiased_expressed_unseen"]["dev"], strata_cfg["S3_unbiased_expressed_unseen"]["eval"]),
        s4_counts=(strata_cfg["S4_unexpressed_neg_control"]["dev"], strata_cfg["S4_unexpressed_neg_control"]["eval"]),
        min_expressed_log1p=min_expr_thr,
        max_unexpressed_log1p=max_unexpr_thr,
        min_string_triples_s4=int(cfg["panel_design"]["min_string_triples_for_s4"]),
        exclude_from_eval_genes=exclude_from_eval,
    )
    panel["source_hashes"] = {
        "prereveal_gene_catalog_sha256": cat_sha,
        "kg_sentences_sha256": kg_sha,
    }
    panel["thresholds_applied"] = {
        "min_expressed_log1p": min_expr_thr,
        "max_unexpressed_log1p": max_unexpr_thr,
        "technical_min_cells_qc_applied": "genes_passing_tech_min_cells_all3_states" in catalog,
        "eligible_pool_total": len(eligible),
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(panel, indent=2) + "\n", encoding="utf-8")
    return panel


if __name__ == "__main__":
    p = run_build_panel()
    print("=== STUDY 1 PRE-REVEAL PANEL LOCKED ===")
    print(f"Total: {p['n_total']} (dev={p['n_dev']}, eval={p['n_eval']}) | panel_sha256={p['panel_sha256'][:16]}...")
    print(f"Thresholds: {p['thresholds_applied']}")
    from collections import Counter

    c = Counter((r["stratum"], r["split"], r["subtag"]) for r in p["records"])
    for k, v in sorted(c.items()):
        print(f"  {k[0]:32s} | {k[1]:4s} | {k[2]:32s} : {v}")
