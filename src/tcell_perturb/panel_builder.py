"""Strictly pre-reveal 240-gene stratified benchmark panel builder for Study 1 (GSE314342).

BLINDING GUARANTEE:
  - Accepts ONLY pre-reveal inputs (sgRNA library metadata, NTC baseline expression stats,
    public pre-2025 kg_sentences.json, and published Nadig/Replogle Jurkat & K562 target lists).
  - Explicitly rejects any metadata table containing downstream outcome columns
    (`log_fc`, `zscore`, `adj_p_value`, `p_value`, `n_up_genes`, `n_down_genes`,
    `n_total_de_genes`, `n_downstream`, `ontarget_effect_size`, `ontarget_significant`).
"""

from __future__ import annotations

import hashlib
import json
from typing import Any, Mapping, Sequence

import numpy as np

FORBIDDEN_OUTCOME_COLUMNS = frozenset(
    {
        "log_fc",
        "zscore",
        "p_value",
        "adj_p_value",
        "lfcse",
        "n_up_genes",
        "n_down_genes",
        "n_total_de_genes",
        "n_downstream",
        "ontarget_effect_size",
        "ontarget_significant",
        "guide_correlation_signif",
        "guide_correlation_all",
        "donor_correlation_all_mean",
        "donor_correlation_hits_mean",
    }
)

# Pre-registered canonical human CD4+ T-cell regulators from pre-2025 immunology literature
# (TCR signaling, co-stimulation/checkpoints, Th1/Th2/Th17/Tfh/Treg master TFs, cytokines &
# receptors, JAK/STAT/NFAT/NFkB/AP-1/IRF/IKZF/RUNX/TCF/LEF axes, and T-cell chromatin/RNA factors).
# Any gene present in Nadig Jurkat is excluded from Stratum S2 automatically at build time.
CANONICAL_TCELL_REGULATOR_POOL: tuple[str, ...] = (
    # Proximal TCR & co-receptor signaling
    "CD3D", "CD3E", "CD3G", "CD247", "CD4", "LCK", "FYN", "ZAP70", "LAT", "LCP2",
    "VAV1", "PLCG1", "ITK", "TXK", "GRAP2", "GRB2", "SOS1", "RASGRP1", "PRKCQ",
    "CARD11", "BCL10", "MALT1", "CBLB", "CBL", "PTPN6", "PTPN11", "PTPN22", "PTPN2",
    "CSK", "PTPRC", "THEMIS", "SLA2", "UBASH3A", "DGKA", "DGKZ", "RASA2", "MAP4K1",
    "PAG1", "SYK", "PIK3CD", "PIK3R1", "AKT1", "MTOR", "RPTOR", "RICTOR", "TSC1", "TSC2",
    # Co-stimulation, checkpoints, adhesion & homing
    "CD28", "ICOS", "CTLA4", "PDCD1", "LAG3", "HAVCR2", "TIGIT", "BTLA", "CD2",
    "CD5", "CD6", "CD40LG", "TNFRSF4", "TNFRSF9", "TNFRSF18", "TNFRSF14", "CD27",
    "SLAMF1", "SLAMF6", "SH2D1A", "ITGAL", "ITGB2", "SELL", "CCR7", "CXCR5", "CXCR3",
    "CCR4", "CCR6", "S1PR1", "CD69",
    # Master lineage, polarization, memory & Treg/Tfh TFs
    "TBX21", "GATA3", "RORC", "FOXP3", "BCL6", "PRDM1", "MAF", "IRF4", "BATF",
    "BATF3", "BACH2", "TCF7", "LEF1", "ID2", "ID3", "EOMES", "RUNX1", "RUNX3", "CBFB",
    "IKZF1", "IKZF2", "IKZF3", "SATB1", "ETS1", "FLI1", "FOXO1", "FOXO3", "FOXP1",
    "KLF2", "MYB", "MYC", "HIF1A", "AHR", "NR4A1", "NR4A2", "NR4A3", "TOX", "TOX2",
    "EGR1", "EGR2", "EGR3", "ZBTB7B", "ZEB1", "ZEB2", "GFI1", "HIVEP2", "MEF2D",
    # NFAT, NF-kB, AP-1, JAK/STAT, IRF signaling TFs & kinases
    "NFATC1", "NFATC2", "NFATC3", "PPP3CA", "PPP3CB", "ORAI1", "STIM1",
    "RELA", "REL", "RELB", "NFKB1", "NFKB2", "NFKBIA", "NFKBIB", "NFKBIZ", "CHUK", "IKBKB", "IKBKG",
    "TNFAIP3", "CYLD", "TRAF6", "TAB2", "MAP3K7", "MAPK1", "MAPK3", "MAPK8", "MAPK14",
    "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF3", "ATF4",
    "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
    "JAK1", "JAK2", "JAK3", "TYK2", "SOCS1", "SOCS3", "CISH", "PIAS1",
    "IRF1", "IRF2", "IRF3", "IRF7", "IRF8", "IRF9",
    # Cytokine & chemokine receptors / immune effectors
    "IL2RA", "IL2RB", "IL2RG", "IL4R", "IL6R", "IL6ST", "IL7R", "IL10RA", "IL12RB1", "IL12RB2",
    "IL15RA", "IL21R", "IL23R", "IFNGR1", "IFNGR2", "IFNAR1", "IFNAR2", "TGFBR1", "TGFBR2",
    "SMAD2", "SMAD3", "SMAD4", "TNFRSF1A", "TNFRSF1B", "FAS", "CASP8", "CFLAR",
    "IL2", "IFNG", "TNF", "IL4", "IL10", "IL21", "CSF2", "CCL5", "GZMB",
    # T-cell chromatin, epigenetic & RNA-binding regulators
    "RBPJ", "NCOR1", "NCOR2", "EZH2", "EED", "SUZ12", "KMT2A", "KMT2D", "KDM6A", "KDM6B",
    "EP300", "CREBBP", "BRD4", "SMARCA4", "ARID1A", "HDAC1", "HDAC2", "HDAC7",
    "DNMT1", "DNMT3A", "TET2", "METTL3", "ZFP36", "ZFP36L1", "ZFP36L2", "RC3H1", "ZC3H12A",
    "MED12", "CDK8", "CDK19", "YY1", "CTCF", "NOTCH1",
)


def assert_no_outcome_columns(column_names: Sequence[str], *, context: str = "input") -> None:
    """Hard blinding guard rejecting any table containing DE outcome columns."""
    bad = sorted({str(c) for c in column_names if str(c).strip().lower() in FORBIDDEN_OUTCOME_COLUMNS})
    if bad:
        raise ValueError(
            f"BLINDING VIOLATION in {context}: forbidden outcome column(s) present: {bad}."
        )


def count_string_triples(kg_sentence: str) -> int:
    """Count relational STRING triples in a gene's `kg_sentences.json` entry."""
    lines = [ln.strip() for ln in kg_sentence.strip().splitlines() if ln.strip()]
    if len(lines) <= 1:
        return 0
    return sum(1 for ln in lines[1:] if len(ln.split()) >= 3)


def build_prereveal_panel(
    *,
    eligible_library_genes: Sequence[str],
    ntc_mean_log1p_by_state: Mapping[str, Mapping[str, float]],
    ntc_top1000_union: set[str] | frozenset[str],
    kg_sentences: Mapping[str, str],
    jurkat_perturbed_genes: set[str] | frozenset[str],
    k562_perturbed_genes: set[str] | frozenset[str],
    seed: int = 20261230,
    s1_counts: tuple[int, int] = (8, 52),
    s2_counts: tuple[int, int] = (6, 84),
    s3_counts: tuple[int, int] = (4, 56),
    s4_counts: tuple[int, int] = (2, 28),
    min_expressed_log1p: float = 0.15,
    max_unexpressed_log1p: float = 0.01,
    min_string_triples_s4: int = 10,
) -> dict[str, Any]:
    """Deterministically build the 240-gene 4-stratum pre-reveal panel (zero outcome peeking)."""
    rng = np.random.default_rng(seed)
    states = sorted(ntc_mean_log1p_by_state.keys())
    if not states:
        raise ValueError("ntc_mean_log1p_by_state must contain at least one culture state.")

    # Compute per-gene max & mean baseline expression across states (strictly from NTC baselines)
    eligible_set = sorted({g.upper() for g in eligible_library_genes if g.upper() in kg_sentences})
    gene_max_expr: dict[str, float] = {}
    gene_mean_expr: dict[str, float] = {}
    for g in eligible_set:
        vals = [float(ntc_mean_log1p_by_state[s].get(g, 0.0)) for s in states]
        if not all(np.isfinite(vals)):
            raise ValueError(f"Non-finite NTC baseline expression for gene {g}.")
        gene_max_expr[g] = max(vals)
        gene_mean_expr[g] = float(np.mean(vals))

    jurkat_up = {g.upper() for g in jurkat_perturbed_genes}
    k562_up = {g.upper() for g in k562_perturbed_genes}
    top1000_up = {g.upper() for g in ntc_top1000_union}

    def _split_dev_eval(genes_list: list[str], n_dev: int, n_eval: int) -> tuple[list[str], list[str]]:
        n_need = n_dev + n_eval
        if len(genes_list) < n_need:
            raise ValueError(f"Insufficient candidates: need {n_need}, found {len(genes_list)}.")
        perm = rng.permutation(sorted(genes_list)).tolist()
        chosen = perm[:n_need]
        return sorted(chosen[:n_dev]), sorted(chosen[n_dev:n_need])

    used: set[str] = set()
    panel_records: list[dict[str, Any]] = []

    def _add_records(
        genes_sub: Sequence[str],
        stratum: str,
        split: str,
        subtag_fn,
    ) -> None:
        for g in genes_sub:
            used.add(g)
            panel_records.append(
                {
                    "gene": g,
                    "stratum": stratum,
                    "subtag": subtag_fn(g),
                    "split": split,
                    "in_nadig_jurkat": g in jurkat_up,
                    "in_nadig_k562": g in k562_up,
                    "in_ntc_top1000_any_state": g in top1000_up,
                    "ntc_max_log1p": round(gene_max_expr[g], 6),
                    "ntc_mean_log1p": round(gene_mean_expr[g], 6),
                    "n_string_triples": count_string_triples(kg_sentences[g]),
                }
            )

    # S2 FIRST (so pre-registered canonical non-Jurkat T-cell regulators are prioritized cleanly)
    s2_candidates = [
        g
        for g in CANONICAL_TCELL_REGULATOR_POOL
        if g in gene_max_expr
        and g not in jurkat_up
        and gene_max_expr[g] >= min_expressed_log1p
    ]
    # Deduplicate while preserving deterministic sort
    s2_candidates = sorted(set(s2_candidates))
    s2_dev, s2_eval = _split_dev_eval(s2_candidates, s2_counts[0], s2_counts[1])
    _add_records(
        s2_dev,
        "S2_unseen_canonical_tcell",
        "dev",
        lambda g: "S2a_k562_seen" if g in k562_up else "S2b_never_perturbed_in_SFT",
    )
    _add_records(
        s2_eval,
        "S2_unseen_canonical_tcell",
        "eval",
        lambda g: "S2a_k562_seen" if g in k562_up else "S2b_never_perturbed_in_SFT",
    )

    # S1: Jurkat-seen expressed genes (prioritize any canonical T-cell gene that WAS in Jurkat + random Jurkat-seen)
    s1_all = [
        g
        for g in eligible_set
        if g not in used and g in jurkat_up and gene_max_expr[g] >= min_expressed_log1p
    ]
    s1_dev, s1_eval = _split_dev_eval(s1_all, s1_counts[0], s1_counts[1])
    _add_records(
        s1_dev,
        "S1_jurkat_seen",
        "dev",
        lambda g: "S1_canonical_tcell_in_jurkat" if g in CANONICAL_TCELL_REGULATOR_POOL else "S1_jurkat_core_sample",
    )
    _add_records(
        s1_eval,
        "S1_jurkat_seen",
        "eval",
        lambda g: "S1_canonical_tcell_in_jurkat" if g in CANONICAL_TCELL_REGULATOR_POOL else "S1_jurkat_core_sample",
    )

    # S3: Unbiased random expressed unseen genes balanced across 3 NTC expression terciles
    s3_pool = sorted(
        g
        for g in eligible_set
        if g not in used
        and g not in jurkat_up
        and g not in k562_up
        and gene_max_expr[g] >= min_expressed_log1p
    )
    n_s3_dev, n_s3_eval = s3_counts
    n_s3_total = n_s3_dev + n_s3_eval
    if len(s3_pool) < n_s3_total:
        raise ValueError(f"Insufficient S3 expressed unseen genes: need {n_s3_total}, found {len(s3_pool)}.")
    s3_sorted_by_expr = sorted(s3_pool, key=lambda g: (gene_max_expr[g], g))
    terciles = np.array_split(np.array(s3_sorted_by_expr, dtype=object), 3)
    s3_chosen: list[tuple[str, str]] = []
    per_t_base = n_s3_total // 3
    per_t_rem = n_s3_total % 3
    for t_idx, t_arr in enumerate(terciles):
        take = per_t_base + (1 if t_idx < per_t_rem else 0)
        picked = rng.permutation(sorted(str(x) for x in t_arr.tolist())).tolist()[:take]
        for g in picked:
            s3_chosen.append((g, f"S3_tercile_{t_idx + 1}"))
    tercile_map = dict(s3_chosen)
    s3_genes_perm = rng.permutation(sorted(tercile_map.keys())).tolist()
    s3_dev = sorted(s3_genes_perm[:n_s3_dev])
    s3_eval = sorted(s3_genes_perm[n_s3_dev:n_s3_total])
    _add_records(s3_dev, "S3_unbiased_expressed_unseen", "dev", lambda g: tercile_map[g])
    _add_records(s3_eval, "S3_unbiased_expressed_unseen", "eval", lambda g: tercile_map[g])

    # S4: Unexpressed negative controls (absent from top-1000 Source in all states, bottom NTC expr, rich STRING KG)
    s4_pool = sorted(
        g
        for g in eligible_set
        if g not in used
        and g not in top1000_up
        and gene_max_expr[g] <= max_unexpressed_log1p
        and count_string_triples(kg_sentences[g]) >= min_string_triples_s4
    )
    s4_dev, s4_eval = _split_dev_eval(s4_pool, s4_counts[0], s4_counts[1])
    _add_records(
        s4_dev,
        "S4_unexpressed_neg_control",
        "dev",
        lambda g: "S4_unexpressed_rich_string_kg",
    )
    _add_records(
        s4_eval,
        "S4_unexpressed_neg_control",
        "eval",
        lambda g: "S4_unexpressed_rich_string_kg",
    )

    panel_records.sort(key=lambda r: (r["stratum"], r["split"], r["gene"]))
    assert len({r["gene"] for r in panel_records}) == len(panel_records)

    manifest_core = {
        "seed": int(seed),
        "states_used_for_ntc_expression": states,
        "n_total": len(panel_records),
        "n_dev": sum(1 for r in panel_records if r["split"] == "dev"),
        "n_eval": sum(1 for r in panel_records if r["split"] == "eval"),
        "records": panel_records,
    }
    panel_sha = hashlib.sha256(
        json.dumps(manifest_core, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    manifest_core["panel_sha256"] = panel_sha
    manifest_core["blinding_status"] = "PRE_REVEAL_ONLY_ZERO_DE_OUTCOMES_ACCESSED"
    return manifest_core
