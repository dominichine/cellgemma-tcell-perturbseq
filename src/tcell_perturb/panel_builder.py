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
    exclude_from_eval_genes: set[str] | frozenset[str] = frozenset(),
) -> dict[str, Any]:
    """Deterministically build the 240-gene 4-stratum pre-reveal panel (zero outcome peeking).

    When `exclude_from_eval_genes` is provided (e.g. genes historically inspected in an earlier
    dev calibration split or causal diagnostic), any colliding gene in an `eval` stratum is
    deterministically replaced from that stratum's (or S3 tercile's) remaining seeded permutation
    tail, keeping the `dev` split and all non-colliding `eval` selections invariant.
    """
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
    exclude_eval_up = {str(g).strip().upper() for g in exclude_from_eval_genes}

    def _draw_perm_split(
        genes_list: list[str], n_dev: int, n_eval: int
    ) -> tuple[list[str], list[str], list[str]]:
        n_need = n_dev + n_eval
        if len(genes_list) < n_need:
            raise ValueError(f"Insufficient candidates: need {n_need}, found {len(genes_list)}.")
        perm = rng.permutation(sorted(genes_list)).tolist()
        return sorted(perm[:n_dev]), list(perm[n_dev:n_need]), list(perm[n_need:])

    used_initial: set[str] = set()

    # S2 FIRST (so pre-registered canonical non-Jurkat T-cell regulators are prioritized cleanly)
    s2_candidates = sorted(
        {
            g
            for g in CANONICAL_TCELL_REGULATOR_POOL
            if g in gene_max_expr
            and g not in jurkat_up
            and gene_max_expr[g] >= min_expressed_log1p
        }
    )
    s2_dev, s2_eval_raw, s2_backup = _draw_perm_split(s2_candidates, s2_counts[0], s2_counts[1])
    used_initial.update(s2_dev)
    used_initial.update(s2_eval_raw)

    # S1: Jurkat-seen expressed genes
    s1_all = [
        g
        for g in eligible_set
        if g not in used_initial and g in jurkat_up and gene_max_expr[g] >= min_expressed_log1p
    ]
    s1_dev, s1_eval_raw, s1_backup = _draw_perm_split(s1_all, s1_counts[0], s1_counts[1])
    used_initial.update(s1_dev)
    used_initial.update(s1_eval_raw)

    # S3: Unbiased random expressed unseen genes balanced across 3 NTC expression terciles
    s3_pool = sorted(
        g
        for g in eligible_set
        if g not in used_initial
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
    s3_backup_by_tercile: dict[str, list[str]] = {}
    per_t_base = n_s3_total // 3
    per_t_rem = n_s3_total % 3
    for t_idx, t_arr in enumerate(terciles):
        t_label = f"S3_tercile_{t_idx + 1}"
        take = per_t_base + (1 if t_idx < per_t_rem else 0)
        t_perm = rng.permutation(sorted(str(x) for x in t_arr.tolist())).tolist()
        for g in t_perm[:take]:
            s3_chosen.append((g, t_label))
        s3_backup_by_tercile[t_label] = list(t_perm[take:])
    tercile_map = dict(s3_chosen)
    s3_genes_perm = rng.permutation(sorted(tercile_map.keys())).tolist()
    s3_dev = sorted(s3_genes_perm[:n_s3_dev])
    s3_eval_raw = list(s3_genes_perm[n_s3_dev:n_s3_total])
    used_initial.update(s3_dev)
    used_initial.update(s3_eval_raw)

    # S4: Unexpressed negative controls (absent from top-1000 Source in all states, bottom NTC expr, rich STRING KG)
    s4_pool = sorted(
        g
        for g in eligible_set
        if g not in used_initial
        and g not in top1000_up
        and gene_max_expr[g] <= max_unexpressed_log1p
        and count_string_triples(kg_sentences[g]) >= min_string_triples_s4
    )
    s4_dev, s4_eval_raw, s4_backup = _draw_perm_split(s4_pool, s4_counts[0], s4_counts[1])
    used_initial.update(s4_dev)
    used_initial.update(s4_eval_raw)

    # Deterministic in-stratum replacement of any eval gene in `exclude_from_eval_genes`
    forbidden: set[str] = set(used_initial) | exclude_eval_up
    replaced_eval_events: list[dict[str, str]] = []

    def _replace_excluded(
        stratum_name: str, eval_list: list[str], backup_pool: list[str]
    ) -> list[str]:
        if not exclude_eval_up:
            return sorted(eval_list)
        out: list[str] = []
        cursor = 0
        for g in eval_list:
            if g not in exclude_eval_up:
                out.append(g)
                continue
            replacement = None
            while cursor < len(backup_pool):
                cand = backup_pool[cursor]
                cursor += 1
                if cand not in forbidden:
                    replacement = cand
                    break
            if replacement is None:
                raise ValueError(
                    f"Insufficient backup candidates in {stratum_name} to replace excluded eval gene {g}."
                )
            forbidden.add(replacement)
            out.append(replacement)
            replaced_eval_events.append(
                {"stratum": stratum_name, "excluded_gene": g, "replacement_gene": replacement}
            )
        return sorted(out)

    s2_eval = _replace_excluded("S2_unseen_canonical_tcell", s2_eval_raw, s2_backup)
    s1_eval = _replace_excluded("S1_jurkat_seen", s1_eval_raw, s1_backup)

    # For S3, replace excluded eval genes from the SAME expression tercile backup tail
    s3_eval_out: list[str] = []
    if not exclude_eval_up:
        s3_eval_out = sorted(s3_eval_raw)
    else:
        t_cursors = {k: 0 for k in s3_backup_by_tercile}
        for g in s3_eval_raw:
            if g not in exclude_eval_up:
                s3_eval_out.append(g)
                continue
            t_label = tercile_map[g]
            b_pool = s3_backup_by_tercile[t_label]
            replacement = None
            while t_cursors[t_label] < len(b_pool):
                cand = b_pool[t_cursors[t_label]]
                t_cursors[t_label] += 1
                if cand not in forbidden:
                    replacement = cand
                    break
            if replacement is None:
                raise ValueError(
                    f"Insufficient backup candidates in S3 ({t_label}) to replace excluded eval gene {g}."
                )
            forbidden.add(replacement)
            tercile_map[replacement] = t_label
            s3_eval_out.append(replacement)
            replaced_eval_events.append(
                {"stratum": "S3_unbiased_expressed_unseen", "excluded_gene": g, "replacement_gene": replacement}
            )
        s3_eval_out.sort()
    s3_eval = s3_eval_out

    s4_eval = _replace_excluded("S4_unexpressed_neg_control", s4_eval_raw, s4_backup)

    panel_records: list[dict[str, Any]] = []

    def _add_records(
        genes_sub: Sequence[str],
        stratum: str,
        split: str,
        subtag_fn,
    ) -> None:
        for g in genes_sub:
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
    _add_records(s3_dev, "S3_unbiased_expressed_unseen", "dev", lambda g: tercile_map[g])
    _add_records(s3_eval, "S3_unbiased_expressed_unseen", "eval", lambda g: tercile_map[g])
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
    final_dev = {r["gene"] for r in panel_records if r["split"] == "dev"}
    final_eval = {r["gene"] for r in panel_records if r["split"] == "eval"}
    assert final_dev.isdisjoint(final_eval)
    assert final_eval.isdisjoint(exclude_eval_up)

    manifest_core = {
        "seed": int(seed),
        "states_used_for_ntc_expression": states,
        "excluded_from_eval_genes": sorted(exclude_eval_up),
        "eval_exclusion_replacements": replaced_eval_events,
        "n_total": len(panel_records),
        "n_dev": len(final_dev),
        "n_eval": len(final_eval),
        "records": panel_records,
    }
    panel_sha = hashlib.sha256(
        json.dumps(manifest_core, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    manifest_core["panel_sha256"] = panel_sha
    manifest_core["blinding_status"] = "PRE_REVEAL_ONLY_ZERO_DE_OUTCOMES_ACCESSED"
    return manifest_core
