"""Pre-committed non-trivial baselines for Study 1 (GSE314342).

  - B1 (`string_kg_baseline`): Direct 1-hop & 2-hop STRING interactome neighbors parsed directly
    from CellGemma's `kg_sentences.json` (signed via baseline NTC co-expression or negative sign
    expectation for pathway disruption) — proves whether CellGemma does real transcriptional
    reasoning beyond echoing its prompt KG.
  - B2 (`jurkat_lookup_baseline`): Published Nadig/Replogle Jurkat CRISPRi DE vectors (on Stratum S1).
  - B3 (`state_swapped_control`): CellGemma scored with mismatched activation state (`Rest` vs `Stim`).
  - B4 (`generic_mean_baseline`): Cross-gene average DESeq2 z-score vector estimated strictly on the
    20 disjoint development genes.
"""

from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np


def parse_string_kg_neighbors(
    target_gene: str,
    kg_sentences: Mapping[str, str],
) -> tuple[list[str], list[str]]:
    """Extract ordered 1-hop (direct) and 2-hop (partner-partner) STRING genes from `kg_sentences.json`."""
    sym = target_gene.strip().upper()
    raw = kg_sentences.get(sym, "")
    direct: list[str] = []
    two_hop: list[str] = []
    seen_direct: set[str] = {sym}
    seen_two: set[str] = {sym}

    for line in raw.strip().splitlines()[1:]:
        parts = line.strip().split()
        if len(parts) < 3:
            continue
        g1, g2 = parts[0].upper(), parts[-1].upper()
        if g1 == sym and g2 not in seen_direct:
            seen_direct.add(g2)
            direct.append(g2)
        elif g2 == sym and g1 not in seen_direct:
            seen_direct.add(g1)
            direct.append(g1)
        else:
            for g in (g1, g2):
                if g not in seen_direct and g not in seen_two:
                    seen_two.add(g)
                    two_hop.append(g)
    return direct, two_hop


def build_string_kg_baseline_scores(
    target_gene: str,
    kg_sentences: Mapping[str, str],
    *,
    sign_map: Mapping[str, float] | None = None,
) -> dict[str, float]:
    """Build B1 STRING-KG lookup prediction vector (1-hop weight 1.0, 2-hop weight 0.5).

    If `sign_map` (e.g. baseline NTC Pearson correlation with `target_gene` multiplied by -1 to
    reflect knockdown disruption of positively co-expressed partners) is supplied, applies those
    signs; otherwise assigns uniform negative disruption sign `-1.0` to pathway partners.
    """
    direct, two_hop = parse_string_kg_neighbors(target_gene, kg_sentences)
    scores: dict[str, float] = {}
    for rank, g in enumerate(direct):
        sgn = -1.0 if sign_map is None else (1.0 if float(sign_map.get(g, -1.0)) >= 0.0 else -1.0)
        scores[g] = sgn * (1.0 / (1.0 + 0.05 * rank))
    for rank, g in enumerate(two_hop):
        if g in scores:
            continue
        sgn = -1.0 if sign_map is None else (1.0 if float(sign_map.get(g, -1.0)) >= 0.0 else -1.0)
        scores[g] = sgn * (0.5 / (1.0 + 0.05 * rank))
    return scores


def build_generic_mean_baseline(
    dev_obs_zscores_list: Sequence[Mapping[str, float]],
    *,
    measured_genes: Sequence[str],
) -> dict[str, float]:
    """Build B4 generic cross-gene mean perturbation vector strictly from dev-gene outcomes."""
    if not dev_obs_zscores_list:
        raise ValueError("dev_obs_zscores_list must be non-empty.")
    mat = np.zeros((len(dev_obs_zscores_list), len(measured_genes)), dtype=np.float64)
    for i, zmap in enumerate(dev_obs_zscores_list):
        for j, g in enumerate(measured_genes):
            v = float(zmap.get(g, 0.0))
            if not np.isfinite(v):
                raise ValueError(f"Non-finite dev z-score for gene {g}.")
            mat[i, j] = v
    means = mat.mean(axis=0)
    return {g: float(means[j]) for j, g in enumerate(measured_genes)}
