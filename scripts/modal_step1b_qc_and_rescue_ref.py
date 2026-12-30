"""Study 1 Phase 1B (CPU-only on Modal, ~$0.03):
1. Purely technical surviving-cell-count QC (`keep_min_cells == True` AND `keep_total_counts == True`
   across ALL 3 states Rest/Stim8hr/Stim48hr) from `GWCD4i.pseudobulk_merged.h5ad` `.obs` ONLY.
   - Reads ZERO expression rows and ZERO knockdown/DE outcome columns (`keep_effective_guides` and
     `keep_for_DE` are intentionally NOT used so selection never leaks perturbation efficacy!).
2. Builds the exact unprobed-gene 3'-primary-CD4+ reference profile (`MISSING_FLEX_GENES`, ~336 KG
   genes absent from 10x Flex probe set—primarily RPL*/RPS* ribosomal genes) strictly from our
   cached Parse 3' dev-donor CD4+ PBS baselines (`/model_vol/extracted/dev_pbs_micro_pseudobulks_k3.npz`,
   zero evaluation donors!), aligned to GWCD4i's log1p(12,142) scale via shared top-expressed
   housekeeping genes so every GWCD4i-measured gene retains 100% of its native Rest/Stim8hr/Stim48hr rank.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time
from typing import Any

import modal

MODAL_ENV = "research"
MODEL_VOLUME_NAME = "bio-counterexamples-round2"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"
CPU_4C_16G_USD_PER_SEC = (4.0 * 0.0473 + 16.0 * 0.008) / 3600.0

app = modal.App("cellgemma-study1-phase1b-qc-and-ref")
model_vol = modal.Volume.from_name(MODEL_VOLUME_NAME, environment_name=MODAL_ENV)
study_vol = modal.Volume.from_name(STUDY_VOLUME_NAME, environment_name=MODAL_ENV)

cpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("h5py>=3.11.0", "numpy>=1.26.0", "scipy>=1.13.0")
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _decode_str(arr: Any) -> list[str]:
    return [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in arr]


def _read_obs(obs_grp: Any, col: str) -> list[Any]:
    import h5py
    import numpy as np

    obj = obs_grp[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = _decode_str(obj["categories"][:])
        return [cats[c] if c >= 0 else "" for c in np.asarray(obj["codes"][:], dtype=np.int64)]
    arr = obj[:]
    if "__categories" in obs_grp and col in obs_grp["__categories"]:
        cats = _decode_str(obs_grp["__categories"][col][:])
        return [cats[c] if c >= 0 else "" for c in np.asarray(arr, dtype=np.int64)]
    if arr.dtype.kind in ("S", "O", "U"):
        return _decode_str(arr)
    return arr.tolist()


@app.function(
    image=cpu_image,
    volumes={"/model_vol": model_vol.read_only(), "/vol": study_vol},
    cpu=4.0,
    memory=16384,
    timeout=900,
    retries=0,
)
def run_phase1b_qc_and_rescue_ref() -> dict[str, Any]:
    import h5py
    import numpy as np

    t0 = time.time()
    raw_dir = Path("/vol/raw")
    ext_dir = Path("/vol/extracted")

    # 1. Purely technical cell-count & total-count QC from GWCD4i.pseudobulk_merged.h5ad `.obs` ONLY
    pb_path = raw_dir / "GWCD4i.pseudobulk_merged.h5ad"
    with h5py.File(pb_path, "r") as pf:
        obs_g = pf["obs"]
        guide_type = _read_obs(obs_g, "guide_type")
        gene_names = _read_obs(obs_g, "perturbed_gene_name")
        conds = _read_obs(obs_g, "culture_condition")
        donors = _read_obs(obs_g, "donor_id")
        n_cells = [int(x) for x in _read_obs(obs_g, "n_cells")]
        keep_min_cells = [bool(x) for x in _read_obs(obs_g, "keep_min_cells")]
        keep_total_counts = [bool(x) for x in _read_obs(obs_g, "keep_total_counts")]

    # Aggregate strictly technical surviving-cell counts per (gene, state):
    # Require >= 2 donors passing keep_min_cells & keep_total_counts AND total n_cells >= 100 in EVERY state
    # (Rest, Stim8hr, Stim48hr). Uses ZERO knockdown efficacy (`keep_effective_guides`) or DE outcomes!
    by_gs_donors: dict[tuple[str, str], set[str]] = {}
    by_gs_cells: dict[tuple[str, str], int] = {}
    for gt, gn, st, d, nc, kmc, ktc in zip(
        guide_type, gene_names, conds, donors, n_cells, keep_min_cells, keep_total_counts
    ):
        if str(gt).strip().lower() in ("non-targeting", "ntc", "non_targeting"):
            continue
        gu = str(gn).strip().upper()
        if not gu or gu in ("NAN", "NONE"):
            continue
        key = (gu, str(st))
        if kmc and ktc:
            by_gs_donors.setdefault(key, set()).add(str(d))
            by_gs_cells[key] = by_gs_cells.get(key, 0) + int(nc)

    all_targeted = sorted({g for (g, _) in by_gs_cells})
    states_req = ("Rest", "Stim8hr", "Stim48hr")
    tech_qc_all3_genes = sorted(
        g
        for g in all_targeted
        if all(
            len(by_gs_donors.get((g, st), set())) >= 2 and by_gs_cells.get((g, st), 0) >= 100
            for st in states_req
        )
    )

    # 2. Construct principled 3'-primary-CD4+ unprobed-gene reference vector strictly from
    # Parse 3' dev-donor CD4+ PBS baselines (zero eval donors!) for MISSING_FLEX_GENES only.
    gw_genes: list[str] = json.loads((ext_dir / "genes_canonical.json").read_text(encoding="utf-8"))
    gw_set = set(gw_genes)
    catalog = json.loads((ext_dir / "prereveal_gene_catalog.json").read_text(encoding="utf-8"))
    gw_rest_mean = catalog["ntc_mean_log1p_by_state"]["Rest"]

    parse_genes: list[str] = json.loads(
        Path("/model_vol/extracted/genes_18330.json").read_text(encoding="utf-8")
    )
    parse_npz = np.load("/model_vol/extracted/dev_pbs_micro_pseudobulks_k3.npz")
    # Average across all 4 frozen Parse dev donors x 2 CD4 subsets (strictly dev PBS only!)
    parse_vecs = []
    for k in sorted(parse_npz.files):
        arr_52k = parse_npz[k].astype(np.float64)
        # Convert from log1p(52,998) back to linear counts, normalize to S=12,142, apply log1p
        lin = np.expm1(arr_52k)
        rsum = lin.sum(axis=1, keepdims=True)
        rsum = np.where(rsum > 0.0, rsum, 1.0)
        arr_12k = np.log1p(lin * (12142.0 / rsum))
        parse_vecs.append(arr_12k.mean(axis=0))
    parse_npz.close()
    parse_cd4_mean_12k = np.mean(np.vstack(parse_vecs), axis=0)
    parse_map = {parse_genes[i].upper(): float(parse_cd4_mean_12k[i]) for i in range(len(parse_genes))}

    # Also check Jurkat 3' NTC mean log1p(12,142) strictly for comparison of ribosomal rank scale!
    # Identify unprobed KG genes present in Parse 3' CD4+ (18,330) but MISSING from 10x Flex (17,994)
    missing_flex_genes = sorted(g for g in parse_map if g not in gw_set)
    missing_rpl_rps = [g for g in missing_flex_genes if g.startswith(("RPL", "RPS"))]

    # Scale alignment: align Parse 3' CD4+ log1p(12,142) values to GWCD4i Rest log1p(12,142) via
    # median ratio on shared top-100 expressed genes (e.g. ACTB, B2M, TMSB4X, EEF2, PFN1, VIM, ...)
    # so imputed ribosomal genes sit at their exact physiological 3' CD4+ rank relative to B2M/ACTB/TMSB4X!
    shared_genes = sorted(gw_set & set(parse_map.keys()))
    shared_top100_gw = sorted(shared_genes, key=lambda g: -float(gw_rest_mean.get(g, 0.0)))[:100]
    ratios = [
        float(gw_rest_mean[g]) / max(parse_map[g], 1e-6)
        for g in shared_top100_gw
        if parse_map[g] >= 0.5 and float(gw_rest_mean[g]) >= 0.5
    ]
    scale_factor = float(np.median(ratios)) if ratios else 1.0

    # Build the compact imputed dictionary for ONLY the unprobed missing_flex_genes (with >0 Parse expr)
    # Also compute a Jurkat-3'-NTC-anchored ribosomal profile (from GSE264667 NTC cells!) as a sensitivity
    # check in case Parse Evercode (which uses random hexamers & boosts long nuclear genes like ANK3)
    # under-represents short ribosomal mRNAs relative to 10x Chromium 3' poly-A!
    jurkat_p = raw_dir / "GSE264667_jurkat_raw_singlecell_01.h5ad"
    with h5py.File(jurkat_p, "r") as jf:
        j_pert = [s.strip().upper() for s in _read_obs(jf["obs"], "gene")]
        j_var = [s.strip().upper() for s in _read_obs(jf["var"], "gene_name")]
        ntc_j_rows = [i for i, g in enumerate(j_pert) if g in ("NON-TARGETING", "NTC")][:500]
        x_j = jf["X"]
        if isinstance(x_j, h5py.Group) and "indptr" in x_j:
            indptr = x_j["indptr"][:]
            data_ds = x_j["data"]
            idx_ds = x_j["indices"]
            j_sum = np.zeros(len(j_var), dtype=np.float64)
            for r in ntc_j_rows:
                s, e = int(indptr[r]), int(indptr[r + 1])
                vec = np.zeros(len(j_var), dtype=np.float64)
                vec[idx_ds[s:e]] = data_ds[s:e]
                tot = float(vec.sum())
                if tot > 0:
                    j_sum += np.log1p(vec * (12142.0 / tot))
            j_mean = j_sum / max(len(ntc_j_rows), 1)
        else:
            # Dense dataset: read 500 NTC rows cleanly
            j_sum = np.zeros(len(j_var), dtype=np.float64)
            for r in ntc_j_rows:
                vec = np.asarray(x_j[r], dtype=np.float64)
                tot = float(vec.sum())
                if tot > 0:
                    j_sum += np.log1p(vec * (12142.0 / tot))
            j_mean = j_sum / max(len(ntc_j_rows), 1)
        j_map: dict[str, float] = {}
        for idx_v, gv in enumerate(j_var):
            if gv not in j_map:
                j_map[gv] = float(j_mean[idx_v])

    j_ratios = [
        float(gw_rest_mean[g]) / max(j_map[g], 1e-6)
        for g in shared_top100_gw
        if g in j_map and j_map[g] >= 0.5 and float(gw_rest_mean[g]) >= 0.5
    ]
    j_scale_factor = float(np.median(j_ratios)) if j_ratios else 1.0

    # Save BOTH Parse-3'-CD4+ and 10x-3'-Jurkat-anchored missing-gene profiles for Phase 2D dev check!
    missing_profile_parse = {
        g: round(parse_map[g] * scale_factor, 6)
        for g in missing_flex_genes
        if parse_map[g] > 0.0
    }
    missing_profile_10x3p = {
        g: round(j_map[g] * j_scale_factor, 6)
        for g in missing_flex_genes
        if g in j_map and j_map[g] > 0.0
    }

    # Update prereveal_gene_catalog.json cleanly on Volume (adding tech_qc_all3_genes + rescue profiles)
    catalog["genes_passing_tech_min_cells_all3_states"] = tech_qc_all3_genes
    catalog["missing_flex_genes_in_kg"] = missing_flex_genes
    catalog["missing_flex_rpl_rps_count"] = len(missing_rpl_rps)
    catalog["rescue_unprobed_profile_parse_cd4_scaled"] = missing_profile_parse
    catalog["rescue_unprobed_profile_10x3p_scaled"] = missing_profile_10x3p
    catalog_out = ext_dir / "prereveal_gene_catalog.json"
    catalog_out.write_text(json.dumps(catalog) + "\n", encoding="utf-8")

    # Also save compact standalone rescue reference JSON on Volume
    rescue_ref = {
        "n_missing_flex_genes": len(missing_flex_genes),
        "n_missing_rpl_rps": len(missing_rpl_rps),
        "parse_cd4_scale_factor": round(scale_factor, 6),
        "tenx_3p_scale_factor": round(j_scale_factor, 6),
        "top15_parse_scaled": sorted(missing_profile_parse.items(), key=lambda kv: -kv[1])[:15],
        "top15_10x3p_scaled": sorted(missing_profile_10x3p.items(), key=lambda kv: -kv[1])[:15],
        "profile_parse_cd4_scaled": missing_profile_parse,
        "profile_10x3p_scaled": missing_profile_10x3p,
    }
    rescue_out = ext_dir / "flex_rescue_unprobed_profiles.json"
    rescue_out.write_text(json.dumps(rescue_ref, indent=2) + "\n", encoding="utf-8")
    study_vol.commit()

    elapsed = time.time() - t0
    return {
        "phase": "Study 1 Phase 1B (Technical keep_min_cells QC + Unprobed 3-Prime Rescue Reference)",
        "blinding_status": "ZERO_EXPRESSION_TARGETING_ROWS_READ_ZERO_DE_OUTCOMES_ACCESSED",
        "n_targeted_genes_total_in_pb_obs": len(all_targeted),
        "n_genes_passing_tech_min_cells_all3_states": len(tech_qc_all3_genes),
        "n_missing_flex_genes_in_kg": len(missing_flex_genes),
        "n_missing_flex_rpl_rps": len(missing_rpl_rps),
        "parse_cd4_scale_factor": round(scale_factor, 6),
        "tenx_3p_scale_factor": round(j_scale_factor, 6),
        "top15_parse_scaled": rescue_ref["top15_parse_scaled"],
        "top15_10x3p_scaled": rescue_ref["top15_10x3p_scaled"],
        "updated_catalog_sha256": _sha256_file(catalog_out),
        "rescue_ref_sha256": _sha256_file(rescue_out),
        "elapsed_seconds": round(elapsed, 2),
        "estimated_cpu_usd": round(elapsed * CPU_4C_16G_USD_PER_SEC, 4),
    }


@app.local_entrypoint()
def main() -> None:
    res = run_phase1b_qc_and_rescue_ref.remote()
    out = Path("results/phase1b_qc_and_rescue_ref_audit.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print("=== PHASE 1B COMPLETE ===")
    print(
        f"Technical keep_min_cells all-3-states genes: {res['n_genes_passing_tech_min_cells_all3_states']} / "
        f"{res['n_targeted_genes_total_in_pb_obs']}"
    )
    print(
        f"Missing 10x Flex KG genes: {res['n_missing_flex_genes_in_kg']} "
        f"(RPL/RPS: {res['n_missing_flex_rpl_rps']})"
    )
    print(f"Top 10 10x-3p scaled imputed: {res['top15_10x3p_scaled'][:10]}")
    print(f"Top 10 Parse-CD4 scaled imputed: {res['top15_parse_scaled'][:10]}")
    print(f"Elapsed: {res['elapsed_seconds']}s | Est. CPU: ${res['estimated_cpu_usd']:.4f}")
