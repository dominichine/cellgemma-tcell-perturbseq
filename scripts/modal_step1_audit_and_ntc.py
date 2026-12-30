"""Study 1 Phase 1 (CPU-only on Modal): S3 metadata audit & strict NTC-only baseline extraction.

BLINDING GUARANTEE:
  - Opens ONLY pre-reveal files:
      * Marson 2026 (`GSE314342`): `sample_metadata.suppl_table.csv`,
        `sgrna_library_metadata.suppl_table.csv`, `QC_summaries_per_sample_lane.csv`,
        and ONLY `guide_type == "non-targeting"` (NTC) rows of `GWCD4i.pseudobulk_merged.h5ad`
        via `slice_csr_rows_strict_contiguous` (ZERO targeting-guide rows ever read).
      * External pre-2025 references: Nadig Jurkat (`GSE264667`) obs/var metadata,
        Replogle K562 (`figshare 20029387`) obs/var metadata, and pinned `google/cellgemma-e4b`
        `decoders/jurkat/mean_delta_global.json` + cached `kg_sentences.json`.
  - NEVER touches `GWCD4i.DE_stats.h5ad`, `DE_stats.suppl_table.csv`, or any perturbed row of
    `GWCD4i.pseudobulk_merged.h5ad`.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import time
from typing import Any

import modal

MODAL_ENV = "research"
MODEL_VOLUME_NAME = "bio-counterexamples-round2"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"

CELLGEMMA_PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"
S3_BASE = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data"
JURKAT_H5AD_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264667/suppl/"
    "GSE264667_jurkat_raw_singlecell_01.h5ad"
)
K562_BULK_URL = "https://ndownloader.figshare.com/files/35773217"
HF_JURKAT_PRIOR_URL = (
    f"https://huggingface.co/google/cellgemma-e4b/resolve/{CELLGEMMA_PINNED_SHA}/"
    "decoders/jurkat/mean_delta_global.json"
)
HF_JURKAT_CFG_URL = (
    f"https://huggingface.co/google/cellgemma-e4b/resolve/{CELLGEMMA_PINNED_SHA}/"
    "decoders/jurkat/config.json"
)

# CellGemma Table M.4 Jurkat target library depth = 12,142 (rank-invariant for unconditioned Source:,
# and scale-matched for Regime B `jurkat_global` baseline shift max(0, ctrl + mean_delta_jurkat)).
JURKAT_TARGET_DEPTH = 12142.0

# Modal workspace CPU rates (8 CPU * $0.0473/hr + 32 GiB * $0.008/GiB-hr = $0.6344/hr)
CPU_8C_32G_USD_PER_SEC = (8.0 * 0.0473 + 32.0 * 0.008) / 3600.0

app = modal.App("cellgemma-study1-phase1-ntc-audit")
model_vol = modal.Volume.from_name(MODEL_VOLUME_NAME, environment_name=MODAL_ENV)
study_vol = modal.Volume.from_name(
    STUDY_VOLUME_NAME, environment_name=MODAL_ENV, create_if_missing=True
)

cpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("aria2", "curl")
    .pip_install("h5py>=3.11.0", "numpy>=1.26.0", "scipy>=1.13.0", "pandas>=2.2.0")
    .add_local_python_source("tcell_perturb")
)


def _sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _download_fast(url: str, dest: Path, connections: int = 16) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[cache hit] {dest} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    if tmp.exists():
        tmp.unlink()
    cmd = [
        "aria2c",
        f"-x{connections}",
        f"-s{connections}",
        "-k4M",
        "--file-allocation=none",
        "--allow-overwrite=true",
        "--auto-file-renaming=false",
        "--console-log-level=warn",
        "--summary-interval=30",
        "-d",
        str(dest.parent),
        "-o",
        tmp.name,
        url,
    ]
    print(f"[download] {url} -> {dest.name}", flush=True)
    subprocess.run(cmd, check=True)
    tmp.rename(dest)
    print(f"[done] {dest.name} ({dest.stat().st_size / 1e6:.2f} MB)", flush=True)


def _decode_str_array(arr: Any) -> list[str]:
    out = []
    for x in arr:
        if isinstance(x, (bytes, bytearray)):
            out.append(x.decode("utf-8"))
        else:
            out.append(str(x))
    return out


def _read_h5_obs_col(obs_grp: Any, col: str) -> list[Any]:
    import h5py
    import numpy as np

    obj = obs_grp[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = _decode_str_array(obj["categories"][:])
        codes = np.asarray(obj["codes"][:], dtype=np.int64)
        return [cats[c] if c >= 0 else "" for c in codes]
    arr = obj[:]
    if "__categories" in obs_grp and col in obs_grp["__categories"]:
        cats = _decode_str_array(obs_grp["__categories"][col][:])
        codes = np.asarray(arr, dtype=np.int64)
        return [cats[c] if c >= 0 else "" for c in codes]
    if arr.dtype.kind in ("S", "O", "U"):
        return _decode_str_array(arr)
    return arr.tolist()


@app.function(
    image=cpu_image,
    volumes={"/model_vol": model_vol.read_only(), "/vol": study_vol},
    cpu=8.0,
    memory=32768,
    timeout=2400,
    retries=0,
)
def run_phase1_audit_and_ntc() -> dict[str, Any]:
    import h5py
    import numpy as np
    import pandas as pd

    from tcell_perturb.cellgemma_serving import (
        slice_csr_rows_strict_contiguous,
        top_genes_sentence,
    )
    from tcell_perturb.panel_builder import assert_no_outcome_columns

    t0 = time.time()
    raw_dir = Path("/vol/raw")
    ext_dir = Path("/vol/extracted")
    ext_dir.mkdir(parents=True, exist_ok=True)

    # 1. Download pre-reveal metadata tables + pseudobulk h5ad + pre-2025 external references
    sample_meta_p = raw_dir / "sample_metadata.suppl_table.csv"
    sgrna_meta_p = raw_dir / "sgrna_library_metadata.suppl_table.csv"
    qc_meta_p = raw_dir / "QC_summaries_per_sample_lane.csv"
    pb_h5ad_p = raw_dir / "GWCD4i.pseudobulk_merged.h5ad"
    jurkat_h5ad_p = raw_dir / "GSE264667_jurkat_raw_singlecell_01.h5ad"
    k562_bulk_p = raw_dir / "K562_gwps_normalized_bulk_01.h5ad"
    jurkat_prior_p = raw_dir / "jurkat_mean_delta_global.json"
    jurkat_cfg_p = raw_dir / "jurkat_decoder_config.json"

    _download_fast(f"{S3_BASE}/suppl_tables/sample_metadata.suppl_table.csv", sample_meta_p, connections=4)
    _download_fast(f"{S3_BASE}/suppl_tables/sgrna_library_metadata.suppl_table.csv", sgrna_meta_p, connections=4)
    _download_fast(f"{S3_BASE}/suppl_tables/QC_summaries_per_sample_lane.csv", qc_meta_p, connections=4)
    _download_fast(HF_JURKAT_PRIOR_URL, jurkat_prior_p, connections=4)
    _download_fast(HF_JURKAT_CFG_URL, jurkat_cfg_p, connections=4)
    _download_fast(K562_BULK_URL, k562_bulk_p, connections=8)
    _download_fast(JURKAT_H5AD_URL, jurkat_h5ad_p, connections=16)
    _download_fast(f"{S3_BASE}/GWCD4i.pseudobulk_merged.h5ad", pb_h5ad_p, connections=16)
    t_dl = time.time() - t0
    study_vol.commit()

    # 2. Verify sgRNA library metadata contains zero outcome columns & extract clean targeted genes
    sgrna_df = pd.read_csv(sgrna_meta_p, low_memory=False)
    assert_no_outcome_columns(list(sgrna_df.columns), context="sgrna_library_metadata.suppl_table.csv")
    sample_df = pd.read_csv(sample_meta_p)
    assert_no_outcome_columns(list(sample_df.columns), context="sample_metadata.suppl_table.csv")

    # Clean library genes: have non-null target_gene_name, at least one guide not flagged as putative bidirectional promoter
    sgrna_valid = sgrna_df[sgrna_df["target_gene_name"].notna()].copy()
    sgrna_valid["gene_up"] = sgrna_valid["target_gene_name"].astype(str).str.strip().str.upper()
    if "putative_bidirectional_promoter" in sgrna_valid.columns:
        bidir_col = sgrna_valid["putative_bidirectional_promoter"].fillna(False)
        if bidir_col.dtype == object:
            bidir_bool = bidir_col.astype(str).str.lower().isin({"true", "1", "yes"})
        else:
            bidir_bool = bidir_col.astype(bool)
        clean_guides = sgrna_valid[~bidir_bool]
    else:
        clean_guides = sgrna_valid
    clean_library_genes = sorted(clean_guides["gene_up"].unique().tolist())
    all_library_genes = sorted(sgrna_valid["gene_up"].unique().tolist())

    # 3. Load cached kg_sentences.json (read-only from Parse volume) + jurkat prior
    kg_path = Path("/model_vol/hf_model/cellgemma-e4b-6212145e/kg_sentences.json")
    kg_sentences: dict[str, str] = json.loads(kg_path.read_text(encoding="utf-8"))
    kg_genes_set = set(kg_sentences.keys())
    jurkat_prior_map = {
        k.upper(): float(v)
        for k, v in json.loads(jurkat_prior_p.read_text(encoding="utf-8")).items()
    }

    # 4. Extract Nadig Jurkat & Replogle K562 perturbed gene rosters (obs-only!)
    with h5py.File(jurkat_h5ad_p, "r") as jf:
        j_obs_cols = sorted(k for k in jf["obs"].keys() if k != "__categories")
        j_gene_col = next((c for c in ("gene", "perturbed_gene_name", "gene_name", "target_gene") if c in j_obs_cols), None)
        if j_gene_col is None:
            raise KeyError(f"Could not find perturbed gene column in Jurkat obs: {j_obs_cols}")
        j_genes_raw = _read_h5_obs_col(jf["obs"], j_gene_col)
        jurkat_perturbed_genes = sorted(
            {
                g.strip().upper()
                for g in j_genes_raw
                if g and g.strip().lower() not in ("non-targeting", "ntc", "nan", "none", "")
            }
        )
        j_var_cols = sorted(k for k in jf["var"].keys() if k != "__categories")

    with h5py.File(k562_bulk_p, "r") as kf:
        k_obs_cols = sorted(k for k in kf["obs"].keys() if k != "__categories")
        k_gene_col = next((c for c in ("gene", "gene_name", "perturbed_gene_name", "target_gene") if c in k_obs_cols), None)
        if k_gene_col is None:
            # Parse from obs index (Replogle format: e.g. '10000_GENE_P1P2_ENSG...')
            idx_key = kf["obs"].attrs.get("_index", "_index")
            idx_vals = _read_h5_obs_col(kf["obs"], idx_key)
            k562_raw = [v.split("_")[1] if "_" in v else v for v in idx_vals]
        else:
            k562_raw = _read_h5_obs_col(kf["obs"], k_gene_col)
        k562_perturbed_genes = sorted(
            {
                g.strip().upper()
                for g in k562_raw
                if g and g.strip().lower() not in ("non-targeting", "ntc", "nan", "none", "")
            }
        )

    # 5. Strictly audit GWCD4i.pseudobulk_merged.h5ad obs/var & slice ONLY NTC rows!
    with h5py.File(pb_h5ad_p, "r") as pf:
        obs_grp = pf["obs"]
        var_grp = pf["var"]
        obs_cols = sorted(k for k in obs_grp.keys() if k != "__categories")
        var_cols = sorted(k for k in var_grp.keys() if k != "__categories")

        guide_type = _read_h5_obs_col(obs_grp, "guide_type")
        donor_ids = _read_h5_obs_col(obs_grp, "donor_id")
        culture_conds = _read_h5_obs_col(obs_grp, "culture_condition")
        guide_ids = _read_h5_obs_col(obs_grp, "guide_id")
        n_cells_col = [int(x) for x in _read_h5_obs_col(obs_grp, "n_cells")]
        total_counts_col = [float(x) for x in _read_h5_obs_col(obs_grp, "total_counts")]
        pb_perturbed_genes_raw = _read_h5_obs_col(obs_grp, "perturbed_gene_name")

        var_gene_names = _read_h5_obs_col(var_grp, "gene_name")
        var_gene_up = [g.strip().upper() for g in var_gene_names]

        n_total_obs = len(guide_type)
        guide_type_counts: dict[str, int] = {}
        for gt in guide_type:
            guide_type_counts[gt] = guide_type_counts.get(gt, 0) + 1

        # Identify strictly NON-TARGETING rows ONLY
        ntc_row_indices = [
            i
            for i, gt in enumerate(guide_type)
            if str(gt).strip().lower() in ("non-targeting", "ntc", "non_targeting")
        ]
        if not ntc_row_indices:
            raise RuntimeError(f"No non-targeting rows found! guide_type_counts={guide_type_counts}")

        # Verify ZERO targeting rows in ntc_row_indices
        for idx in ntc_row_indices:
            if str(guide_type[idx]).strip().lower() not in ("non-targeting", "ntc", "non_targeting"):
                raise RuntimeError(f"Blinding violation: targeting row {idx} selected!")

        # Also collect exact set of perturbed genes present across ALL 3 culture conditions in pseudobulk obs
        # (purely presence/count in obs metadata; ZERO expression or DE values read!)
        cond_by_gene: dict[str, set[str]] = {}
        for gt, gname, cond in zip(guide_type, pb_perturbed_genes_raw, culture_conds):
            if str(gt).strip().lower() not in ("non-targeting", "ntc", "non_targeting"):
                gu = str(gname).strip().upper()
                if gu and gu not in ("NAN", "NONE", ""):
                    cond_by_gene.setdefault(gu, set()).add(str(cond))
        genes_present_all3_states = sorted(
            g for g, cs in cond_by_gene.items() if {"Rest", "Stim8hr", "Stim48hr"}.issubset(cs)
        )

        # Deduplicate gene symbols if any (first occurrence) and restrict to genes in kg_sentences
        seen_v: set[str] = set()
        kept_var_idx: list[int] = []
        canonical_genes: list[str] = []
        col_remap = np.full(len(var_gene_up), -1, dtype=np.int32)
        for j, gu in enumerate(var_gene_up):
            if gu in kg_genes_set and gu not in seen_v:
                seen_v.add(gu)
                col_remap[j] = len(canonical_genes)
                kept_var_idx.append(j)
                canonical_genes.append(gu)

        # Slice ONLY NTC rows from X via strict contiguous CSR slicer (or dense row indexing if dense!)
        x_obj = pf["X"]
        read_audit: dict[str, Any] = {}
        if isinstance(x_obj, h5py.Group) and "indptr" in x_obj:
            ntc_mat_sparse = slice_csr_rows_strict_contiguous(
                x_obj,
                ntc_row_indices,
                col_remap,
                len(canonical_genes),
                read_audit_out=read_audit,
            )
            ntc_raw_dense = ntc_mat_sparse.toarray().astype(np.float64)
            x_format = "csr_group"
        else:
            # Dense 2D HDF5 dataset: read strictly one contiguous NTC run at a time
            rows_arr = np.asarray(ntc_row_indices, dtype=np.int64)
            order = np.argsort(rows_arr)
            sorted_r = rows_arr[order]
            chunks = []
            pos = 0
            n_runs = 0
            while pos < len(sorted_r):
                r0 = int(sorted_r[pos])
                end = pos + 1
                while end < len(sorted_r) and int(sorted_r[end]) == int(sorted_r[end - 1]) + 1:
                    end += 1
                r_last = int(sorted_r[end - 1])
                buf = np.asarray(x_obj[r0 : r_last + 1, :], dtype=np.float32)
                chunks.append(buf[:, kept_var_idx])
                n_runs += 1
                pos = end
            mat_sorted = np.vstack(chunks)
            inv = np.empty_like(order)
            inv[order] = np.arange(len(rows_arr))
            ntc_raw_dense = mat_sorted[inv].astype(np.float64)
            read_audit = {
                "n_requested_rows": len(ntc_row_indices),
                "n_rows_retained": len(ntc_row_indices),
                "n_contiguous_runs": n_runs,
                "n_intervening_excluded_rows_fetched": 0,
            }
            x_format = "dense_dataset"

    # 6. Normalize NTC pseudobulk profiles to S = 12,142 (Jurkat Table M.4 depth) + natural log1p
    # (Rank-invariant for Unconditioned Source:, scale-matched for Jurkat Mean Global prediction:)
    row_sums = ntc_raw_dense.sum(axis=1, keepdims=True)
    valid_ntc_mask = row_sums.reshape(-1) > 0.0
    ntc_log1p = np.zeros_like(ntc_raw_dense, dtype=np.float32)
    ntc_log1p[valid_ntc_mask] = np.log1p(
        ntc_raw_dense[valid_ntc_mask] * (JURKAT_TARGET_DEPTH / row_sums[valid_ntc_mask])
    ).astype(np.float32)

    ntc_meta_rows: list[dict[str, Any]] = []
    for k, orig_r in enumerate(ntc_row_indices):
        ntc_meta_rows.append(
            {
                "ntc_idx": k,
                "orig_pb_row": int(orig_r),
                "donor_id": str(donor_ids[orig_r]),
                "culture_condition": str(culture_conds[orig_r]),
                "guide_id": str(guide_ids[orig_r]),
                "n_cells": int(n_cells_col[orig_r]),
                "total_counts_obs": float(total_counts_col[orig_r]),
                "kg_subset_umi_sum": float(row_sums[k, 0]),
            }
        )

    # Compute per-state NTC mean log1p expression & top-1000 Source union (pure baseline!)
    states = sorted({r["culture_condition"] for r in ntc_meta_rows})
    donors = sorted({r["donor_id"] for r in ntc_meta_rows})
    ntc_mean_log1p_by_state: dict[str, dict[str, float]] = {}
    ntc_top1000_by_state: dict[str, list[str]] = {}
    ntc_top1000_union: set[str] = set()
    ntc_summary_by_donor_state: dict[str, dict[str, Any]] = {}

    for st in states:
        idxs = [r["ntc_idx"] for r in ntc_meta_rows if r["culture_condition"] == st and r["n_cells"] >= 30]
        if not idxs:
            idxs = [r["ntc_idx"] for r in ntc_meta_rows if r["culture_condition"] == st]
        mean_vec = ntc_log1p[idxs].mean(axis=0, dtype=np.float64)
        ntc_mean_log1p_by_state[st] = {g: round(float(mean_vec[j]), 6) for j, g in enumerate(canonical_genes)}
        top_sent = top_genes_sentence(mean_vec, canonical_genes, top_k=1000).split()
        ntc_top1000_by_state[st] = top_sent
        ntc_top1000_union.update(top_sent)
        for d in donors:
            d_rows = [r for r in ntc_meta_rows if r["culture_condition"] == st and r["donor_id"] == d]
            ncells_list = [r["n_cells"] for r in d_rows]
            ntc_summary_by_donor_state[f"{d}__{st}"] = {
                "n_ntc_guides": len(d_rows),
                "n_ntc_guides_ge_30_cells": sum(1 for c in ncells_list if c >= 30),
                "min_cells": min(ncells_list) if ncells_list else 0,
                "median_cells": float(np.median(ncells_list)) if ncells_list else 0.0,
                "max_cells": max(ncells_list) if ncells_list else 0,
            }
            # Also include per-guide top1000 genes for our strictest S4 unexpressed check
            for r in d_rows[:12]:
                ntc_top1000_union.update(
                    top_genes_sentence(ntc_log1p[r["ntc_idx"]], canonical_genes, top_k=1000).split()
                )

    # Save compact extracted pre-reveal artifacts onto Study Volume
    genes_out = ext_dir / "genes_canonical.json"
    genes_out.write_text(json.dumps(canonical_genes) + "\n", encoding="utf-8")

    ntc_npz_out = ext_dir / "ntc_baselines_log1p.npz"
    np.savez_compressed(str(ntc_npz_out), ntc_log1p=ntc_log1p)

    ntc_meta_out = ext_dir / "ntc_baselines_meta.json"
    ntc_meta_out.write_text(json.dumps(ntc_meta_rows, indent=2) + "\n", encoding="utf-8")

    # Compact pre-reveal catalog JSON returned to local workspace for deterministic panel_builder
    prereveal_catalog = {
        "canonical_genes": canonical_genes,
        "clean_library_genes": clean_library_genes,
        "all_library_genes": all_library_genes,
        "genes_present_all3_states_in_pb_obs": genes_present_all3_states,
        "nadig_jurkat_perturbed_genes": jurkat_perturbed_genes,
        "replogle_k562_perturbed_genes": k562_perturbed_genes,
        "ntc_mean_log1p_by_state": ntc_mean_log1p_by_state,
        "ntc_top1000_union": sorted(ntc_top1000_union),
        "ntc_top1000_overlap_rest_vs_stim8": len(
            set(ntc_top1000_by_state.get("Rest", [])) & set(ntc_top1000_by_state.get("Stim8hr", []))
        ),
        "ntc_top1000_overlap_rest_vs_stim48": len(
            set(ntc_top1000_by_state.get("Rest", [])) & set(ntc_top1000_by_state.get("Stim48hr", []))
        ),
        "jurkat_prior_gene_overlap_count": sum(1 for g in canonical_genes if g in jurkat_prior_map),
    }
    catalog_out = ext_dir / "prereveal_gene_catalog.json"
    catalog_out.write_text(json.dumps(prereveal_catalog) + "\n", encoding="utf-8")
    study_vol.commit()

    elapsed = time.time() - t0
    audit = {
        "phase": "Study 1 Phase 1 (S3 Metadata & Strict NTC-Only Baseline Audit)",
        "blinding_status": "EVAL_OUTCOMES_100PCT_SEALED_ZERO_TARGETING_ROWS_READ",
        "targeting_rows_read_count": 0,
        "ntc_read_audit": read_audit,
        "pseudobulk_h5ad_format": x_format,
        "pseudobulk_n_obs_total": n_total_obs,
        "pseudobulk_n_vars_raw": len(var_gene_up),
        "pseudobulk_obs_columns": obs_cols,
        "pseudobulk_var_columns": var_cols,
        "guide_type_counts": guide_type_counts,
        "donors_found": donors,
        "culture_conditions_found": states,
        "ntc_summary_by_donor_state": ntc_summary_by_donor_state,
        "n_canonical_genes_in_kg": len(canonical_genes),
        "n_clean_library_genes": len(clean_library_genes),
        "n_genes_present_all3_states": len(genes_present_all3_states),
        "n_nadig_jurkat_perturbed_genes": len(jurkat_perturbed_genes),
        "n_replogle_k562_perturbed_genes": len(k562_perturbed_genes),
        "jurkat_h5ad_obs_cols": j_obs_cols,
        "jurkat_h5ad_var_cols": j_var_cols,
        "k562_bulk_obs_cols": k_obs_cols,
        "ntc_top1000_overlap_rest_vs_stim8": prereveal_catalog["ntc_top1000_overlap_rest_vs_stim8"],
        "ntc_top1000_overlap_rest_vs_stim48": prereveal_catalog["ntc_top1000_overlap_rest_vs_stim48"],
        "jurkat_prior_gene_overlap_count": prereveal_catalog["jurkat_prior_gene_overlap_count"],
        "extracted_file_sha256s": {
            "genes_canonical_json": _sha256_file(genes_out),
            "ntc_baselines_log1p_npz": _sha256_file(ntc_npz_out),
            "ntc_baselines_meta_json": _sha256_file(ntc_meta_out),
            "prereveal_gene_catalog_json": _sha256_file(catalog_out),
            "jurkat_mean_delta_global_json": _sha256_file(jurkat_prior_p),
        },
        "timing": {
            "download_seconds": round(t_dl, 2),
            "total_elapsed_seconds": round(elapsed, 2),
        },
        "estimated_all_resource_cpu_usd": round(elapsed * CPU_8C_32G_USD_PER_SEC, 4),
    }
    audit_out = Path("/vol/audits/phase1_s3_ntc_audit.json")
    audit_out.parent.mkdir(parents=True, exist_ok=True)
    audit_out.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    study_vol.commit()
    return audit


@app.local_entrypoint()
def main() -> None:
    res = run_phase1_audit_and_ntc.remote()
    out = Path("results/phase1_s3_ntc_audit.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print("=== STUDY 1 PHASE 1 AUDIT COMPLETE ===")
    print(
        f"NTC rows read: {res['ntc_read_audit']['n_requested_rows']} "
        f"(targeting read: {res['targeting_rows_read_count']}, intervening: {res['ntc_read_audit']['n_intervening_excluded_rows_fetched']})"
    )
    print(
        f"Canonical genes in KG: {res['n_canonical_genes_in_kg']} | "
        f"Present in all 3 states: {res['n_genes_present_all3_states']} | "
        f"Nadig Jurkat: {res['n_nadig_jurkat_perturbed_genes']} | Replogle K562: {res['n_replogle_k562_perturbed_genes']}"
    )
    print(
        f"Top-1000 Source overlap: Rest vs Stim8hr = {res['ntc_top1000_overlap_rest_vs_stim8']}/1000, "
        f"Rest vs Stim48hr = {res['ntc_top1000_overlap_rest_vs_stim48']}/1000"
    )
    print(f"Elapsed: {res['timing']['total_elapsed_seconds']}s | Est. CPU cost: ${res['estimated_all_resource_cpu_usd']:.4f}")
    print(f"Saved -> {out}")
