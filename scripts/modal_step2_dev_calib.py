"""Study 1 Phase 2: Strictly dev-only (20 dev genes) outcome extraction, Jurkat B2 baseline, & L40S calibration.

BLINDING & BUDGET GUARANTEES:
  - Step 2A (CPU):
      * Opens `GWCD4i.DE_stats.h5ad` ONLY for the 20 frozen dev genes (explicitly asserting
        disjointness from all 220 held-out eval genes and fetching strictly contiguous dev rows).
      * Computes the pre-2025 external B2 Nadig Jurkat Lookup DE vectors (`GSE264667`) for the
        60 S1 genes (zero GSE314342 outcomes).
  - Step 2B (1x L40S GPU, `BudgetGuard` hard cap $1.80):
      * Mounts `bio-counterexamples-round2` READ-ONLY at `/model_vol` to reuse cached
        `google/cellgemma-e4b` (`6212145e...`) with zero download.
      * Runs 20 dev genes x 2 states (`Rest`, `Stim8hr`) x 4 donor-balanced NTC draws x 2 regimes
        (`unconditioned` vs `jurkat_global`) = 320 prompts at `max_tokens = 4096`, also recording
        the exact `token_ids[:2048]` truncation parse so `2048` vs `4096` is evaluated at $0 extra.
      * Checks `BudgetGuard.check_before_model_load` BEFORE loading vLLM and `check_before_chunk`
        before every chunk, with full inner+outer `validate_checkpoint_record` on resume.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
from typing import Any

import modal

MODAL_ENV = "research"
MODEL_VOLUME_NAME = "bio-counterexamples-round2"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"

CELLGEMMA_REPO_ID = "google/cellgemma-e4b"
CELLGEMMA_PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"
MODEL_CACHE_DIR = "/model_vol/hf_model/cellgemma-e4b-6212145e"
S3_DE_STATS_URL = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/GWCD4i.DE_stats.h5ad"

CPU_8C_32G_USD_PER_SEC = (8.0 * 0.0473 + 32.0 * 0.008) / 3600.0
L40S_ALL_RES_USD_PER_HOUR = 1.99 + 8.0 * 0.0473 + 32.0 * 0.008
L40S_ALL_RES_USD_PER_SEC = L40S_ALL_RES_USD_PER_HOUR / 3600.0

app = modal.App("cellgemma-study1-phase2-dev-calib")
model_vol = modal.Volume.from_name(MODEL_VOLUME_NAME, environment_name=MODAL_ENV)
study_vol = modal.Volume.from_name(STUDY_VOLUME_NAME, environment_name=MODAL_ENV)

cpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("aria2")
    .pip_install("h5py>=3.11.0", "numpy>=1.26.0", "scipy>=1.13.0", "pandas>=2.2.0")
    .add_local_python_source("tcell_perturb")
)

gpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install(
        "vllm>=0.22.0",
        "transformers>=5.5.0",
        "safetensors>=0.4.5",
        "numpy>=1.26.0",
        "scipy>=1.13.0",
        "pandas>=2.2.0",
    )
    .add_local_python_source("tcell_perturb")
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(8 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _decode_str_array(arr: Any) -> list[str]:
    return [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in arr]


def _read_h5_obs_col(obs_grp: Any, col: str, row_indices: list[int] | None = None) -> list[Any]:
    """Read an HDF5 `obs` column, slicing strictly contiguous allowed runs when `row_indices` is set."""
    import h5py
    import numpy as np

    def _slice_1d_strict(ds: Any, idxs: list[int]) -> np.ndarray:
        if not idxs:
            return np.asarray([], dtype=np.int64)
        rows = np.asarray(idxs, dtype=np.int64)
        if len(rows) != len(np.unique(rows)):
            raise ValueError("row_indices must be unique.")
        order = np.argsort(rows)
        sorted_r = rows[order]
        chunks = []
        pos = 0
        while pos < len(sorted_r):
            r0 = int(sorted_r[pos])
            end = pos + 1
            while end < len(sorted_r) and int(sorted_r[end]) == int(sorted_r[end - 1]) + 1:
                end += 1
            r_last = int(sorted_r[end - 1])
            chunks.append(np.asarray(ds[r0 : r_last + 1]))
            pos = end
        arr_sorted = np.concatenate(chunks)
        inv = np.empty_like(order)
        inv[order] = np.arange(len(rows))
        return arr_sorted[inv]

    obj = obs_grp[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = _decode_str_array(obj["categories"][:])
        codes_raw = obj["codes"][:] if row_indices is None else _slice_1d_strict(obj["codes"], row_indices)
        codes = np.asarray(codes_raw, dtype=np.int64)
        return [cats[c] if c >= 0 else "" for c in codes]
    arr = obj[:] if row_indices is None else _slice_1d_strict(obj, row_indices)
    if "__categories" in obs_grp and col in obs_grp["__categories"]:
        cats = _decode_str_array(obs_grp["__categories"][col][:])
        codes = np.asarray(arr, dtype=np.int64)
        return [cats[c] if c >= 0 else "" for c in codes]
    if arr.dtype.kind in ("S", "O", "U"):
        return _decode_str_array(arr)
    return arr.tolist()


def _slice_2d_layer_strict_contiguous(ds: Any, row_indices: list[int]) -> Any:
    """Slice ONLY requested rows from a 2D dense or CSR HDF5 layer using strictly contiguous runs."""
    import h5py
    import numpy as np

    if isinstance(ds, h5py.Group) and "indptr" in ds:
        from tcell_perturb.cellgemma_serving import slice_csr_rows_strict_contiguous

        shape = tuple(int(x) for x in ds.attrs["shape"])
        n_cols = shape[1]
        sp = slice_csr_rows_strict_contiguous(ds, row_indices, np.arange(n_cols, dtype=np.int32), n_cols)
        return sp.toarray().astype(np.float32)

    rows = np.asarray(row_indices, dtype=np.int64)
    if len(rows) != len(np.unique(rows)):
        raise ValueError("row_indices must be unique.")
    order = np.argsort(rows)
    sorted_r = rows[order]
    allowed = set(int(r) for r in sorted_r.tolist())
    chunks = []
    pos = 0
    while pos < len(sorted_r):
        r0 = int(sorted_r[pos])
        end = pos + 1
        while end < len(sorted_r) and int(sorted_r[end]) == int(sorted_r[end - 1]) + 1:
            end += 1
        r_last = int(sorted_r[end - 1])
        for r_chk in range(r0, r_last + 1):
            if r_chk not in allowed:
                raise RuntimeError(f"Blinding violation: excluded row {r_chk} in [{r0}, {r_last}].")
        chunks.append(np.asarray(ds[r0 : r_last + 1, :], dtype=np.float32))
        pos = end
    mat_sorted = np.vstack(chunks) if chunks else np.zeros((0, ds.shape[1]), dtype=np.float32)
    inv = np.empty_like(order)
    inv[order] = np.arange(len(rows))
    return mat_sorted[inv]


@app.function(
    image=cpu_image,
    volumes={"/vol": study_vol},
    cpu=8.0,
    memory=32768,
    timeout=2400,
    retries=0,
)
def extract_dev20_and_jurkat_baseline(
    dev_genes: list[str],
    eval_genes: list[str],
    s1_jurkat_genes: list[str],
    panel_sha256: str,
) -> dict[str, Any]:
    """Extract DESeq2 ground truth strictly for the 20 dev genes + external Jurkat B2 vectors."""
    import h5py
    import numpy as np

    from tcell_perturb.cellgemma_serving import slice_csr_rows_strict_contiguous

    t0 = time.time()
    dev_set = {g.strip().upper() for g in dev_genes}
    eval_set = {g.strip().upper() for g in eval_genes}
    s1_set = {g.strip().upper() for g in s1_jurkat_genes}
    if not dev_set.isdisjoint(eval_set):
        raise RuntimeError("BLINDING VIOLATION: dev_genes and eval_genes overlap!")

    raw_dir = Path("/vol/raw")
    ext_dir = Path("/vol/extracted")
    de_path = raw_dir / "GWCD4i.DE_stats.h5ad"
    if not de_path.exists() or de_path.stat().st_size == 0:
        tmp = de_path.with_suffix(".h5ad.part")
        if tmp.exists():
            tmp.unlink()
        subprocess.run(
            [
                "aria2c",
                "-x16",
                "-s16",
                "-k4M",
                "--file-allocation=none",
                "--allow-overwrite=true",
                "--auto-file-renaming=false",
                "--console-log-level=warn",
                "-d",
                str(raw_dir),
                "-o",
                tmp.name,
                S3_DE_STATS_URL,
            ],
            check=True,
        )
        tmp.rename(de_path)
        study_vol.commit()

    # 1. Read ONLY the 20 dev genes from GWCD4i.DE_stats.h5ad (ZERO eval rows read from ANY outcome column or layer!)
    with h5py.File(de_path, "r") as df:
        obs_g = df["obs"]
        var_g = df["var"]
        target_names = [s.strip().upper() for s in _read_h5_obs_col(obs_g, "target_contrast_gene_name")]
        conds = [str(s) for s in _read_h5_obs_col(obs_g, "culture_condition")]
        de_var_genes = [s.strip().upper() for s in _read_h5_obs_col(var_g, "gene_name")]
        layer_keys = sorted(df["layers"].keys())

        dev_row_idxs = [
            i for i, g in enumerate(target_names) if g in dev_set and g not in eval_set
        ]
        eval_genes_read_count = sum(1 for idx in dev_row_idxs if target_names[idx] in eval_set)
        if eval_genes_read_count != 0:
            raise RuntimeError(f"BLINDING VIOLATION: {eval_genes_read_count} eval rows selected!")

        # Slice every outcome & sensitivity `obs` column strictly at dev_row_idxs ONLY
        n_cells_col = [int(x) for x in _read_h5_obs_col(obs_g, "n_cells_target", dev_row_idxs)]
        n_down_col = [int(x) for x in _read_h5_obs_col(obs_g, "n_downstream", dev_row_idxs)]
        ontarget_sig_col = [bool(x) for x in _read_h5_obs_col(obs_g, "ontarget_significant", dev_row_idxs)]
        nbr_kd_col = [bool(x) for x in _read_h5_obs_col(obs_g, "neighboring_gene_KD", dev_row_idxs)]
        dist_ot_col = [bool(x) for x in _read_h5_obs_col(obs_g, "distal_offtarget_flag", dev_row_idxs)]

        z_mat = _slice_2d_layer_strict_contiguous(df["layers"]["zscore"], dev_row_idxs)
        lfc_mat = _slice_2d_layer_strict_contiguous(df["layers"]["log_fc"], dev_row_idxs)
        padj_mat = _slice_2d_layer_strict_contiguous(df["layers"]["adj_p_value"], dev_row_idxs)

    # Deduplicate de_var_genes (first occurrence) and pack clean dev20 outcomes
    seen_v: set[str] = set()
    kept_j: list[int] = []
    de_genes_clean: list[str] = []
    for j, g in enumerate(de_var_genes):
        if g not in seen_v:
            seen_v.add(g)
            kept_j.append(j)
            de_genes_clean.append(g)

    dev_outcomes_by_key: dict[str, dict[str, Any]] = {}
    for local_i, orig_r in enumerate(dev_row_idxs):
        g = target_names[orig_r]
        st = conds[orig_r]
        key = f"{g}__{st}"
        z_row = np.nan_to_num(z_mat[local_i, kept_j].astype(np.float64), nan=0.0, posinf=0.0, neginf=0.0)
        lfc_row = np.nan_to_num(lfc_mat[local_i, kept_j].astype(np.float64), nan=0.0, posinf=0.0, neginf=0.0)
        padj_row = np.nan_to_num(padj_mat[local_i, kept_j].astype(np.float64), nan=1.0, posinf=1.0, neginf=1.0)
        sig_genes = [de_genes_clean[j] for j in range(len(de_genes_clean)) if padj_row[j] < 0.10]
        dev_outcomes_by_key[key] = {
            "target_gene": g,
            "culture_condition": st,
            "n_cells_target": n_cells_col[local_i],
            "n_downstream_fdr10": n_down_col[local_i],
            "ontarget_significant": ontarget_sig_col[local_i],
            "neighboring_gene_KD": nbr_kd_col[local_i],
            "distal_offtarget_flag": dist_ot_col[local_i],
            "sig_genes_fdr10": sig_genes,
            "zscore_vec": [round(float(x), 4) for x in z_row.tolist()],
            "log_fc_vec": [round(float(x), 4) for x in lfc_row.tolist()],
        }

    # 2. Extract pre-2025 external B2 Nadig Jurkat Lookup DE vectors for S1 genes ONLY (zero GSE314342 outcomes!)
    jurkat_p = raw_dir / "GSE264667_jurkat_raw_singlecell_01.h5ad"
    jurkat_lookup_by_gene: dict[str, dict[str, Any]] = {}
    with h5py.File(jurkat_p, "r") as jf:
        j_obs_cols = sorted(k for k in jf["obs"].keys() if k != "__categories")
        j_gene_col = next((c for c in ("gene", "perturbed_gene_name", "gene_name", "target_gene") if c in j_obs_cols), None)
        j_pert = [s.strip().upper() for s in _read_h5_obs_col(jf["obs"], j_gene_col)]
        j_var_cols = sorted(k for k in jf["var"].keys() if k != "__categories")
        j_vcol = next((c for c in ("gene_name", "feature_name", "symbol") if c in j_var_cols), None)
        if j_vcol is not None:
            j_var_names = [s.strip().upper() for s in _read_h5_obs_col(jf["var"], j_vcol)]
        else:
            idx_k = jf["var"].attrs.get("_index", "_index")
            j_var_names = [s.strip().upper() for s in _read_h5_obs_col(jf["var"], idx_k)]

        # Map Jurkat var_names to de_genes_clean indices
        de_g2i = {g: i for i, g in enumerate(de_genes_clean)}
        j_col_remap = np.full(len(j_var_names), -1, dtype=np.int32)
        seen_jv: set[str] = set()
        for j, gu in enumerate(j_var_names):
            if gu in de_g2i and gu not in seen_jv:
                seen_jv.add(gu)
                j_col_remap[j] = de_g2i[gu]

        ntc_rows_j = [i for i, g in enumerate(j_pert) if g in ("NON-TARGETING", "NTC", "NON_TARGETING")]
        # Cap NTC reference sample at 5,000 deterministic cells for fast exact mean/var
        rng_j = np.random.default_rng(20261230)
        if len(ntc_rows_j) > 5000:
            ntc_rows_j = sorted(rng_j.choice(ntc_rows_j, size=5000, replace=False).tolist())
        s1_rows_by_g: dict[str, list[int]] = {}
        for i, g in enumerate(j_pert):
            if g in s1_set:
                s1_rows_by_g.setdefault(g, []).append(i)

        x_j = jf["X"]
        is_csr_j = isinstance(x_j, h5py.Group) and "indptr" in x_j

        def _fetch_jurkat_log1p(row_idxs: list[int]) -> np.ndarray:
            if is_csr_j:
                sp = slice_csr_rows_strict_contiguous(x_j, row_idxs, j_col_remap, len(de_genes_clean))
                arr = sp.toarray().astype(np.float64)
            else:
                # Dense fallback
                arr_full = _slice_2d_layer_strict_contiguous(x_j, row_idxs).astype(np.float64)
                arr = np.zeros((len(row_idxs), len(de_genes_clean)), dtype=np.float64)
                valid_m = j_col_remap >= 0
                arr[:, j_col_remap[valid_m]] = arr_full[:, valid_m]
            rsum = arr.sum(axis=1, keepdims=True)
            rsum = np.where(rsum > 0.0, rsum, 1.0)
            return np.log1p(arr * (12142.0 / rsum))

        ntc_j_mat = _fetch_jurkat_log1p(ntc_rows_j)
        ntc_j_mean = ntc_j_mat.mean(axis=0)
        ntc_j_var = ntc_j_mat.var(axis=0, ddof=1)
        n_ntc_j = len(ntc_rows_j)

        for g in sorted(s1_rows_by_g.keys()):
            rows_g = s1_rows_by_g[g]
            if len(rows_g) < 5:
                continue
            g_mat = _fetch_jurkat_log1p(rows_g)
            g_mean = g_mat.mean(axis=0)
            g_var = g_mat.var(axis=0, ddof=1)
            se = np.sqrt(g_var / len(rows_g) + ntc_j_var / n_ntc_j + 1e-12)
            t_stat = (g_mean - ntc_j_mean) / se
            # Store top 300 largest-magnitude genes per S1 target for compact reproducible JSON
            top_idx = np.argsort(-np.abs(t_stat))[:300]
            jurkat_lookup_by_gene[g] = {
                "n_jurkat_cells": len(rows_g),
                "top300_tstat": {de_genes_clean[int(i)]: round(float(t_stat[int(i)]), 4) for i in top_idx},
            }

    dev20_payload = {
        "phase": "Study 1 Phase 2A (Strictly Dev-20 Outcomes + External Pre-2025 Jurkat B2 Lookup)",
        "blinding_status": "ONLY_20_DEV_GENES_READ_ALL_220_EVAL_GENES_SEALED",
        "panel_sha256": panel_sha256,
        "eval_genes_read_count": eval_genes_read_count,
        "dev_genes_requested": sorted(dev_set),
        "dev_rows_extracted": len(dev_row_idxs),
        "de_stats_layers_present": layer_keys,
        "de_measured_genes": de_genes_clean,
        "dev_outcomes": dev_outcomes_by_key,
    }
    dev20_out = ext_dir / "dev20_de_outcomes.json"
    dev20_out.write_text(json.dumps(dev20_payload) + "\n", encoding="utf-8")

    jurkat_b2_out = ext_dir / "jurkat_b2_lookup_s1.json"
    jurkat_b2_out.write_text(json.dumps(jurkat_lookup_by_gene) + "\n", encoding="utf-8")
    study_vol.commit()

    elapsed = time.time() - t0
    return {
        "blinding_status": dev20_payload["blinding_status"],
        "eval_genes_read_count": eval_genes_read_count,
        "dev_rows_extracted": len(dev_row_idxs),
        "n_de_measured_genes": len(de_genes_clean),
        "n_s1_jurkat_lookup_genes": len(jurkat_lookup_by_gene),
        "dev20_de_outcomes_sha256": _sha256_file(dev20_out),
        "jurkat_b2_lookup_sha256": _sha256_file(jurkat_b2_out),
        "elapsed_seconds": round(elapsed, 2),
        "estimated_all_resource_cpu_usd": round(elapsed * CPU_8C_32G_USD_PER_SEC, 4),
    }


@app.function(
    image=gpu_image,
    volumes={"/model_vol": model_vol.read_only(), "/vol": study_vol},
    gpu="L40S",
    cpu=8.0,
    memory=32768,
    timeout=7200,
    retries=0,
)
def run_dev20_prompt_calibration_gpu(
    dev_genes: list[str],
    eval_genes: list[str],
    panel_sha256: str,
    states: list[str] = ["Rest", "Stim8hr"],
    regimes: list[str] = ["unconditioned", "jurkat_global"],
    n_ntc_per_state: int = 4,
    max_tokens: int = 4096,
    temperature: float = 0.7,
    chunk_size: int = 128,
    hard_cap_usd: float = 1.80,
    base_seed: int = 20261230,
) -> dict[str, Any]:
    """Run bounded 320-prompt L40S calibration strictly on the 20 dev genes."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["VLLM_USE_FLASHINFER_SAMPLER"] = "0"

    import numpy as np
    import torch
    import transformers
    from transformers import AutoTokenizer
    import vllm
    from vllm import LLM, SamplingParams
    from vllm.inputs import TokensPrompt

    from tcell_perturb.cellgemma_serving import (
        BudgetGuard,
        build_wrapped_knockdown_prompt,
        compute_prompt_sha256,
        compute_run_manifest_sha256,
        derive_task_seed,
        make_task_uid,
        parse_and_deduplicate_genes,
        validate_checkpoint_record,
    )

    t_start = time.time()
    dev_sorted = sorted({g.strip().upper() for g in dev_genes})
    eval_set = {g.strip().upper() for g in eval_genes}
    if not set(dev_sorted).isdisjoint(eval_set):
        raise RuntimeError("BLINDING VIOLATION: eval gene passed to dev calibration!")

    ext_dir = Path("/vol/extracted")
    raw_dir = Path("/vol/raw")
    model_dir = Path(MODEL_CACHE_DIR)
    if not (model_dir / "config.json").exists():
        raise FileNotFoundError(f"Cached model missing at {model_dir}.")

    canonical_genes: list[str] = json.loads((ext_dir / "genes_canonical.json").read_text(encoding="utf-8"))
    valid_gene_set = frozenset(canonical_genes)
    ntc_meta: list[dict[str, Any]] = json.loads((ext_dir / "ntc_baselines_meta.json").read_text(encoding="utf-8"))
    ntc_npz = np.load(str(ext_dir / "ntc_baselines_log1p.npz"))
    ntc_log1p: np.ndarray = ntc_npz["ntc_log1p"]
    ntc_npz.close()

    kg_sentences: dict[str, str] = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))
    jurkat_prior_map = {
        k.upper(): float(v)
        for k, v in json.loads((raw_dir / "jurkat_mean_delta_global.json").read_text(encoding="utf-8")).items()
    }
    jurkat_shift_vec = np.array([jurkat_prior_map.get(g, 0.0) for g in canonical_genes], dtype=np.float32)

    # Select donor-balanced high-cell NTC baselines per state (1 per donor for n_ntc_per_state=4)
    donors = sorted({r["donor_id"] for r in ntc_meta})
    chosen_ntcs_by_state: dict[str, list[dict[str, Any]]] = {}
    for st in states:
        chosen_st: list[dict[str, Any]] = []
        # Round-robin across sorted donors, picking highest n_cells NTC guides deterministically
        by_d = {
            d: sorted(
                [r for r in ntc_meta if r["culture_condition"] == st and r["donor_id"] == d],
                key=lambda x: (-int(x["n_cells"]), str(x["guide_id"])),
            )
            for d in donors
        }
        cursor = {d: 0 for d in donors}
        while len(chosen_st) < n_ntc_per_state:
            added = False
            for d in donors:
                if cursor[d] < len(by_d[d]):
                    chosen_st.append(by_d[d][cursor[d]])
                    cursor[d] += 1
                    added = True
                    if len(chosen_st) == n_ntc_per_state:
                        break
            if not added:
                break
        chosen_ntcs_by_state[st] = chosen_st

    tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
    bos_id = tokenizer.bos_token_id
    eos_id = tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    stop_token_ids = [int(x) for x in (eos_id, eot_id) if x is not None and int(x) >= 0]

    # Build deterministic task list BEFORE loading vLLM
    tasks: list[dict[str, Any]] = []
    for regime in regimes:
        for st in states:
            for g in dev_sorted:
                for ntc_rank, ntc_row in enumerate(chosen_ntcs_by_state[st]):
                    ctrl_vec = ntc_log1p[int(ntc_row["ntc_idx"])]
                    wrapped = build_wrapped_knockdown_prompt(
                        g,
                        kg_sentences,
                        canonical_genes,
                        ctrl_vec,
                        regime=regime,
                        mean_shift=jurkat_shift_vec if regime == "jurkat_global" else None,
                        top_k=1000,
                    )
                    token_ids = tokenizer(wrapped, add_special_tokens=False)["input_ids"]
                    if bos_id is not None:
                        assert token_ids[0] == bos_id and token_ids[1] != bos_id
                    if len(token_ids) + max_tokens > 16384:
                        raise ValueError(f"Context overflow: {len(token_ids)} + {max_tokens} > 16384")
                    seed_val = derive_task_seed(
                        base_seed=base_seed,
                        arm="phase2_dev_calib",
                        target_gene=g,
                        culture_condition=st,
                        donor_id=ntc_row["donor_id"],
                        ntc_guide_id=ntc_row["guide_id"],
                        ntc_rank=ntc_rank,
                        repeat_idx=0,
                        prompt_regime=regime,
                    )
                    prompt_sha = compute_prompt_sha256(
                        token_ids, g, st, ntc_row["donor_id"], ntc_row["guide_id"], seed_val, regime
                    )
                    tasks.append(
                        {
                            "arm": "phase2_dev_calib",
                            "target_gene": g,
                            "culture_condition": st,
                            "donor_id": ntc_row["donor_id"],
                            "ntc_guide_id": ntc_row["guide_id"],
                            "ntc_idx": int(ntc_row["ntc_idx"]),
                            "ntc_rank": ntc_rank,
                            "repeat_idx": 0,
                            "prompt_regime": regime,
                            "seed": seed_val,
                            "prompt_len": len(token_ids),
                            "prompt_sha256": prompt_sha,
                            "prompt_token_ids": token_ids,
                        }
                    )

    if len({t["seed"] for t in tasks}) != len(tasks):
        raise RuntimeError("Seed collision detected across Phase 2 dev tasks!")

    input_hashes = {
        "panel_sha256": panel_sha256,
        "genes_canonical_sha256": _sha256_file(ext_dir / "genes_canonical.json"),
        "ntc_npz_sha256": _sha256_file(ext_dir / "ntc_baselines_log1p.npz"),
        "ntc_meta_sha256": _sha256_file(ext_dir / "ntc_baselines_meta.json"),
        "jurkat_prior_sha256": _sha256_file(raw_dir / "jurkat_mean_delta_global.json"),
        "kg_sentences_sha256": _sha256_file(model_dir / "kg_sentences.json"),
        "script_sha256": _sha256_file(Path(__file__)),
    }
    run_manifest = {
        "phase": "phase2_dev_calib",
        "model_repo": CELLGEMMA_REPO_ID,
        "model_pinned_sha": CELLGEMMA_PINNED_SHA,
        "input_hashes": input_hashes,
        "regimes": regimes,
        "states": states,
        "n_ntc_per_state": n_ntc_per_state,
        "sampling": {
            "temperature": temperature,
            "top_p": 1.0,
            "top_k": -1,
            "max_tokens": max_tokens,
            "stop_token_ids": stop_token_ids,
            "base_seed": base_seed,
        },
        "packages": {
            "vllm": str(getattr(vllm, "__version__", "")),
            "transformers": str(getattr(transformers, "__version__", "")),
            "torch": str(torch.__version__),
        },
    }
    run_manifest_sha = compute_run_manifest_sha256(run_manifest)

    ckpt_path = Path(f"/vol/audits/phase2_dev_calib_{run_manifest_sha[:16]}_ckpt.jsonl")
    timing_path = Path(f"/vol/audits/phase2_dev_calib_{run_manifest_sha[:16]}_chunks.jsonl")
    ckpt_path.parent.mkdir(parents=True, exist_ok=True)

    completed_by_uid: dict[str, dict[str, Any]] = {}
    if ckpt_path.exists():
        for line in ckpt_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                item = json.loads(line)
                uid = str(item["uid"])
                if uid in completed_by_uid:
                    raise RuntimeError(f"Duplicate uid in checkpoint: {uid}")
                completed_by_uid[uid] = item
    for t in tasks:
        uid = make_task_uid(t)
        if uid in completed_by_uid:
            validate_checkpoint_record(
                completed_by_uid[uid], expected_manifest_sha=run_manifest_sha, expected_task=t
            )

    prior_chunks = (
        [json.loads(ln) for ln in timing_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if timing_path.exists()
        else []
    )
    for c in prior_chunks:
        if c.get("run_manifest_sha256") != run_manifest_sha:
            raise RuntimeError("Foreign manifest found in timing ledger!")
    prior_spent_usd = sum(float(c["est_all_resource_usd"]) for c in prior_chunks)

    pending = [t for t in tasks if make_task_uid(t) not in completed_by_uid]
    guard = BudgetGuard(
        hard_cap_usd=hard_cap_usd,
        prior_spent_usd=prior_spent_usd,
        usd_per_sec=L40S_ALL_RES_USD_PER_SEC,
        startup_reserve_sec=90.0,
        worst_case_sec_per_prompt=2.4,  # 4096-token ceiling worst-case
    )
    if pending:
        # Check budget BEFORE loading vLLM!
        guard.check_before_model_load(min(chunk_size, len(pending)))

    t_load0 = time.time()
    llm = None
    if pending:
        llm = LLM(
            model=str(model_dir),
            dtype="bfloat16",
            max_model_len=16384,
            gpu_memory_utilization=0.90,
            enable_prefix_caching=True,
            enforce_eager=True,
            max_num_seqs=128,
        )
    load_sec = time.time() - t_load0

    for c_start in range(0, len(pending), chunk_size):
        chunk = pending[c_start : c_start + chunk_size]
        # Reserve next chunk BEFORE running it!
        guard.check_before_chunk(time.time() - t_start, len(chunk))

        prompts = [TokensPrompt(prompt_token_ids=t["prompt_token_ids"]) for t in chunk]
        params = [
            SamplingParams(
                temperature=temperature,
                top_p=1.0,
                top_k=-1,
                max_tokens=max_tokens,
                stop=["<turn|>", "<eos>"],
                stop_token_ids=stop_token_ids,
                seed=t["seed"],
                skip_special_tokens=True,
            )
            for t in chunk
        ]
        tg0 = time.time()
        outputs = llm.generate(prompts, params, use_tqdm=False)
        tg_dt = time.time() - tg0

        new_lines: list[str] = []
        chunk_toks = 0
        for t, out in zip(chunk, outputs):
            comp = out.outputs[0]
            out_ids = list(comp.token_ids)
            n_out = len(out_ids)
            chunk_toks += n_out
            raw_text = comp.text.strip()
            p_full = parse_and_deduplicate_genes(raw_text, valid_gene_set, conflict_policy="first_wins")

            # Also decode exact 2048-token prefix so 2048 vs 4096 is evaluated at $0 extra!
            if n_out > 2048:
                text_2048 = tokenizer.decode(out_ids[:2048], skip_special_tokens=True).strip()
                p_2048 = parse_and_deduplicate_genes(text_2048, valid_gene_set, conflict_policy="first_wins")
            else:
                p_2048 = p_full

            uid = make_task_uid(t)
            rec = {
                "arm": t["arm"],
                "target_gene": t["target_gene"],
                "culture_condition": t["culture_condition"],
                "donor_id": t["donor_id"],
                "ntc_guide_id": t["ntc_guide_id"],
                "ntc_rank": t["ntc_rank"],
                "repeat_idx": t["repeat_idx"],
                "prompt_regime": t["prompt_regime"],
                "seed": t["seed"],
                "prompt_sha256": t["prompt_sha256"],
                "prompt_tokens": t["prompt_len"],
                "output_tokens": n_out,
                "finish_reason": str(comp.finish_reason),
                "dup_same_sign": p_full.duplicate_same_sign_count,
                "sign_conflicts": p_full.sign_conflict_count,
                "unknown_gene_tokens": p_full.unknown_gene_token_count,
                "up_genes_4096": list(p_full.up_genes),
                "down_genes_4096": list(p_full.down_genes),
                "up_genes_2048": list(p_2048.up_genes),
                "down_genes_2048": list(p_2048.down_genes),
            }
            item = {
                "uid": uid,
                "run_manifest_sha256": run_manifest_sha,
                "prompt_sha256": t["prompt_sha256"],
                "gen_record": rec,
            }
            completed_by_uid[uid] = item
            new_lines.append(json.dumps(item))

        wall_s = tg_dt + (load_sec if c_start == 0 else 0.0)
        chunk_rec = {
            "run_manifest_sha256": run_manifest_sha,
            "chunk_n_prompts": len(chunk),
            "chunk_output_tokens": int(chunk_toks),
            "load_seconds": round(load_sec if c_start == 0 else 0.0, 2),
            "gen_seconds": round(tg_dt, 2),
            "est_all_resource_usd": round(wall_s * L40S_ALL_RES_USD_PER_SEC, 4),
        }
        with ckpt_path.open("a", encoding="utf-8") as fh:
            fh.write("\n".join(new_lines) + "\n")
        with timing_path.open("a", encoding="utf-8") as tfh:
            tfh.write(json.dumps(chunk_rec) + "\n")
        study_vol.commit()
        print(
            f"[phase2_dev_calib] {len(completed_by_uid)}/{len(tasks)} done | "
            f"chunk_gen={tg_dt:.1f}s ({chunk_toks / max(tg_dt, 1e-6):.0f} tok/s) | "
            f"est_chunk=${chunk_rec['est_all_resource_usd']:.4f}",
            flush=True,
        )

    all_chunks = [
        json.loads(ln) for ln in timing_path.read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    gen_records = [completed_by_uid[make_task_uid(t)]["gen_record"] for t in tasks]
    total_gen_s = sum(float(c["gen_seconds"]) for c in all_chunks)
    total_load_s = sum(float(c["load_seconds"]) for c in all_chunks)
    total_out_toks = sum(int(r["output_tokens"]) for r in gen_records)
    total_all_res_usd = round((total_load_s + total_gen_s) * L40S_ALL_RES_USD_PER_SEC, 4)

    result = {
        "phase": "Study 1 Phase 2B (20-Gene Dev Prompt Calibration on L40S)",
        "blinding_status": "DEV20_ONLY_ALL_220_EVAL_GENES_SEALED",
        "dev_genes_used": dev_sorted,
        "eval_genes_touched": [],
        "model_repo": CELLGEMMA_REPO_ID,
        "model_pinned_sha": CELLGEMMA_PINNED_SHA,
        "run_manifest_sha256": run_manifest_sha,
        "input_hashes": input_hashes,
        "sampling_config": run_manifest["sampling"],
        "chunk_timing_records": all_chunks,
        "throughput_and_cost": {
            "n_generations": len(gen_records),
            "total_output_tokens": total_out_toks,
            "mean_output_tokens": round(total_out_toks / max(len(gen_records), 1), 2),
            "hit_max_tokens_4096_count": sum(1 for r in gen_records if r["finish_reason"] == "length"),
            "exceeded_2048_tokens_count": sum(1 for r in gen_records if int(r["output_tokens"]) > 2048),
            "load_seconds": round(total_load_s, 2),
            "generation_seconds": round(total_gen_s, 2),
            "aggregate_tok_per_sec": round(total_out_toks / max(total_gen_s, 1e-6), 2),
            "sec_per_prompt": round(total_gen_s / max(len(gen_records), 1), 4),
            "l40s_all_resource_usd_per_hour": round(L40S_ALL_RES_USD_PER_HOUR, 4),
            "estimated_all_resource_usd": total_all_res_usd,
        },
        "generation_records": gen_records,
    }
    vol_out = Path("/vol/audits/phase2_dev20_calib_gpu.json")
    vol_out.write_text(json.dumps(result) + "\n", encoding="utf-8")
    study_vol.commit()
    return result


@app.local_entrypoint()
def main(
    panel_path: str = "results/study1_prereveal_panel_lock.json",
    skip_cpu: bool = False,
    cpu_only: bool = False,
) -> None:
    panel = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    eval_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "eval")
    s1_genes = sorted(r["gene"] for r in panel["records"] if r["stratum"] == "S1_jurkat_seen")

    if not skip_cpu:
        cpu_res = extract_dev20_and_jurkat_baseline.remote(
            dev_genes=dev_genes,
            eval_genes=eval_genes,
            s1_jurkat_genes=s1_genes,
            panel_sha256=panel["panel_sha256"],
        )
        cpu_out = Path("results/phase2_dev20_extraction_audit.json")
        cpu_out.parent.mkdir(parents=True, exist_ok=True)
        cpu_out.write_text(json.dumps(cpu_res, indent=2) + "\n", encoding="utf-8")
        print(
            f"=== PHASE 2A COMPLETE: dev_rows={cpu_res['dev_rows_extracted']}, "
            f"s1_jurkat={cpu_res['n_s1_jurkat_lookup_genes']}, "
            f"cpu=${cpu_res['estimated_all_resource_cpu_usd']:.4f} ==="
        )
    if cpu_only:
        return

    gpu_res = run_dev20_prompt_calibration_gpu.remote(
        dev_genes=dev_genes,
        eval_genes=eval_genes,
        panel_sha256=panel["panel_sha256"],
    )
    gpu_out = Path("data/processed/phase2_dev20_calib_gpu.json")
    gpu_out.parent.mkdir(parents=True, exist_ok=True)
    gpu_out.write_text(json.dumps(gpu_res) + "\n", encoding="utf-8")
    # Save compact metadata summary (without bulky per-prompt gene lists) into tracked results/
    compact = {k: v for k, v in gpu_res.items() if k != "generation_records"}
    compact_out = Path("results/phase2_dev20_gpu_audit.json")
    compact_out.write_text(json.dumps(compact, indent=2) + "\n", encoding="utf-8")
    tc = gpu_res["throughput_and_cost"]
    print(
        f"=== PHASE 2B COMPLETE: {tc['n_generations']} gens | mean_toks={tc['mean_output_tokens']} | "
        f"{tc['aggregate_tok_per_sec']} tok/s ({tc['sec_per_prompt']} s/prompt) | "
        f"est_all_res=${tc['estimated_all_resource_usd']:.4f} ==="
    )
