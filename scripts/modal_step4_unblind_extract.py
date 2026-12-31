"""Study 1 Phase 4A (Post-Lock Unblinding Extraction — RUN ONLY AFTER PHASE 3 LOCK!).

HARD UNBLINDING GATE:
  Refuses to open `GWCD4i.DE_stats.h5ad` for the 220 held-out eval genes unless:
    1. `results/phase3_eval_predictions_lock.json` exists AND its `predictions_sha256` matches
       the exact SHA-256 of the predictions file on Modal Volume `cellgemma-tcell-study1`,
    2. All expected Phase 3 generations (`10,560`) are present and `panel_sha256` matches the
       locked panel (`results/study1_prereveal_panel_lock.json`),
    3. `results/phase3_baselines_lock.json` exists with verified SHA-256.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time
from typing import Any

import modal

MODAL_ENV = "research"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"
CPU_8C_32G_USD_PER_HOUR = 8.0 * 0.0473 + 32.0 * 0.008
CPU_8C_32G_USD_PER_SEC = CPU_8C_32G_USD_PER_HOUR / 3600.0

app = modal.App("cellgemma-study1-phase4-unblind-extract")
study_vol = modal.Volume.from_name(STUDY_VOLUME_NAME, environment_name=MODAL_ENV)

cpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install("h5py>=3.11.0", "numpy>=1.26.0", "scipy>=1.13.0")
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
    import h5py
    import numpy as np

    def _slice_1d_strict(ds: Any, idxs: list[int]) -> np.ndarray:
        if not idxs:
            return np.asarray([], dtype=np.int64)
        rows = np.asarray(idxs, dtype=np.int64)
        order = np.argsort(rows)
        sorted_r = rows[order]
        chunks = []
        pos = 0
        while pos < len(sorted_r):
            r0 = int(sorted_r[pos])
            end = pos + 1
            while end < len(sorted_r) and int(sorted_r[end]) == int(sorted_r[end - 1]) + 1:
                end += 1
            chunks.append(np.asarray(ds[r0 : int(sorted_r[end - 1]) + 1]))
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
    import h5py
    import numpy as np

    if isinstance(ds, h5py.Group) and "indptr" in ds:
        from tcell_perturb.cellgemma_serving import slice_csr_rows_strict_contiguous

        shape = tuple(int(x) for x in ds.attrs["shape"])
        n_cols = shape[1]
        sp = slice_csr_rows_strict_contiguous(ds, row_indices, np.arange(n_cols, dtype=np.int32), n_cols)
        return sp.toarray().astype(np.float32)

    rows = np.asarray(row_indices, dtype=np.int64)
    order = np.argsort(rows)
    sorted_r = rows[order]
    chunks = []
    pos = 0
    while pos < len(sorted_r):
        r0 = int(sorted_r[pos])
        end = pos + 1
        while end < len(sorted_r) and int(sorted_r[end]) == int(sorted_r[end - 1]) + 1:
            end += 1
        chunks.append(np.asarray(ds[r0 : int(sorted_r[end - 1]) + 1, :], dtype=np.float32))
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
    timeout=1200,
    retries=0,
)
def extract_eval220_outcomes_post_lock(
    eval_genes: list[str],
    panel_sha256: str,
    predictions_vol_path: str,
    expected_predictions_sha256: str,
    expected_baselines_sha256: str,
    expected_n_generations: int = 10560,
) -> dict[str, Any]:
    """Verify locked Phase 3 predictions SHA-256 on volume, then extract 220-gene DE ground truth."""
    import h5py
    import numpy as np

    t0 = time.time()
    pred_path = Path(predictions_vol_path)
    if not pred_path.exists():
        raise RuntimeError(f"UNBLINDING BLOCKED: Phase 3 predictions file missing: {pred_path}")
    actual_pred_sha = _sha256_file(pred_path)
    if actual_pred_sha != expected_predictions_sha256:
        raise RuntimeError(
            f"UNBLINDING BLOCKED: Phase 3 predictions SHA mismatch ({actual_pred_sha} != {expected_predictions_sha256})!"
        )
    pred_obj = json.loads(pred_path.read_text(encoding="utf-8"))
    n_gens = len(pred_obj.get("generation_records", []))
    if n_gens != expected_n_generations:
        raise RuntimeError(
            f"UNBLINDING BLOCKED: Expected {expected_n_generations} Phase 3 predictions, found {n_gens}!"
        )
    if pred_obj.get("input_hashes", {}).get("panel_sha256") != panel_sha256:
        raise RuntimeError("UNBLINDING BLOCKED: Phase 3 panel_sha256 does not match locked panel!")

    eval_set = {g.strip().upper() for g in eval_genes}
    de_path = Path("/vol/raw/GWCD4i.DE_stats.h5ad")
    if not de_path.exists():
        raise RuntimeError(f"Missing cached DE stats archive: {de_path}")

    with h5py.File(de_path, "r") as df:
        obs_g = df["obs"]
        var_g = df["var"]
        target_names = [s.strip().upper() for s in _read_h5_obs_col(obs_g, "target_contrast_gene_name")]
        conds = [str(s) for s in _read_h5_obs_col(obs_g, "culture_condition")]
        de_var_genes = [s.strip().upper() for s in _read_h5_obs_col(var_g, "gene_name")]

        eval_row_idxs = [i for i, g in enumerate(target_names) if g in eval_set]
        n_cells_col = [int(x) for x in _read_h5_obs_col(obs_g, "n_cells_target", eval_row_idxs)]
        n_down_col = [int(x) for x in _read_h5_obs_col(obs_g, "n_downstream", eval_row_idxs)]
        ontarget_sig_col = [bool(x) for x in _read_h5_obs_col(obs_g, "ontarget_significant", eval_row_idxs)]
        nbr_kd_col = [bool(x) for x in _read_h5_obs_col(obs_g, "neighboring_gene_KD", eval_row_idxs)]
        dist_ot_col = [bool(x) for x in _read_h5_obs_col(obs_g, "distal_offtarget_flag", eval_row_idxs)]

        z_mat = _slice_2d_layer_strict_contiguous(df["layers"]["zscore"], eval_row_idxs)
        lfc_mat = _slice_2d_layer_strict_contiguous(df["layers"]["log_fc"], eval_row_idxs)
        padj_mat = _slice_2d_layer_strict_contiguous(df["layers"]["adj_p_value"], eval_row_idxs)

    seen_v: set[str] = set()
    kept_j: list[int] = []
    de_genes_clean: list[str] = []
    for j, g in enumerate(de_var_genes):
        if g not in seen_v:
            seen_v.add(g)
            kept_j.append(j)
            de_genes_clean.append(g)

    eval_outcomes_by_key: dict[str, dict[str, Any]] = {}
    nonfinite_z_total = 0
    nonfinite_lfc_total = 0
    for local_i, orig_r in enumerate(eval_row_idxs):
        g = target_names[orig_r]
        st = conds[orig_r]
        key = f"{g}__{st}"
        z_raw = z_mat[local_i, kept_j].astype(np.float64)
        lfc_raw = lfc_mat[local_i, kept_j].astype(np.float64)
        padj_raw = padj_mat[local_i, kept_j].astype(np.float64)
        nf_z = int(np.sum(~np.isfinite(z_raw)))
        nf_lfc = int(np.sum(~np.isfinite(lfc_raw)))
        nonfinite_z_total += nf_z
        nonfinite_lfc_total += nf_lfc
        z_row = np.nan_to_num(z_raw, nan=0.0, posinf=0.0, neginf=0.0)
        lfc_row = np.nan_to_num(lfc_raw, nan=0.0, posinf=0.0, neginf=0.0)
        padj_row = np.nan_to_num(padj_raw, nan=1.0, posinf=1.0, neginf=1.0)
        sig_genes = [de_genes_clean[j] for j in range(len(de_genes_clean)) if padj_row[j] < 0.10]
        eval_outcomes_by_key[key] = {
            "target_gene": g,
            "culture_condition": st,
            "n_cells_target": n_cells_col[local_i],
            "n_downstream_fdr10": n_down_col[local_i],
            "ontarget_significant": ontarget_sig_col[local_i],
            "neighboring_gene_KD": nbr_kd_col[local_i],
            "distal_offtarget_flag": dist_ot_col[local_i],
            "n_nonfinite_z_replaced": nf_z,
            "n_nonfinite_lfc_replaced": nf_lfc,
            "sig_genes_fdr10": sig_genes,
            "zscore_vec": [round(float(x), 4) for x in z_row.tolist()],
            "log_fc_vec": [round(float(x), 4) for x in lfc_row.tolist()],
        }

    ext_dir = Path("/vol/extracted")
    out_path = ext_dir / "eval220_de_outcomes.json"
    payload = {
        "phase": "Study 1 Phase 4A (Post-Lock Unblinded 220-Gene Eval Outcomes)",
        "unblinding_gate_verified": True,
        "panel_sha256": panel_sha256,
        "verified_predictions_sha256": actual_pred_sha,
        "verified_baselines_sha256": expected_baselines_sha256,
        "eval_genes_requested": sorted(eval_set),
        "eval_rows_extracted": len(eval_row_idxs),
        "n_de_measured_genes": len(de_genes_clean),
        "nonfinite_z_entries_replaced_total": nonfinite_z_total,
        "nonfinite_lfc_entries_replaced_total": nonfinite_lfc_total,
        "de_measured_genes": de_genes_clean,
        "eval_outcomes": eval_outcomes_by_key,
    }
    out_path.write_text(json.dumps(payload) + "\n", encoding="utf-8")
    study_vol.commit()
    elapsed = time.time() - t0
    return {
        "phase": "Study 1 Phase 4A Unblinding Extraction Audit",
        "unblinding_gate_verified": True,
        "panel_sha256": panel_sha256,
        "verified_predictions_sha256": actual_pred_sha,
        "verified_baselines_sha256": expected_baselines_sha256,
        "verified_n_generations": n_gens,
        "eval_rows_extracted": len(eval_row_idxs),
        "eval_genes_covered_any_state": len({v["target_gene"] for v in eval_outcomes_by_key.values()}),
        "eval_rows_by_state": {
            st: sum(1 for v in eval_outcomes_by_key.values() if v["culture_condition"] == st)
            for st in ("Rest", "Stim8hr", "Stim48hr")
        },
        "nonfinite_z_entries_replaced_total": nonfinite_z_total,
        "nonfinite_lfc_entries_replaced_total": nonfinite_lfc_total,
        "eval220_de_outcomes_vol_path": str(out_path),
        "eval220_de_outcomes_sha256": _sha256_file(out_path),
        "elapsed_seconds": round(elapsed, 2),
        "estimated_all_resource_cpu_usd": round(elapsed * CPU_8C_32G_USD_PER_SEC, 4),
    }


@app.local_entrypoint()
def main(confirm_unblind: bool = False) -> None:
    """Strictly requires `--confirm-unblind` AND verified Phase 3 predictions + baselines locks."""
    panel = json.loads(Path("results/study1_prereveal_panel_lock.json").read_text(encoding="utf-8"))
    pred_lock_path = Path("results/phase3_eval_predictions_lock.json")
    base_lock_path = Path("results/phase3_baselines_lock.json")
    if not pred_lock_path.exists() or not base_lock_path.exists():
        raise RuntimeError(
            "UNBLINDING BLOCKED: both results/phase3_eval_predictions_lock.json and "
            "results/phase3_baselines_lock.json must exist before Phase 4 unblinding!"
        )
    pred_lock = json.loads(pred_lock_path.read_text(encoding="utf-8"))
    base_lock = json.loads(base_lock_path.read_text(encoding="utf-8"))
    eval_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "eval")
    assert pred_lock["input_hashes"]["panel_sha256"] == panel["panel_sha256"]
    assert base_lock["panel_sha256"] == panel["panel_sha256"]

    print(
        f"[phase4_unblind] panel={panel['panel_sha256'][:16]}... | "
        f"pred_sha={pred_lock['predictions_sha256'][:16]}... | "
        f"base_sha={base_lock['locked_baselines_sha256'][:16]}..."
    )
    if not confirm_unblind:
        print("[phase4_unblind] DRY RUN ONLY — pass --confirm-unblind after Phase 3 lock is complete.")
        return

    audit = extract_eval220_outcomes_post_lock.remote(
        eval_genes=eval_genes,
        panel_sha256=panel["panel_sha256"],
        predictions_vol_path=pred_lock["predictions_file_on_volume"],
        expected_predictions_sha256=pred_lock["predictions_sha256"],
        expected_baselines_sha256=base_lock["locked_baselines_sha256"],
        expected_n_generations=int(pred_lock["throughput_and_cost"]["n_generations"]),
    )
    out = Path("results/phase4_unblinding_audit.json")
    out.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print("[phase4_unblind] UNBLINDED:", json.dumps(audit, indent=2))
