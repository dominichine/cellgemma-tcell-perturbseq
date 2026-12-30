"""Study 1 Phase 2D: Refresh dev-20 outcomes/Jurkat B2 for the keep_min_cells panel & run 3-arm rescue calibration.

Compares 3 arms head-to-head on the newly locked 20 dev genes x 2 states (`Rest`, `Stim8hr`) x 4 donors
= 480 prompts at `max_tokens = 2048` using exact official HF README `jurkat_global` prompt format:
  1. `raw_flex`: Native 10x Flex GWCD4i NTC Source: (0 RPL*/RPS*, 0 EEF1A1/GAPDH/PTMA/PABPC1)
  2. `flex_rescue_10x3p`: Same GWCD4i Rest/Stim8hr profile + scale-aligned 10x-3'-polyA values for ONLY the 1,268 unprobed KG genes
  3. `flex_rescue_parse_cd4`: Same GWCD4i Rest/Stim8hr profile + scale-aligned Parse-3'-primary-CD4+ values for ONLY the 1,268 unprobed KG genes

BLINDING & BUDGET GUARANTEES:
  - Touches ZERO of the 220 held-out eval genes (enforced by explicit disjointness assertions).
  - Enforces BudgetGuard(hard_cap_usd=1.20) BEFORE model load and BEFORE every 128-prompt chunk.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import time
from typing import Any

import modal

MODAL_ENV = "research"
MODEL_VOLUME_NAME = "bio-counterexamples-round2"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"
CELLGEMMA_REPO_ID = "google/cellgemma-e4b"
CELLGEMMA_PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"
MODEL_CACHE_DIR = "/model_vol/hf_model/cellgemma-e4b-6212145e"
L40S_ALL_RES_USD_PER_HOUR = 1.99 + 8.0 * 0.0473 + 32.0 * 0.008
L40S_ALL_RES_USD_PER_SEC = L40S_ALL_RES_USD_PER_HOUR / 3600.0

app = modal.App("cellgemma-study1-phase2d-rescue-calib")
model_vol = modal.Volume.from_name(MODEL_VOLUME_NAME, environment_name=MODAL_ENV)
study_vol = modal.Volume.from_name(STUDY_VOLUME_NAME, environment_name=MODAL_ENV)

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


@app.function(
    image=gpu_image,
    volumes={"/model_vol": model_vol.read_only(), "/vol": study_vol},
    gpu="L40S",
    cpu=8.0,
    memory=32768,
    timeout=3600,
    retries=0,
)
def run_dev20_rescue_calib_gpu(
    dev_genes: list[str],
    eval_genes: list[str],
    panel_sha256: str,
    states: list[str] = ["Rest", "Stim8hr"],
    arms: list[str] = ["raw_flex", "flex_rescue_10x3p", "flex_rescue_parse_cd4"],
    n_ntc_per_state: int = 4,
    max_tokens: int = 2048,
    temperature: float = 0.7,
    chunk_size: int = 128,
    hard_cap_usd: float = 1.20,
    base_seed: int = 20261231,
) -> dict[str, Any]:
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
        merge_unprobed_rescue_profile,
        parse_and_deduplicate_genes,
        validate_checkpoint_record,
    )

    t_start = time.time()
    dev_sorted = sorted({g.strip().upper() for g in dev_genes})
    eval_set = {g.strip().upper() for g in eval_genes}
    if not set(dev_sorted).isdisjoint(eval_set):
        raise RuntimeError("BLINDING VIOLATION: eval gene passed to dev20 rescue calibration!")

    ext_dir = Path("/vol/extracted")
    raw_dir = Path("/vol/raw")
    model_dir = Path(MODEL_CACHE_DIR)

    gw_genes: list[str] = json.loads((ext_dir / "genes_canonical.json").read_text(encoding="utf-8"))
    ntc_meta: list[dict[str, Any]] = json.loads((ext_dir / "ntc_baselines_meta.json").read_text(encoding="utf-8"))
    ntc_npz = np.load(str(ext_dir / "ntc_baselines_log1p.npz"))
    ntc_log1p: np.ndarray = ntc_npz["ntc_log1p"]
    ntc_npz.close()

    rescue_ref = json.loads((ext_dir / "flex_rescue_unprobed_profiles.json").read_text(encoding="utf-8"))
    kg_sentences: dict[str, str] = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))
    valid_kg_genes = frozenset(kg_sentences.keys())

    jurkat_prior_map = {
        k.upper(): float(v)
        for k, v in json.loads((raw_dir / "jurkat_mean_delta_global.json").read_text(encoding="utf-8")).items()
    }

    # Build arm-specific gene lists & shift vectors
    arm_gene_lists: dict[str, list[str]] = {}
    arm_shift_vecs: dict[str, np.ndarray] = {}
    arm_profiles: dict[str, dict[str, float] | None] = {
        "raw_flex": None,
        "flex_rescue_10x3p": rescue_ref["profile_10x3p_scaled"],
        "flex_rescue_parse_cd4": rescue_ref["profile_parse_cd4_scaled"],
    }
    for arm_name in arms:
        prof = arm_profiles[arm_name]
        if prof is None:
            g_list = list(gw_genes)
        else:
            _, g_list = merge_unprobed_rescue_profile(ntc_log1p[0], gw_genes, prof)
        arm_gene_lists[arm_name] = g_list
        arm_shift_vecs[arm_name] = np.array([jurkat_prior_map.get(g, 0.0) for g in g_list], dtype=np.float32)

    # Donor-balanced high-cell NTC baselines per state (1 per donor)
    donors = sorted({r["donor_id"] for r in ntc_meta})
    chosen_ntcs_by_state: dict[str, list[dict[str, Any]]] = {}
    for st in states:
        chosen_st: list[dict[str, Any]] = []
        by_d = {
            d: sorted(
                [r for r in ntc_meta if r["culture_condition"] == st and r["donor_id"] == d],
                key=lambda x: (-int(x["n_cells"]), str(x["guide_id"])),
            )
            for d in donors
        }
        cursor = {d: 0 for d in donors}
        while len(chosen_st) < n_ntc_per_state:
            for d in donors:
                if cursor[d] < len(by_d[d]):
                    chosen_st.append(by_d[d][cursor[d]])
                    cursor[d] += 1
                    if len(chosen_st) == n_ntc_per_state:
                        break
        chosen_ntcs_by_state[st] = chosen_st

    tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
    bos_id = tokenizer.bos_token_id
    eos_id = tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    stop_token_ids = [int(x) for x in (eos_id, eot_id) if x is not None and int(x) >= 0]

    tasks: list[dict[str, Any]] = []
    for arm_name in arms:
        prof = arm_profiles[arm_name]
        g_list = arm_gene_lists[arm_name]
        shift_vec = arm_shift_vecs[arm_name]
        for st in states:
            for g in dev_sorted:
                for ntc_rank, ntc_row in enumerate(chosen_ntcs_by_state[st]):
                    raw_ctrl = ntc_log1p[int(ntc_row["ntc_idx"])]
                    if prof is None:
                        ctrl_vec = raw_ctrl
                    else:
                        ctrl_vec, _ = merge_unprobed_rescue_profile(raw_ctrl, gw_genes, prof)
                    wrapped = build_wrapped_knockdown_prompt(
                        g,
                        kg_sentences,
                        g_list,
                        ctrl_vec,
                        regime="jurkat_global",
                        mean_shift=shift_vec,
                        top_k=1000,
                    )
                    token_ids = tokenizer(wrapped, add_special_tokens=False)["input_ids"]
                    if bos_id is not None:
                        assert token_ids[0] == bos_id and token_ids[1] != bos_id
                    if len(token_ids) + max_tokens > 16384:
                        raise ValueError("Context overflow.")
                    seed_val = derive_task_seed(
                        base_seed=base_seed,
                        arm=arm_name,
                        target_gene=g,
                        culture_condition=st,
                        donor_id=ntc_row["donor_id"],
                        ntc_guide_id=ntc_row["guide_id"],
                        ntc_rank=ntc_rank,
                        repeat_idx=0,
                        prompt_regime="jurkat_global",
                    )
                    prompt_sha = compute_prompt_sha256(
                        token_ids, g, st, ntc_row["donor_id"], ntc_row["guide_id"], seed_val, f"{arm_name}:jurkat_global"
                    )
                    tasks.append(
                        {
                            "arm": arm_name,
                            "target_gene": g,
                            "culture_condition": st,
                            "donor_id": ntc_row["donor_id"],
                            "ntc_guide_id": ntc_row["guide_id"],
                            "ntc_rank": ntc_rank,
                            "repeat_idx": 0,
                            "prompt_regime": "jurkat_global",
                            "seed": seed_val,
                            "prompt_len": len(token_ids),
                            "prompt_sha256": prompt_sha,
                            "prompt_token_ids": token_ids,
                        }
                    )

    if len({t["seed"] for t in tasks}) != len(tasks):
        raise RuntimeError("Seed collision detected!")

    input_hashes = {
        "panel_sha256": panel_sha256,
        "ntc_npz_sha256": _sha256_file(ext_dir / "ntc_baselines_log1p.npz"),
        "rescue_ref_sha256": _sha256_file(ext_dir / "flex_rescue_unprobed_profiles.json"),
        "jurkat_prior_sha256": _sha256_file(raw_dir / "jurkat_mean_delta_global.json"),
        "kg_sentences_sha256": _sha256_file(model_dir / "kg_sentences.json"),
        "script_sha256": _sha256_file(Path(__file__)),
    }
    run_manifest = {
        "phase": "phase2d_dev20_rescue_calib",
        "model_repo": CELLGEMMA_REPO_ID,
        "model_pinned_sha": CELLGEMMA_PINNED_SHA,
        "input_hashes": input_hashes,
        "arms": arms,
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

    ckpt_path = Path(f"/vol/audits/phase2d_rescue_{run_manifest_sha[:16]}_ckpt.jsonl")
    timing_path = Path(f"/vol/audits/phase2d_rescue_{run_manifest_sha[:16]}_chunks.jsonl")
    ckpt_path.parent.mkdir(parents=True, exist_ok=True)

    completed_by_uid: dict[str, dict[str, Any]] = {}
    if ckpt_path.exists():
        for line in ckpt_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                item = json.loads(line)
                completed_by_uid[str(item["uid"])] = item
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
    prior_spent_usd = sum(float(c["est_all_resource_usd"]) for c in prior_chunks)
    pending = [t for t in tasks if make_task_uid(t) not in completed_by_uid]

    guard = BudgetGuard(
        hard_cap_usd=hard_cap_usd,
        prior_spent_usd=prior_spent_usd,
        usd_per_sec=L40S_ALL_RES_USD_PER_SEC,
        startup_reserve_sec=90.0,
        worst_case_sec_per_prompt=1.8,
    )
    if pending:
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
            n_out = len(comp.token_ids)
            chunk_toks += n_out
            p = parse_and_deduplicate_genes(comp.text.strip(), valid_kg_genes, conflict_policy="first_wins")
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
                "dup_same_sign": p.duplicate_same_sign_count,
                "sign_conflicts": p.sign_conflict_count,
                "up_genes": list(p.up_genes),
                "down_genes": list(p.down_genes),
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
            f"[phase2d_rescue] {len(completed_by_uid)}/{len(tasks)} done | "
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

    result = {
        "phase": "Study 1 Phase 2D (Dev-20 3-Arm Ribosomal-Rescue Calibration on L40S)",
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
            "load_seconds": round(total_load_s, 2),
            "generation_seconds": round(total_gen_s, 2),
            "aggregate_tok_per_sec": round(total_out_toks / max(total_gen_s, 1e-6), 2),
            "sec_per_prompt": round(total_gen_s / max(len(gen_records), 1), 4),
            "l40s_all_resource_usd_per_hour": round(L40S_ALL_RES_USD_PER_HOUR, 4),
            "estimated_all_resource_usd": round((total_load_s + total_gen_s) * L40S_ALL_RES_USD_PER_SEC, 4),
        },
        "generation_records": gen_records,
    }
    Path("/vol/audits/phase2d_dev20_rescue_gpu.json").write_text(json.dumps(result) + "\n", encoding="utf-8")
    study_vol.commit()
    return result


@app.local_entrypoint()
def main(panel_path: str = "results/study1_prereveal_panel_lock.json") -> None:
    panel = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    eval_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "eval")

    gpu_res = run_dev20_rescue_calib_gpu.remote(
        dev_genes=dev_genes,
        eval_genes=eval_genes,
        panel_sha256=panel["panel_sha256"],
    )
    gpu_out = Path("data/processed/phase2d_dev20_rescue_gpu.json")
    gpu_out.parent.mkdir(parents=True, exist_ok=True)
    gpu_out.write_text(json.dumps(gpu_res) + "\n", encoding="utf-8")
    compact = {k: v for k, v in gpu_res.items() if k != "generation_records"}
    Path("results/phase2d_dev20_rescue_gpu_audit.json").write_text(
        json.dumps(compact, indent=2) + "\n", encoding="utf-8"
    )
    tc = gpu_res["throughput_and_cost"]
    print(
        f"=== PHASE 2D RESCUE CALIB COMPLETE: {tc['n_generations']} gens | "
        f"mean_toks={tc['mean_output_tokens']} | {tc['aggregate_tok_per_sec']} tok/s | "
        f"est_all_res=${tc['estimated_all_resource_usd']:.4f} ==="
    )
