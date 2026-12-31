"""Study 1 Phase 3 (Production L40S Runner — HELD until Gate 1 Codex review & Dom's go-ahead).

Runs strictly blinded CellGemma Stage-1 inference on all 220 held-out evaluation genes across
all 3 primary human CD4+ T-cell activation states (`Rest`, `Stim8hr`, `Stim48hr`) under TWO
paired arms:
  1. `raw_flex`: Native 10x Flex GWCD4i NTC baselines
  2. `<frozen_rescue_arm>`: Same GWCD4i Rest/Stim8hr/Stim48hr baselines + scale-aligned unprobed
     KG genes (100 RPL*/RPS* + EEF1A1/GAPDH/PTMA/PABPC1/etc.), preserving 100% of native probed ranks

BLINDING, RELIABILITY & BUDGET GUARANTEES:
  - Never opens `GWCD4i.DE_stats.h5ad` or any targeting-guide expression matrix.
  - Enforces strict disjointness from the 20 dev genes and verifies `panel_sha256`.
  - Uses SHA-256 unique task seeds (`derive_task_seed`), full inner+outer `validate_checkpoint_record`,
    manifest-bound JSONL checkpoints every 128 prompts, and pre-load + pre-chunk `BudgetGuard`.
  - Designed for `modal deploy` + `.spawn()` (immune to laptop sleep) with `retries=0`.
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

app = modal.App("cellgemma-study1-phase3-eval-infer")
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
    timeout=15000,
    retries=0,
)
def run_phase3_eval_gpu(
    eval_genes: list[str],
    dev_genes: list[str],
    panel_sha256: str,
    excluded_historical_genes: list[str] | None = None,
    arms: list[str] = ["raw_flex", "flex_rescue_10x3p"],
    states: list[str] = ["Rest", "Stim8hr", "Stim48hr"],
    n_ntc_per_state: int = 8,
    max_tokens: int = 2048,
    temperature: float = 0.7,
    chunk_size: int = 128,
    hard_cap_usd: float = 11.5,
    prior_billed_usd: float = 0.0,
    base_seed: int = 20261231,
) -> dict[str, Any]:
    """Execute blinded Phase 3 inference on the 220 held-out evaluation genes."""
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
        PREAMBLE_JURKAT_GLOBAL,
        build_wrapped_knockdown_prompt,
        compute_prompt_sha256,
        compute_run_manifest_sha256,
        derive_task_seed,
        format_knockdown_perturbation,
        make_task_uid,
        merge_unprobed_rescue_profile,
        parse_and_deduplicate_genes,
        top_genes_sentence,
        validate_checkpoint_record,
    )

    t_start = time.time()
    eval_sorted = sorted({g.strip().upper() for g in eval_genes})
    dev_set = {g.strip().upper() for g in dev_genes}
    hist_set = {g.strip().upper() for g in (excluded_historical_genes or [])}
    if not set(eval_sorted).isdisjoint(dev_set):
        raise RuntimeError("BLINDING VIOLATION: dev gene present in Phase 3 eval_genes!")
    if not set(eval_sorted).isdisjoint(hist_set):
        raise RuntimeError("BLINDING VIOLATION: historically exposed gene present in Phase 3 eval_genes!")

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

    profile_lookup: dict[str, dict[str, float] | None] = {
        "raw_flex": None,
        "flex_rescue_10x3p": rescue_ref["profile_10x3p_scaled"],
        "flex_rescue_parse_cd4": rescue_ref["profile_parse_cd4_scaled"],
    }
    arm_gene_lists: dict[str, list[str]] = {}
    arm_shift_vecs: dict[str, np.ndarray] = {}
    for arm_name in arms:
        if arm_name not in profile_lookup:
            raise ValueError(f"Unsupported arm: {arm_name!r}")
        prof = profile_lookup[arm_name]
        g_list = list(gw_genes) if prof is None else merge_unprobed_rescue_profile(ntc_log1p[0], gw_genes, prof)[1]
        arm_gene_lists[arm_name] = g_list
        arm_shift_vecs[arm_name] = np.array([jurkat_prior_map.get(g, 0.0) for g in g_list], dtype=np.float32)

    # Strictly donor-balanced high-cell NTC baselines per state (e.g. n_ntc_per_state=8 -> exact 2 per donor!)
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
            added_any = False
            for d in donors:
                if cursor[d] < len(by_d[d]):
                    chosen_st.append(by_d[d][cursor[d]])
                    cursor[d] += 1
                    added_any = True
                    if len(chosen_st) == n_ntc_per_state:
                        break
            if not added_any:
                break
        if len(chosen_st) != n_ntc_per_state:
            raise RuntimeError(
                f"Insufficient NTC guides in state {st}: requested {n_ntc_per_state}, found {len(chosen_st)}."
            )
        chosen_ntcs_by_state[st] = chosen_st

    tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
    bos_id = tokenizer.bos_token_id
    eos_id = tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    stop_token_ids = [int(x) for x in (eos_id, eot_id) if x is not None and int(x) >= 0]

    gw_gene_set = {g.upper() for g in gw_genes}
    # Precompute each (arm, state, ntc_rank) control vector + top-1000 diagnostic sets ONCE (huge prep speedup!)
    # Order tasks by (arm, target_gene, culture_condition, ntc_rank) to maximize vLLM KV prefix caching on Gene knockdown block.
    arm_ntc_cache: dict[tuple[str, str, int], dict[str, Any]] = {}
    for arm_name in arms:
        prof = profile_lookup[arm_name]
        g_list = arm_gene_lists[arm_name]
        shift_vec = arm_shift_vecs[arm_name]
        for st in states:
            for ntc_rank, ntc_row in enumerate(chosen_ntcs_by_state[st]):
                raw_ctrl = ntc_log1p[int(ntc_row["ntc_idx"])]
                ctrl_vec = (
                    raw_ctrl if prof is None else merge_unprobed_rescue_profile(raw_ctrl, gw_genes, prof)[0]
                )
                src_sentence = top_genes_sentence(ctrl_vec, g_list, top_k=1000)
                mg_sentence = top_genes_sentence(
                    np.maximum(0.0, ctrl_vec.astype(np.float64) + shift_vec.astype(np.float64)),
                    g_list,
                    top_k=1000,
                )
                src_top1000 = src_sentence.split()
                mg_top1000 = mg_sentence.split()
                arm_ntc_cache[(arm_name, st, ntc_rank)] = {
                    "ctrl_vec": ctrl_vec,
                    "src_sentence": src_sentence,
                    "mg_sentence": mg_sentence,
                    "src_top1000_set": frozenset(src_top1000),
                    "n_unprobed_in_source_top1000": sum(1 for x in src_top1000 if x not in gw_gene_set),
                    "n_unprobed_in_mg_top1000": sum(1 for x in mg_top1000 if x not in gw_gene_set),
                }

    pert_blocks = {g: format_knockdown_perturbation(g, kg_sentences) for g in eval_sorted}
    wrapped_prompts: list[str] = []
    task_meta: list[dict[str, Any]] = []
    verified_exact_prompt = False
    for arm_name in arms:
        g_list = arm_gene_lists[arm_name]
        shift_vec = arm_shift_vecs[arm_name]
        for g in eval_sorted:
            pert_block = pert_blocks[g]
            for st in states:
                for ntc_rank, ntc_row in enumerate(chosen_ntcs_by_state[st]):
                    cached = arm_ntc_cache[(arm_name, st, ntc_rank)]
                    wrapped = (
                        f"<bos><|turn>user\n"
                        f"{PREAMBLE_JURKAT_GLOBAL}\n\n"
                        f"{pert_block}\n\n"
                        f"Source: {cached['src_sentence']}\n\n"
                        f"Mean Global prediction: {cached['mg_sentence']}\n"
                        f"Target: <turn|>\n<|turn>model\n"
                    )
                    if not verified_exact_prompt:
                        ref_wrapped = build_wrapped_knockdown_prompt(
                            g,
                            kg_sentences,
                            g_list,
                            cached["ctrl_vec"],
                            regime="jurkat_global",
                            mean_shift=shift_vec,
                            top_k=1000,
                        )
                        if wrapped != ref_wrapped:
                            raise RuntimeError("Cached prompt formatting diverged from build_wrapped_knockdown_prompt!")
                        verified_exact_prompt = True
                    wrapped_prompts.append(wrapped)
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
                    task_meta.append(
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
                            "target_in_source_top1000": g in cached["src_top1000_set"],
                            "n_unprobed_in_source_top1000": cached["n_unprobed_in_source_top1000"],
                            "n_unprobed_in_mg_top1000": cached["n_unprobed_in_mg_top1000"],
                        }
                    )

    all_token_ids = tokenizer(wrapped_prompts, add_special_tokens=False)["input_ids"]
    tasks: list[dict[str, Any]] = []
    for meta, token_ids in zip(task_meta, all_token_ids):
        if bos_id is not None:
            assert token_ids[0] == bos_id and token_ids[1] != bos_id
        if len(token_ids) + max_tokens > 16384:
            raise ValueError("Context overflow.")
        prompt_sha = compute_prompt_sha256(
            token_ids,
            meta["target_gene"],
            meta["culture_condition"],
            meta["donor_id"],
            meta["ntc_guide_id"],
            meta["seed"],
            f"{meta['arm']}:jurkat_global",
        )
        meta["prompt_len"] = len(token_ids)
        meta["prompt_sha256"] = prompt_sha
        meta["prompt_token_ids"] = token_ids
        tasks.append(meta)

    if len({t["seed"] for t in tasks}) != len(tasks):
        raise RuntimeError("Seed collision detected across Phase 3 tasks!")

    input_hashes = {
        "panel_sha256": panel_sha256,
        "ntc_npz_sha256": _sha256_file(ext_dir / "ntc_baselines_log1p.npz"),
        "rescue_ref_sha256": _sha256_file(ext_dir / "flex_rescue_unprobed_profiles.json"),
        "jurkat_prior_sha256": _sha256_file(raw_dir / "jurkat_mean_delta_global.json"),
        "kg_sentences_sha256": _sha256_file(model_dir / "kg_sentences.json"),
        "script_sha256": _sha256_file(Path(__file__)),
    }
    run_manifest = {
        "phase": "phase3_eval_locked_inference",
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

    ckpt_path = Path(f"/vol/audits/phase3_eval_{run_manifest_sha[:16]}_ckpt.jsonl")
    timing_path = Path(f"/vol/audits/phase3_eval_{run_manifest_sha[:16]}_chunks.jsonl")
    ckpt_path.parent.mkdir(parents=True, exist_ok=True)

    completed_by_uid: dict[str, dict[str, Any]] = {}
    if ckpt_path.exists():
        for line in ckpt_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                item = json.loads(line)
                uid = str(item["uid"])
                if uid in completed_by_uid:
                    raise RuntimeError(f"Duplicate uid in Phase 3 checkpoint: {uid}")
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
            raise RuntimeError("Foreign manifest in Phase 3 timing ledger!")
    prior_spent_usd = max(
        sum(float(c["est_all_resource_usd"]) for c in prior_chunks),
        float(prior_billed_usd),
    )
    pending = [t for t in tasks if make_task_uid(t) not in completed_by_uid]

    guard = BudgetGuard(
        hard_cap_usd=hard_cap_usd,
        prior_spent_usd=prior_spent_usd,
        usd_per_sec=L40S_ALL_RES_USD_PER_SEC,
        startup_reserve_sec=90.0,
        worst_case_sec_per_prompt=2.2,
    )
    # Wall-clock deadline strictly bounded by remaining allowance minus 180s shutdown/commit margin
    shutdown_margin_sec = 180.0
    max_wall_sec = min(
        14820.0,
        max(0.0, (hard_cap_usd - prior_spent_usd) / L40S_ALL_RES_USD_PER_SEC - shutdown_margin_sec),
    )
    if pending:
        prep_sec = time.time() - t_start
        guard.check_before_model_load(min(chunk_size, len(pending)), elapsed_prep_sec=prep_sec)
        if prep_sec + 90.0 + min(chunk_size, len(pending)) * 2.2 > max_wall_sec:
            raise RuntimeError(
                f"Wall-clock budget stop before load: prep={prep_sec:.1f}s leaves insufficient headroom "
                f"within max_wall_sec={max_wall_sec:.1f}s (prior_spent_usd=${prior_spent_usd:.4f}, cap=${hard_cap_usd:.2f})."
            )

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
        elapsed_now = time.time() - t_start
        guard.check_before_chunk(elapsed_now, len(chunk))
        if elapsed_now + len(chunk) * 2.2 > max_wall_sec:
            raise RuntimeError(
                f"Wall-clock budget stop before chunk: elapsed={elapsed_now:.1f}s + "
                f"reserve={len(chunk) * 2.2:.1f}s > max_wall_sec={max_wall_sec:.1f}s."
            )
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
                "target_in_source_top1000": bool(t["target_in_source_top1000"]),
                "n_unprobed_in_source_top1000": int(t["n_unprobed_in_source_top1000"]),
                "n_unprobed_in_mg_top1000": int(t["n_unprobed_in_mg_top1000"]),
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
            f"[phase3_eval] {len(completed_by_uid)}/{len(tasks)} done | "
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

    full_payload = {
        "phase": "Study 1 Phase 3 (Locked Blinded Held-Out Eval Predictions)",
        "blinding_status": "EVAL_OUTCOMES_UNOPENED_PREDICTIONS_LOCKED",
        "eval_genes_count": len(eval_sorted),
        "dev_genes_touched": [],
        "model_repo": CELLGEMMA_REPO_ID,
        "model_pinned_sha": CELLGEMMA_PINNED_SHA,
        "run_manifest_sha256": run_manifest_sha,
        "input_hashes": input_hashes,
        "arms": arms,
        "states": states,
        "n_ntc_per_state": n_ntc_per_state,
        "chosen_ntcs_by_state": {
            st: [
                {
                    "donor_id": str(r["donor_id"]),
                    "guide_id": str(r["guide_id"]),
                    "n_cells": int(r["n_cells"]),
                }
                for r in rows
            ]
            for st, rows in chosen_ntcs_by_state.items()
        },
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
    vol_full = Path(f"/vol/audits/phase3_eval_predictions_{run_manifest_sha[:16]}.json")
    vol_full.write_text(json.dumps(full_payload) + "\n", encoding="utf-8")
    study_vol.commit()

    pred_sha = _sha256_file(vol_full)
    lock_summary = {k: v for k, v in full_payload.items() if k != "generation_records"}
    lock_summary["predictions_file_on_volume"] = str(vol_full)
    lock_summary["predictions_sha256"] = pred_sha
    vol_lock = Path(f"/vol/audits/phase3_eval_lock_summary_{run_manifest_sha[:16]}.json")
    vol_lock.write_text(json.dumps(lock_summary, indent=2) + "\n", encoding="utf-8")
    study_vol.commit()
    return lock_summary


@app.local_entrypoint()
def main(
    confirm_phase3: bool = False,
    n_ntc_per_state: int = 8,
    hard_cap_usd: float = 11.5,
    prior_billed_usd: float = 0.0,
) -> None:
    """Dry-run by default; requires `--confirm-phase3` only AFTER Gate 1 approval & Dom go-ahead."""
    panel = json.loads(Path("results/study1_prereveal_panel_lock.json").read_text(encoding="utf-8"))
    core = {
        k: panel[k]
        for k in (
            "seed",
            "states_used_for_ntc_expression",
            "excluded_from_eval_genes",
            "eval_exclusion_replacements",
            "n_total",
            "n_dev",
            "n_eval",
            "records",
        )
    }
    recomputed_sha = hashlib.sha256(
        json.dumps(core, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    if recomputed_sha != panel["panel_sha256"]:
        raise RuntimeError(f"Panel SHA mismatch: {recomputed_sha} != {panel['panel_sha256']}")

    eval_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "eval")
    dev_genes = sorted(r["gene"] for r in panel["records"] if r["split"] == "dev")
    hist_genes = list(panel.get("excluded_from_eval_genes", []))
    assert set(eval_genes).isdisjoint(set(dev_genes) | set(hist_genes))

    n_prompts = len(eval_genes) * 3 * n_ntc_per_state * 2
    print(
        f"[phase3_eval] panel_sha256={panel['panel_sha256'][:16]}... (verified) | "
        f"eval_genes={len(eval_genes)} | M={n_ntc_per_state} | arms=2 | states=3 | "
        f"total_prompts={n_prompts} | hard_cap_usd=${hard_cap_usd:.2f} | max_timeout_usd=$10.94"
    )
    if not confirm_phase3:
        print("[phase3_eval] DRY RUN ONLY — pass --confirm-phase3 (or modal deploy + spawn) after Gate 1 approval.")
        return

    lock_summary = run_phase3_eval_gpu.remote(
        eval_genes=eval_genes,
        dev_genes=dev_genes,
        panel_sha256=panel["panel_sha256"],
        excluded_historical_genes=hist_genes,
        n_ntc_per_state=n_ntc_per_state,
        hard_cap_usd=hard_cap_usd,
        prior_billed_usd=prior_billed_usd,
    )
    out_audit = Path("results/phase3_eval_predictions_lock.json")
    out_audit.write_text(json.dumps(lock_summary, indent=2) + "\n", encoding="utf-8")
    print(f"[phase3_eval] LOCKED predictions_sha256={lock_summary['predictions_sha256']}")
