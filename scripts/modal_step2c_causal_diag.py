"""Study 1 Phase 2C ($0.08 causal diagnostic, strictly dev genes + MYC):
Disentangles 4 hypotheses for the bimodal short unipolar outputs seen in Phase 2:
  - Arm A (`k562_3prime_hf`): Exact Google HF README K562 control cell + HF README PREAMBLE + k562 global prior
  - Arm B (`jurkat_3prime_hf`): Real GSE264667 Jurkat 3' scRNA-seq NTC cell + HF README PREAMBLE + jurkat global prior
  - Arm C (`parse_cd4_3prime_hf`): Real Parse 3' primary CD4+ Memory PBS micro-PB (has RPL/RPS/MALAT1) + HF README PREAMBLE + jurkat global prior
  - Arm D (`parse_cd4_3prime_uncond`): Same Parse 3' primary CD4+ Memory PBS micro-PB + unconditioned (Delta=0)
  - Arm E (`gwcd4i_flex_hf`): GWCD4i 10x Flex Rest & Stim8hr NTC (0 RPL/RPS probes) + HF README PREAMBLE + jurkat global prior

Touches ZERO eval genes (strictly MYC + 4 active dev genes: ZC3H12A, SMAD4, STAT1, MAPK1).
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import time
from typing import Any

import modal

MODAL_ENV = "research"
MODEL_VOLUME_NAME = "bio-counterexamples-round2"
STUDY_VOLUME_NAME = "cellgemma-tcell-study1"
MODEL_CACHE_DIR = "/model_vol/hf_model/cellgemma-e4b-6212145e"
CELLGEMMA_PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"

HF_README_PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

L40S_ALL_RES_USD_PER_SEC = (1.99 + 8.0 * 0.0473 + 32.0 * 0.008) / 3600.0

app = modal.App("cellgemma-study1-phase2c-causal-diag")
model_vol = modal.Volume.from_name(MODEL_VOLUME_NAME, environment_name=MODAL_ENV)
study_vol = modal.Volume.from_name(STUDY_VOLUME_NAME, environment_name=MODAL_ENV)

gpu_image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install(
        "vllm>=0.22.0",
        "transformers>=5.5.0",
        "h5py>=3.11.0",
        "numpy>=1.26.0",
        "scipy>=1.13.0",
        "huggingface_hub>=0.25.0",
    )
    .add_local_python_source("tcell_perturb")
)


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
    image=gpu_image,
    volumes={"/model_vol": model_vol.read_only(), "/vol": study_vol},
    gpu="L40S",
    cpu=8.0,
    memory=32768,
    timeout=1800,
    retries=0,
)
def run_causal_diag() -> dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["VLLM_USE_FLASHINFER_SAMPLER"] = "0"

    import h5py
    from huggingface_hub import hf_hub_download
    import numpy as np
    from transformers import AutoTokenizer
    from vllm import LLM, SamplingParams
    from vllm.inputs import TokensPrompt

    from tcell_perturb.cellgemma_serving import (
        PREAMBLE_UNCONDITIONED,
        format_knockdown_perturbation,
        parse_and_deduplicate_genes,
        top_genes_sentence,
    )

    t0 = time.time()
    model_dir = Path(MODEL_CACHE_DIR)
    ext_dir = Path("/vol/extracted")
    raw_dir = Path("/vol/raw")

    kg_sentences: dict[str, str] = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))
    valid_kg_genes = frozenset(kg_sentences.keys())

    # 1. Arm A baseline: exact HF controls_sample.json["k562"] + decoders/k562/mean_delta_global.json
    controls_sample = json.loads((model_dir / "controls_sample.json").read_text(encoding="utf-8"))
    k562_ctrl = controls_sample["k562"]
    k562_genes = [g.upper() for g in k562_ctrl["genes"]]
    k562_expr = np.array(k562_ctrl["cells"][0]["expression"], dtype=np.float32)
    k562_prior_p = hf_hub_download(
        "google/cellgemma-e4b", "decoders/k562/mean_delta_global.json", revision=CELLGEMMA_PINNED_SHA
    )
    k562_prior = {k.upper(): float(v) for k, v in json.loads(Path(k562_prior_p).read_text()).items()}
    k562_base = np.maximum(0.0, k562_expr + np.array([k562_prior.get(g, 0.0) for g in k562_genes], dtype=np.float32))
    k562_src = top_genes_sentence(k562_expr, k562_genes, top_k=1000)
    k562_mg = top_genes_sentence(k562_base, k562_genes, top_k=1000)

    # 2. Jurkat global prior
    jurkat_prior = {
        k.upper(): float(v)
        for k, v in json.loads((raw_dir / "jurkat_mean_delta_global.json").read_text()).items()
    }

    # 3. Arm B baseline: real GSE264667 Jurkat 3' scRNA-seq NTC 3-cell micro-PB!
    with h5py.File(raw_dir / "GSE264667_jurkat_raw_singlecell_01.h5ad", "r") as jf:
        j_pert = [s.strip().upper() for s in _read_obs(jf["obs"], "gene")]
        j_var = [s.strip().upper() for s in _read_obs(jf["var"], "gene_name")]
        ntc_rows = [i for i, g in enumerate(j_pert) if g in ("NON-TARGETING", "NTC")][:3]
        x_j = jf["X"]
        vec = np.zeros(len(j_var), dtype=np.float64)
        if isinstance(x_j, h5py.Group) and "indptr" in x_j:
            indptr = x_j["indptr"][:]
            data_ds = x_j["data"]
            idx_ds = x_j["indices"]
            for r in ntc_rows:
                s, e = int(indptr[r]), int(indptr[r + 1])
                vec[idx_ds[s:e]] += data_ds[s:e]
        else:
            for r in ntc_rows:
                vec += np.asarray(x_j[r], dtype=np.float64)
        keep = [j for j, g in enumerate(j_var) if g in valid_kg_genes]
        j_genes = [j_var[j] for j in keep]
        j_sub = vec[keep]
        j_expr = np.log1p(j_sub * (12142.0 / max(float(j_sub.sum()), 1.0))).astype(np.float32)
        j_base = np.maximum(0.0, j_expr + np.array([jurkat_prior.get(g, 0.0) for g in j_genes], dtype=np.float32))
        jurkat_src = top_genes_sentence(j_expr, j_genes, top_k=1000)
        jurkat_mg = top_genes_sentence(j_base, j_genes, top_k=1000)

    # 4. Arm C & D baseline: real Parse 3' primary human CD4 Memory PBS 3-cell micro-PB (from dev Donor2)!
    parse_genes = json.loads(Path("/model_vol/extracted/genes_18330.json").read_text())
    parse_npz = np.load("/model_vol/extracted/dev_pbs_micro_pseudobulks_k3.npz")
    p_expr_52k = parse_npz["Donor2__CD4_Memory"][0].astype(np.float64)
    parse_npz.close()
    # Rescale from 52,998 to 12,142 cleanly via expm1 -> renorm -> log1p so jurkat_prior is on exact scale!
    p_lin = np.expm1(p_expr_52k)
    p_expr = np.log1p(p_lin * (12142.0 / max(float(p_lin.sum()), 1.0))).astype(np.float32)
    p_base = np.maximum(0.0, p_expr + np.array([jurkat_prior.get(g, 0.0) for g in parse_genes], dtype=np.float32))
    parse_src = top_genes_sentence(p_expr, parse_genes, top_k=1000)
    parse_mg = top_genes_sentence(p_base, parse_genes, top_k=1000)

    # 5. Arm E baseline: GWCD4i 10x Flex Rest & Stim8hr NTC (0 RPL/RPS probes)
    g_genes = json.loads((ext_dir / "genes_canonical.json").read_text())
    ntc_meta = json.loads((ext_dir / "ntc_baselines_meta.json").read_text())
    ntc_npz = np.load(str(ext_dir / "ntc_baselines_log1p.npz"))
    ntc_mat = ntc_npz["ntc_log1p"]
    ntc_npz.close()
    flex_rest_row = next(r for r in ntc_meta if r["culture_condition"] == "Rest" and r["n_cells"] >= 100)
    flex_stim_row = next(r for r in ntc_meta if r["culture_condition"] == "Stim8hr" and r["n_cells"] >= 100)
    fr_expr = ntc_mat[flex_rest_row["ntc_idx"]]
    fs_expr = ntc_mat[flex_stim_row["ntc_idx"]]
    g_shift = np.array([jurkat_prior.get(g, 0.0) for g in g_genes], dtype=np.float32)
    flex_rest_src = top_genes_sentence(fr_expr, g_genes, top_k=1000)
    flex_rest_mg = top_genes_sentence(np.maximum(0.0, fr_expr + g_shift), g_genes, top_k=1000)
    flex_stim_src = top_genes_sentence(fs_expr, g_genes, top_k=1000)
    flex_stim_mg = top_genes_sentence(np.maximum(0.0, fs_expr + g_shift), g_genes, top_k=1000)

    # Build 60 diagnostic prompts: 5 genes x 6 arms x 2 repeats
    test_genes = ["MYC", "ZC3H12A", "SMAD4", "STAT1", "MAPK1"]
    arm_specs = [
        ("A_k562_3prime_hf", HF_README_PREAMBLE, k562_src, k562_mg),
        ("B_jurkat_3prime_hf", HF_README_PREAMBLE, jurkat_src, jurkat_mg),
        ("C_parse_cd4_3prime_hf", HF_README_PREAMBLE, parse_src, parse_mg),
        ("D_parse_cd4_3prime_uncond", PREAMBLE_UNCONDITIONED, parse_src, None),
        ("E_gwcd4i_flex_rest_hf", HF_README_PREAMBLE, flex_rest_src, flex_rest_mg),
        ("F_gwcd4i_flex_stim8_hf", HF_README_PREAMBLE, flex_stim_src, flex_stim_mg),
    ]

    tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
    bos_id = tokenizer.bos_token_id
    eos_id = tokenizer.eos_token_id
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    stop_ids = [int(x) for x in (eos_id, eot_id) if x is not None and int(x) >= 0]

    tasks = []
    for arm_name, preamble, src, mg in arm_specs:
        for g in test_genes:
            pert = format_knockdown_perturbation(g, kg_sentences)
            if mg is not None:
                user = f"{preamble}\n\n{pert}\n\nSource: {src}\n\nMean Global prediction: {mg}\nTarget: "
            else:
                user = f"{preamble}\n\n{pert}\n\nSource: {src}\nTarget: "
            wrapped = f"<bos><|turn>user\n{user}<turn|>\n<|turn>model\n"
            tids = tokenizer(wrapped, add_special_tokens=False)["input_ids"]
            assert tids[0] == bos_id and tids[1] != bos_id
            for rep in (0, 1):
                tasks.append(
                    {
                        "arm": arm_name,
                        "gene": g,
                        "rep": rep,
                        "seed": 99000 + len(tasks),
                        "token_ids": tids,
                    }
                )

    llm = LLM(
        model=str(model_dir),
        dtype="bfloat16",
        max_model_len=16384,
        gpu_memory_utilization=0.90,
        enable_prefix_caching=True,
        enforce_eager=True,
        max_num_seqs=128,
    )
    prompts = [TokensPrompt(prompt_token_ids=t["token_ids"]) for t in tasks]
    params = [
        SamplingParams(
            temperature=0.7,
            top_p=1.0,
            top_k=-1,
            max_tokens=2048,
            stop=["<turn|>", "<eos>"],
            stop_token_ids=stop_ids,
            seed=t["seed"],
            skip_special_tokens=True,
        )
        for t in tasks
    ]
    outs = llm.generate(prompts, params, use_tqdm=False)

    records = []
    for t, out in zip(tasks, outs):
        comp = out.outputs[0]
        parsed = parse_and_deduplicate_genes(comp.text.strip(), valid_kg_genes, conflict_policy="first_wins")
        g = t["gene"]
        records.append(
            {
                "arm": t["arm"],
                "gene": g,
                "rep": t["rep"],
                "output_tokens": len(comp.token_ids),
                "finish_reason": str(comp.finish_reason),
                "n_up": len(parsed.up_genes),
                "n_down": len(parsed.down_genes),
                "dup_same": parsed.duplicate_same_sign_count,
                "has_minus_target": g in parsed.down_genes,
                "minus_target_rank": parsed.down_genes.index(g) if g in parsed.down_genes else None,
                "up_genes": list(parsed.up_genes),
                "down_genes": list(parsed.down_genes),
                "raw_head": comp.text.strip()[:160],
            }
        )

    elapsed = time.time() - t0
    return {
        "n_prompts": len(records),
        "elapsed_seconds": round(elapsed, 2),
        "est_all_res_usd": round(elapsed * L40S_ALL_RES_USD_PER_SEC, 4),
        "source_top15_preview": {
            "k562": k562_src.split()[:15],
            "jurkat": jurkat_src.split()[:15],
            "parse_cd4": parse_src.split()[:15],
            "gwcd4i_rest": flex_rest_src.split()[:15],
        },
        "records": records,
    }


@app.local_entrypoint()
def main() -> None:
    res = run_causal_diag.remote()
    out = Path("data/processed/phase2c_causal_diag.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"=== PHASE 2C CAUSAL DIAGNOSTIC COMPLETE ({res['elapsed_seconds']}s, ${res['est_all_res_usd']:.4f}) ===")
    for k, v in res["source_top15_preview"].items():
        print(f"  {k:12s} top15: {' '.join(v)}")
    print("\nSummary by arm:")
    for arm in sorted({r["arm"] for r in res["records"]}):
        sub = [r for r in res["records"] if r["arm"] == arm]
        print(
            f"  {arm:26s} | mean_tok={sum(r['output_tokens'] for r in sub)/len(sub):6.1f} | "
            f"mean_up={sum(r['n_up'] for r in sub)/len(sub):5.1f} | mean_dn={sum(r['n_down'] for r in sub)/len(sub):5.1f} | "
            f"-TARGET={sum(r['has_minus_target'] for r in sub)}/{len(sub)}"
        )
        for r in sub:
            if r["rep"] == 0:
                print(
                    f"     {r['gene']:8s}: tok={r['output_tokens']:4d} up={r['n_up']:3d} dn={r['n_down']:3d} "
                    f"-TGT={r['minus_target_rank']} | head={r['raw_head'][:90]}"
                )
