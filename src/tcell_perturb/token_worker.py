"""Single GPU invocation. No remote registration or heavy model imports at import time."""

from contextlib import contextmanager
import gzip
import json
import os
from pathlib import Path
import platform
import threading
import time

from .cellgemma_serving import (
    build_wrapped_knockdown_prompt, compute_prompt_sha256, compute_run_manifest_sha256,
    make_task_uid, merge_unprobed_rescue_profile,
)
from .token_budget import (
    BATCH, EXECUTION, LOAD, POLICY, SAVE, SHUTDOWN, STARTUP, check_budget, claim_worker,
)
from .token_study import LIMITS, SUPPLEMENTED, digest, prefixes, require

MODEL = Path("/model_vol/hf_model/cellgemma-e4b-6212145e")
EXTRACT = Path("/vol/extracted")


def prepare(tasks, hashes, tokenizer):
    import numpy as np

    matrix = EXTRACT / "ntc_baselines_log1p.npz"
    rescue = EXTRACT / "flex_rescue_unprobed_profiles.json"
    kg = MODEL / "kg_sentences.json"
    shift = Path("/vol/raw/jurkat_mean_delta_global.json")
    for name, path in (("ntc_npz", matrix), ("rescue_ref", rescue), ("jurkat_prior", shift),
                       ("kg_sentences", kg)):
        require(digest(path) == hashes[name + "_sha256"], f"Changed input {name}")
    knowledge = json.loads(kg.read_bytes())
    profile = json.loads(rescue.read_bytes())["profile_10x3p_scaled"]
    prior = {g.upper(): float(v) for g, v in json.loads(shift.read_bytes()).items()}
    genes = json.loads((EXTRACT / "genes_canonical.json").read_bytes())
    meta = json.loads((EXTRACT / "ntc_baselines_meta.json").read_bytes())
    index = {(r["culture_condition"], r["donor_id"], r["guide_id"]): int(r["ntc_idx"])
             for r in meta}
    require(len(meta) == len(index), "Ambiguous control identity")
    with np.load(matrix) as archive:
        matrix_values = archive["ntc_log1p"]
    prompts = []
    for task in tasks:
        state, donor, guide = task["culture_condition"], task["donor_id"], task["ntc_guide_id"]
        vector, symbols = matrix_values[index[state, donor, guide]], genes
        if task["arm"] == SUPPLEMENTED:
            vector, symbols = merge_unprobed_rescue_profile(vector, genes, profile)
        global_shift = np.array([prior.get(g, 0.) for g in symbols], dtype=np.float32)
        text = build_wrapped_knockdown_prompt(task["target_gene"], knowledge, symbols, vector,
                                               regime="jurkat_global", mean_shift=global_shift, top_k=1000)
        ids = tokenizer(text, add_special_tokens=False)["input_ids"]
        require(len(ids) == task["prompt_tokens"] and len(ids) + LIMITS[-1] <= 16384 and
                ids[0] == tokenizer.bos_token_id != ids[1], "Invalid input length or wrapper")
        prompt_hash = compute_prompt_sha256(ids, task["target_gene"], state, donor, guide,
                                            task["seed"], task["arm"] + ":jurkat_global")
        require(prompt_hash == task["prompt_sha256"], "Changed tokenized prompt")
        prompts.append(ids)
    return prompts, frozenset(knowledge)


def run_worker(manifest, ledger, store):
    start = time.time()
    claim_worker(store, ledger, start)
    absolute_end = min(ledger["deadline"] - SHUTDOWN, start + EXECUTION)

    @contextmanager
    def stage(name, duration, reserve=0):
        now = time.time()
        check_budget(ledger, now, duration + reserve)
        require(now + duration + reserve <= absolute_end, "Insufficient execution time")
        # A blocked CUDA call cannot rely on cooperative polling. The launcher also
        # supervises this deadline, independently of this interpreter and its GIL.
        timer = threading.Timer(duration, os._exit, (124,))
        timer.daemon = True
        timer.start()
        try:
            store["progress"] = dict(stage=name, at=now, run_id=ledger["run_id"])
            yield
            require(time.time() <= now + duration, "Stage timeout")
        finally:
            timer.cancel()

    with stage("prepare", STARTUP, LOAD + BATCH + SAVE):
        require(compute_run_manifest_sha256(manifest) == ledger["manifest_sha"] and
                manifest["policy"] == POLICY, "Follow-up manifest changed")
        os.environ.update(OMP_NUM_THREADS="1", VLLM_USE_FLASHINFER_SAMPLER="0",
                          HF_HUB_OFFLINE="1", VLLM_NO_USAGE_STATS="1")
        import modal
        import numpy
        import torch
        import transformers
        import vllm
        from vllm.inputs import TokensPrompt

        old = manifest["phase3"]
        versions = {m.__name__: str(m.__version__) for m in (vllm, transformers, torch)}
        runtime = dict(versions, python=platform.python_version(), cuda=torch.version.cuda,
                       numpy=numpy.__version__, modal=modal.__version__,
                       device=torch.cuda.get_device_name(0))
        store["runtime"] = runtime
        require("L40S" in runtime["device"], "Unexpected GPU")
        require(compute_run_manifest_sha256(dict(old, packages=versions)) ==
                manifest["phase3_sha256"], "Phase 3 runtime mismatch")
        tokenizer = transformers.AutoTokenizer.from_pretrained(str(MODEL), local_files_only=True)
        stops = [tokenizer.eos_token_id, tokenizer.convert_tokens_to_ids("<turn|>")]
        require(stops == old["sampling"]["stop_token_ids"], "Tokenizer stop set changed")
        tasks = manifest["tasks"]
        prompts, vocabulary = prepare(tasks, old["input_hashes"], tokenizer)
        require(len(prompts) == len(tasks) == 480, "Incomplete prompts")
        store["validated_prompts"] = len(prompts)

    with stage("load", LOAD, BATCH + SAVE):
        model = vllm.LLM(model=str(MODEL), dtype="bfloat16", max_model_len=16384,
                         gpu_memory_utilization=.90, enable_prefix_caching=True,
                         enforce_eager=True, max_num_seqs=128)

    for batch in range(4):
        offset = batch * 120
        chunk = tasks[offset:offset + 120]
        with stage("generate", BATCH, SAVE):
            params = [vllm.SamplingParams(temperature=.7, top_p=1., top_k=-1, max_tokens=8192,
                      stop=["<turn|>", "<eos>"], stop_token_ids=stops, seed=t["seed"],
                      skip_special_tokens=True) for t in chunk]
            inputs = [TokensPrompt(prompt_token_ids=ids) for ids in prompts[offset:offset + 120]]
            before = time.monotonic()
            outputs = model.generate(inputs, params, use_tqdm=False)
            seconds = time.monotonic() - before
        with stage("save", SAVE):
            rows = []
            for t, inp, out in zip(chunk, inputs, outputs, strict=True):
                require(list(out.prompt_token_ids) == inp["prompt_token_ids"] and
                        len(out.outputs) == 1 and out.finished, "Mismatched completion")
                comp = out.outputs[0]
                ids = list(comp.token_ids)
                parsed = prefixes(ids, comp.finish_reason, tokenizer, vocabulary)
                rec = dict(t, token_ids=ids, finish_reason=comp.finish_reason, prefixes=parsed)
                rows.append(dict(uid=make_task_uid(t), prompt_sha256=t["prompt_sha256"],
                                 run_manifest_sha256=ledger["manifest_sha"], gen_record=rec))
            blob = gzip.compress(json.dumps(dict(records=rows, runtime=runtime,
                                generation_seconds=seconds), allow_nan=False).encode(), compresslevel=2)
            require(len(blob) < 32 * 1024**2 and store.put(f"batch{batch}", blob, skip_if_exists=True),
                    "Checkpoint overflow or duplicate")
    store["progress"] = dict(stage="done", at=time.time(), run_id=ledger["run_id"])
    return 480
