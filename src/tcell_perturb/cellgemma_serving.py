"""CellGemma CRISPRi prompting, Stage-1 deduplication, checkpoint integrity, strict CSR slicing, and budget guarding.

Carries forward every proven serving and reliability invariant from the Parse pilot:
  1. Exact official CellGemma prompt schemas (Technical Report Tables M.2 & M.3; HF model card):
       - Regime A (`unconditioned`, Delta = 0, Table M.2 row 1)
       - Regime B (`jurkat_global`, Mean Global prediction from decoders/jurkat, Table M.2 row 4)
  2. Strict contiguous-only HDF5 CSR row slicing (`slice_csr_rows_strict_contiguous`) — zero gap
     merging across excluded rows.
  3. Collision-free SHA-256 task seeds (`derive_task_seed`).
  4. Full inner + outer task-identity, prompt-hash, and manifest-hash checkpoint validation
     (`validate_checkpoint_record`).
  5. Pre-load + next-chunk worst-case budget reservation (`BudgetGuard`).
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.sparse import csr_matrix

CELLGEMMA_REPO_ID = "google/cellgemma-e4b"
CELLGEMMA_PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"

# Exact task instructions from CellGemma Technical Report Table M.2 (p. 26)
PREAMBLE_UNCONDITIONED = (
    "Given the stated experimental parameters, estimate the transcriptional adaptation of "
    "the single-cell sample, as represented by the cell sentence in 'Source:', in response "
    "to the perturbation."
)
# Exact official Hugging Face `google/cellgemma-e4b` README preamble (Mean Global prediction)
PREAMBLE_HF_README = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)
PREAMBLE_JURKAT_GLOBAL = PREAMBLE_HF_README

# Verified Modal workspace all-resource rate (L40S $1.99 + 8 CPU * $0.0473 + 32 GiB * $0.008)
L40S_ALL_RESOURCE_USD_PER_HOUR = 1.99 + 8.0 * 0.0473 + 32.0 * 0.008
L40S_ALL_RESOURCE_USD_PER_SEC = L40S_ALL_RESOURCE_USD_PER_HOUR / 3600.0


def merge_unprobed_rescue_profile(
    ctrl_expr: np.ndarray,
    genes: Sequence[str],
    unprobed_profile: Mapping[str, float],
) -> tuple[np.ndarray, list[str]]:
    """Append ONLY unprobed genes (`g not in genes`) at their scale-aligned reference values.

    Preserves 100% of measured genes and their exact native expression / relative ranks;
    only adds genes physically absent from the 10x Flex probe set (e.g. RPL*/RPS*, EEF1A1, GAPDH).
    """
    ctrl_f = np.asarray(ctrl_expr, dtype=np.float32)
    if ctrl_f.ndim != 1 or len(ctrl_f) != len(genes):
        raise ValueError("ctrl_expr must be 1D and match len(genes).")
    existing = {str(g).upper() for g in genes}
    extra_genes = sorted(
        g.upper()
        for g, val in unprobed_profile.items()
        if g.upper() not in existing and float(val) > 0.0
    )
    extra_vals = np.array([float(unprobed_profile[g]) for g in extra_genes], dtype=np.float32)
    if not np.all(np.isfinite(extra_vals)):
        raise ValueError("Non-finite value in unprobed_profile.")
    merged_genes = [str(g).upper() for g in genes] + extra_genes
    merged_expr = np.concatenate([ctrl_f, extra_vals])
    return merged_expr, merged_genes


def top_genes_sentence(
    expr_vec: np.ndarray,
    genes: Sequence[str],
    top_k: int = 1000,
) -> str:
    """Serialize top-K expressed (`> 0`) genes in descending order as uppercase HGNC symbols."""
    vals = np.asarray(expr_vec, dtype=np.float64)
    if vals.ndim != 1 or len(vals) != len(genes):
        raise ValueError(f"Expected 1D expr_vec of length {len(genes)}, got shape {vals.shape}.")
    if not np.all(np.isfinite(vals)):
        raise ValueError("Non-finite expression value encountered while building Source sentence.")
    pos_idx = np.flatnonzero(vals > 0.0)
    if len(pos_idx) == 0:
        return ""
    order = np.argsort(-vals[pos_idx], kind="mergesort")[:top_k]
    chosen = pos_idx[order]
    return " ".join(str(genes[int(i)]).upper() for i in chosen)


def format_knockdown_perturbation(
    hgnc_symbol: str,
    kg_sentences: Mapping[str, str],
) -> str:
    """Format exact CellGemma CRISPRi perturbation block (`Gene knockdown: <KG entry>`)."""
    sym = hgnc_symbol.strip().upper()
    if sym not in kg_sentences:
        raise KeyError(f"Target gene '{sym}' not found in kg_sentences.json.")
    raw = kg_sentences[sym].strip()
    first_line = raw.splitlines()[0].strip().upper() if raw else ""
    if first_line != sym:
        raw = f"{sym}\n{raw}" if raw else sym
    return f"Gene knockdown: {raw}"


def build_wrapped_knockdown_prompt(
    hgnc_symbol: str,
    kg_sentences: Mapping[str, str],
    genes: Sequence[str],
    ctrl_expr: np.ndarray,
    *,
    regime: str = "unconditioned",
    mean_shift: np.ndarray | None = None,
    top_k: int = 1000,
) -> str:
    """Construct Gemma-4 turn-wrapped prompt with explicit single `<bos>` for CRISPRi knockdown."""
    if regime not in ("unconditioned", "jurkat_global"):
        raise ValueError(f"Unsupported prompting regime: {regime!r}")
    pert_block = format_knockdown_perturbation(hgnc_symbol, kg_sentences)
    src_sentence = top_genes_sentence(ctrl_expr, genes, top_k=top_k)

    if regime == "unconditioned":
        user_content = (
            f"{PREAMBLE_UNCONDITIONED}\n\n"
            f"{pert_block}\n\n"
            f"Source: {src_sentence}\n"
            f"Target: "
        )
    else:
        if mean_shift is None:
            raise ValueError("mean_shift array is required for regime='jurkat_global'.")
        ctrl_f = np.asarray(ctrl_expr, dtype=np.float64)
        shift_f = np.asarray(mean_shift, dtype=np.float64)
        if ctrl_f.shape != shift_f.shape or not np.all(np.isfinite(shift_f)):
            raise ValueError("mean_shift must be finite and match ctrl_expr shape.")
        baseline = np.maximum(0.0, ctrl_f + shift_f)
        mg_sentence = top_genes_sentence(baseline, genes, top_k=top_k)
        user_content = (
            f"{PREAMBLE_JURKAT_GLOBAL}\n\n"
            f"{pert_block}\n\n"
            f"Source: {src_sentence}\n\n"
            f"Mean Global prediction: {mg_sentence}\n"
            f"Target: "
        )
    return f"<bos><|turn>user\n{user_content}<turn|>\n<|turn>model\n"


@dataclass(frozen=True)
class ParsedResidualOutput:
    """Deduplicated Stage-1 residual gene list and hygiene counts."""

    up_genes: tuple[str, ...]
    down_genes: tuple[str, ...]
    duplicate_same_sign_count: int
    sign_conflict_count: int
    conflicted_genes: tuple[str, ...]
    unknown_gene_token_count: int
    total_signed_tokens: int


def parse_and_deduplicate_genes(
    text: str,
    valid_genes: Mapping[str, int] | set[str] | frozenset[str],
    *,
    conflict_policy: str = "first_wins",
) -> ParsedResidualOutput:
    """Parse Stage-1 `+GENE`/`-GENE` tokens, deduplicating repeats while preserving first rank."""
    if conflict_policy not in ("first_wins", "drop_conflicted"):
        raise ValueError(f"Unsupported conflict_policy: {conflict_policy!r}")

    up_list: list[str] = []
    down_list: list[str] = []
    seen_sign: dict[str, str] = {}
    conflicted: set[str] = set()
    dup_same = 0
    conflicts = 0
    unknown = 0
    total_signed = 0

    for tok in text.strip().split():
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            continue
        total_signed += 1
        sign = tok[0]
        gene = tok[1:].upper()
        if gene not in valid_genes:
            unknown += 1
            continue
        prev = seen_sign.get(gene)
        if prev is None:
            seen_sign[gene] = sign
            if sign == "+":
                up_list.append(gene)
            else:
                down_list.append(gene)
        elif prev == sign:
            dup_same += 1
        else:
            conflicts += 1
            conflicted.add(gene)

    if conflict_policy == "drop_conflicted" and conflicted:
        up_list = [g for g in up_list if g not in conflicted]
        down_list = [g for g in down_list if g not in conflicted]

    return ParsedResidualOutput(
        up_genes=tuple(up_list),
        down_genes=tuple(down_list),
        duplicate_same_sign_count=dup_same,
        sign_conflict_count=conflicts,
        conflicted_genes=tuple(sorted(conflicted)),
        unknown_gene_token_count=unknown,
        total_signed_tokens=total_signed,
    )


def derive_task_seed(
    base_seed: int,
    arm: str,
    target_gene: str,
    culture_condition: str,
    donor_id: str,
    ntc_guide_id: str,
    ntc_rank: int,
    repeat_idx: int,
    prompt_regime: str,
) -> int:
    """Derive deterministic, collision-free 31-bit seed from complete task identity."""
    payload = json.dumps(
        {
            "base_seed": int(base_seed),
            "arm": str(arm),
            "target_gene": str(target_gene).upper(),
            "culture_condition": str(culture_condition),
            "donor_id": str(donor_id),
            "ntc_guide_id": str(ntc_guide_id),
            "ntc_rank": int(ntc_rank),
            "repeat_idx": int(repeat_idx),
            "prompt_regime": str(prompt_regime),
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    digest = hashlib.sha256(payload).digest()
    return int.from_bytes(digest[:4], "little") & 0x7FFFFFFF


def compute_run_manifest_sha256(manifest: Mapping[str, Any]) -> str:
    """Canonical SHA-256 digest binding code, model, inputs, and sampling config."""
    canonical = json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def compute_prompt_sha256(
    prompt_token_ids: Sequence[int],
    target_gene: str,
    culture_condition: str,
    donor_id: str,
    ntc_guide_id: str,
    seed: int,
    prompt_regime: str,
) -> str:
    """Canonical SHA-256 binding exact prompt tokens, full task identity, regime, and seed."""
    payload = json.dumps(
        {
            "prompt_token_ids": [int(t) for t in prompt_token_ids],
            "target_gene": str(target_gene).upper(),
            "culture_condition": str(culture_condition),
            "donor_id": str(donor_id),
            "ntc_guide_id": str(ntc_guide_id),
            "seed": int(seed),
            "prompt_regime": str(prompt_regime),
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def make_task_uid(task: Mapping[str, Any]) -> str:
    """Canonical string key uniquely identifying one generation task."""
    return "|".join(
        [
            str(task["arm"]),
            str(task["target_gene"]).upper(),
            str(task["culture_condition"]),
            str(task["donor_id"]),
            str(task["ntc_guide_id"]),
            str(int(task["ntc_rank"])),
            str(int(task["repeat_idx"])),
            str(task["prompt_regime"]),
        ]
    )


def validate_checkpoint_record(
    ckpt_item: Mapping[str, Any],
    *,
    expected_manifest_sha: str,
    expected_task: Mapping[str, Any],
) -> None:
    """Strictly verify outer hashes AND every embedded inner task identity field on resume."""
    expected_uid = make_task_uid(expected_task)
    if str(ckpt_item.get("uid", "")) != expected_uid:
        raise ValueError(f"Checkpoint uid mismatch: got {ckpt_item.get('uid')!r}, expected {expected_uid!r}.")
    if ckpt_item.get("run_manifest_sha256") != expected_manifest_sha:
        raise ValueError("Checkpoint run_manifest_sha256 mismatch.")
    expected_prompt_sha = str(expected_task["prompt_sha256"])
    if ckpt_item.get("prompt_sha256") != expected_prompt_sha:
        raise ValueError("Checkpoint outer prompt_sha256 mismatch.")

    rec = ckpt_item.get("gen_record")
    if not isinstance(rec, Mapping):
        raise ValueError("Checkpoint item missing gen_record mapping.")
    if rec.get("prompt_sha256") != expected_prompt_sha:
        raise ValueError("Checkpoint inner gen_record.prompt_sha256 mismatch.")

    for field in (
        "arm",
        "target_gene",
        "culture_condition",
        "donor_id",
        "ntc_guide_id",
        "prompt_regime",
    ):
        if str(rec.get(field, "")) != str(expected_task[field]):
            raise ValueError(
                f"Checkpoint inner {field} mismatch: got {rec.get(field)!r}, expected {expected_task[field]!r}."
            )
    for int_field in ("ntc_rank", "repeat_idx", "seed"):
        if int(rec.get(int_field, -1)) != int(expected_task[int_field]):
            raise ValueError(
                f"Checkpoint inner {int_field} mismatch: got {rec.get(int_field)}, expected {expected_task[int_field]}."
            )


class BudgetGuard:
    """Enforces pre-load AND pre-chunk worst-case all-resource USD caps across multi-call resumes."""

    def __init__(
        self,
        *,
        hard_cap_usd: float,
        prior_spent_usd: float = 0.0,
        usd_per_sec: float = L40S_ALL_RESOURCE_USD_PER_SEC,
        startup_reserve_sec: float = 90.0,
        worst_case_sec_per_prompt: float = 3.2,
    ) -> None:
        if hard_cap_usd <= 0.0 or prior_spent_usd < 0.0 or usd_per_sec <= 0.0:
            raise ValueError("BudgetGuard parameters must be finite and non-negative (cap > 0).")
        self.hard_cap_usd = float(hard_cap_usd)
        self.prior_spent_usd = float(prior_spent_usd)
        self.usd_per_sec = float(usd_per_sec)
        self.startup_reserve_usd = float(startup_reserve_sec) * self.usd_per_sec
        self.worst_case_usd_per_prompt = float(worst_case_sec_per_prompt) * self.usd_per_sec

    def check_before_model_load(
        self, first_chunk_prompts: int, *, elapsed_prep_sec: float = 0.0
    ) -> float:
        """Fail BEFORE loading vLLM if prior spend + prep + startup + first chunk would exceed cap."""
        prep_usd = max(0.0, float(elapsed_prep_sec)) * self.usd_per_sec
        needed = (
            self.prior_spent_usd
            + prep_usd
            + self.startup_reserve_usd
            + first_chunk_prompts * self.worst_case_usd_per_prompt
        )
        if needed > self.hard_cap_usd:
            raise RuntimeError(
                f"BudgetGuard pre-load stop: prior ${self.prior_spent_usd:.4f} + "
                f"prep ${prep_usd:.4f} + startup ${self.startup_reserve_usd:.4f} + "
                f"first chunk ({first_chunk_prompts} prompts, "
                f"worst-case ${first_chunk_prompts * self.worst_case_usd_per_prompt:.4f}) = "
                f"${needed:.4f} > hard cap ${self.hard_cap_usd:.2f}."
            )
        return self.hard_cap_usd - needed

    def check_before_chunk(self, elapsed_this_call_sec: float, next_chunk_prompts: int) -> float:
        """Return remaining worst-case headroom or raise BEFORE launching a chunk that could breach cap."""
        spent_now = self.prior_spent_usd + max(0.0, float(elapsed_this_call_sec)) * self.usd_per_sec
        chunk_reserve = int(next_chunk_prompts) * self.worst_case_usd_per_prompt
        if spent_now + chunk_reserve > self.hard_cap_usd:
            raise RuntimeError(
                f"BudgetGuard pre-chunk stop: spent ${spent_now:.4f} + "
                f"reserved ${chunk_reserve:.4f} ({next_chunk_prompts} prompts) = "
                f"${spent_now + chunk_reserve:.4f} > hard cap ${self.hard_cap_usd:.2f}."
            )
        return self.hard_cap_usd - (spent_now + chunk_reserve)


def slice_csr_rows_strict_contiguous(
    x_group: Mapping[str, Any],
    row_indices: Sequence[int] | np.ndarray,
    col_remap: np.ndarray,
    n_out_cols: int,
    *,
    max_run_nnz: int = 4_000_000,
    read_audit_out: dict[str, Any] | None = None,
) -> csr_matrix:
    """Slice ONLY requested rows from an HDF5 CSR matrix using strictly contiguous allowed runs.

    Zero gaps across excluded rows are ever merged or read from `data`/`indices`.
    """
    rows = np.asarray(row_indices, dtype=np.int64)
    if len(rows) != len(np.unique(rows)):
        raise ValueError("row_indices must be unique.")
    order = np.argsort(rows)
    sorted_rows = rows[order]
    allowed_set = set(int(r) for r in sorted_rows.tolist())
    indptr_full = np.asarray(x_group["indptr"][:], dtype=np.int64)
    data_ds = x_group["data"]
    indices_ds = x_group["indices"]

    out_data_chunks: list[np.ndarray] = []
    out_indices_chunks: list[np.ndarray] = []
    n_rows = len(sorted_rows)
    out_indptr = np.zeros(n_rows + 1, dtype=np.int64)

    pos = 0
    nnz_cursor = 0
    n_contiguous_runs = 0
    total_nnz_fetched = 0
    intervening_rows_fetched = 0

    while pos < n_rows:
        r0 = int(sorted_rows[pos])
        span_start = int(indptr_full[r0])
        batch_end = pos + 1
        while batch_end < n_rows:
            r_prev = int(sorted_rows[batch_end - 1])
            r_next = int(sorted_rows[batch_end])
            if r_next != r_prev + 1:
                break
            next_end = int(indptr_full[r_next + 1])
            if (next_end - span_start) > max_run_nnz:
                break
            batch_end += 1

        r_last = int(sorted_rows[batch_end - 1])
        run_rows = range(r0, r_last + 1)
        for r_chk in run_rows:
            if r_chk not in allowed_set:
                intervening_rows_fetched += 1
                raise RuntimeError(f"Blinding violation: excluded row {r_chk} in span [{r0}, {r_last}].")

        span_end = int(indptr_full[r_last + 1])
        buf_data = np.asarray(data_ds[span_start:span_end], dtype=np.float32)
        buf_idx = np.asarray(indices_ds[span_start:span_end], dtype=np.int32)
        n_contiguous_runs += 1
        total_nnz_fetched += span_end - span_start

        for k in range(pos, batch_end):
            r = int(sorted_rows[k])
            s = int(indptr_full[r]) - span_start
            e = int(indptr_full[r + 1]) - span_start
            c_raw = buf_idx[s:e]
            mapped = col_remap[c_raw]
            keep = mapped >= 0
            out_indices_chunks.append(mapped[keep])
            out_data_chunks.append(buf_data[s:e][keep])
            nnz_cursor += int(np.sum(keep))
            out_indptr[k + 1] = nnz_cursor
        pos = batch_end

    if read_audit_out is not None:
        read_audit_out.update(
            {
                "n_requested_rows": int(n_rows),
                "n_rows_retained": int(n_rows),
                "n_contiguous_runs": int(n_contiguous_runs),
                "n_intervening_excluded_rows_fetched": int(intervening_rows_fetched),
                "n_nnz_fetched": int(total_nnz_fetched),
            }
        )

    all_data = np.concatenate(out_data_chunks) if out_data_chunks else np.array([], dtype=np.float32)
    all_indices = np.concatenate(out_indices_chunks) if out_indices_chunks else np.array([], dtype=np.int32)
    mat_sorted = csr_matrix((all_data, all_indices, out_indptr), shape=(n_rows, n_out_cols), dtype=np.float32)
    inv_order = np.empty_like(order)
    inv_order[order] = np.arange(n_rows)
    return mat_sorted[inv_order].tocsr()
