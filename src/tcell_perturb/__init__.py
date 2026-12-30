"""Study 1: Strictly post-cutoff zero-shot evaluation of CellGemma on GSE314342 primary human CD4+ T cells."""

from .cellgemma_serving import (
    BudgetGuard,
    CELLGEMMA_PINNED_SHA,
    CELLGEMMA_REPO_ID,
    PREAMBLE_JURKAT_GLOBAL,
    PREAMBLE_UNCONDITIONED,
    ParsedResidualOutput,
    build_wrapped_knockdown_prompt,
    compute_prompt_sha256,
    compute_run_manifest_sha256,
    derive_task_seed,
    format_knockdown_perturbation,
    parse_and_deduplicate_genes,
    slice_csr_rows_strict_contiguous,
    top_genes_sentence,
    validate_checkpoint_record,
)

__all__ = [
    "BudgetGuard",
    "CELLGEMMA_PINNED_SHA",
    "CELLGEMMA_REPO_ID",
    "PREAMBLE_JURKAT_GLOBAL",
    "PREAMBLE_UNCONDITIONED",
    "ParsedResidualOutput",
    "build_wrapped_knockdown_prompt",
    "compute_prompt_sha256",
    "compute_run_manifest_sha256",
    "derive_task_seed",
    "format_knockdown_perturbation",
    "parse_and_deduplicate_genes",
    "slice_csr_rows_strict_contiguous",
    "top_genes_sentence",
    "validate_checkpoint_record",
]
