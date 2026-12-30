"""Tests for BudgetGuard pre-load and pre-chunk worst-case all-resource USD reservation."""

from __future__ import annotations

import pytest

from tcell_perturb.cellgemma_serving import BudgetGuard, L40S_ALL_RESOURCE_USD_PER_SEC


def test_budget_guard_blocks_before_model_load_when_insufficient_headroom():
    # Even $14.99 spent under a $15 cap must stop BEFORE loading vLLM or running 128 prompts!
    guard = BudgetGuard(
        hard_cap_usd=15.0,
        prior_spent_usd=14.99,
        usd_per_sec=L40S_ALL_RESOURCE_USD_PER_SEC,
        startup_reserve_sec=90.0,
        worst_case_sec_per_prompt=3.2,
    )
    with pytest.raises(RuntimeError, match="pre-load stop"):
        guard.check_before_model_load(first_chunk_prompts=128)


def test_budget_guard_reserves_next_chunk_before_launch():
    # 128 prompts at 3.2s/prompt @ $2.6244/hr = $0.2986 worst-case reserve
    guard = BudgetGuard(
        hard_cap_usd=2.50,
        prior_spent_usd=2.00,
        usd_per_sec=L40S_ALL_RESOURCE_USD_PER_SEC,
        startup_reserve_sec=90.0,
        worst_case_sec_per_prompt=3.2,
    )
    # Startup ($0.0656) + 128-prompt chunk ($0.2986) = $2.3642 <= $2.50 -> allowed!
    headroom = guard.check_before_model_load(first_chunk_prompts=128)
    assert headroom > 0.0

    # After 350s elapsed in this call (~$0.2551), spent=$2.2551 + next chunk $0.2986 = $2.5537 > $2.50 -> BLOCKED!
    with pytest.raises(RuntimeError, match="pre-chunk stop"):
        guard.check_before_chunk(elapsed_this_call_sec=350.0, next_chunk_prompts=128)
