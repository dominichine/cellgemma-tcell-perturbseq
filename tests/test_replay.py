"""The public checks need only tracked tables. Full reconstruction uses local archives."""

import pytest

from tcell_perturb.replay import OUT, draw_stats, equal_prefix, read_rows, reproduce, summarize
from tcell_perturb.token_study import DATA, PRIVATE, SUPPLEMENTED


def test_prefix_order_and_natural_boundary():
    old = dict(up_genes=["A", "B"], down_genes=[], output_tokens=2048, finish_reason="length")
    new = dict(old, limit=2048, up_genes=["B", "A"])
    assert equal_prefix(old, old, 5)
    assert not equal_prefix(old, new, 1)
    assert not equal_prefix(old, dict(old, down_genes=["X"]), 1)
    sample = dict(prefixes=[new], token_ids=[1] * 2048, finish_reason="stop")
    result = draw_stats(old, sample, [old, new])
    assert result["same_set"] and not result["exact"] and not result["continued"]
    assert result["other5"] == 1
    sample["token_ids"].append(2)
    assert draw_stats(old, sample, [])["continued"]


def test_draw_diagnostics():
    rows = read_rows(OUT / "draw_summary.csv")
    overall, capped, early = [r for r in rows if r["arm"] == SUPPLEMENTED]
    assert [int(overall[k]) for k in ("n", "first_1", "first_5", "first_10", "first_50", "exact")] == [
        240, 224, 158, 106, 16, 10]
    assert (overall["other_draw_first5_matches"], overall["other_draw_n"]) == ("0", "1680")
    assert (capped["n"], capped["replay_continued"], capped["exact"]) == ("199", "185", "0")
    assert (early["n"], early["replay_continued"], early["exact"]) == ("41", "14", "10")


def test_public_replay_summary(tmp_path):
    reproduce(output=tmp_path)
    file = "comparison_summary.csv"
    assert (tmp_path / file).read_bytes() == (OUT / file).read_bytes()
    replay, length = [r for r in read_rows(tmp_path / file) if r["arm"] == SUPPLEMENTED]
    assert (replay["same_z_sign"], replay["shared"], replay["flips"]) == ("30", "1723", "0")
    assert float(replay["mean_abs_pp"]) == pytest.approx(4.8666666667)
    assert float(length["mean_abs_pp"]) == pytest.approx(2.9666666667)
    assert float(replay["mean_pp"]) == pytest.approx(1)
    assert float(length["mean_pp"]) == pytest.approx(-0.9)


def test_public_checks_reject_duplicate_or_invalid_contrast():
    draws = read_rows(OUT / "draw_summary.csv")
    pairs = read_rows(OUT / "pair_comparisons.csv")
    with pytest.raises(ValueError, match="Duplicate"):
        summarize(draws, pairs + pairs[:1])
    with pytest.raises(ValueError, match="coverage"):
        summarize(draws, pairs[:-1])
    for value in ("nan", pairs[1]["pp"]):
        with pytest.raises(ValueError, match="pairing"):
            summarize(draws, [dict(pairs[0], pp=value), *pairs[1:]])


def test_archive_replay_reconstruction(tmp_path):
    needed = [DATA / f"{name}.json" for name in (
        "phase3_eval_predictions", "phase3_locked_baselines", "eval220_de_outcomes")]
    needed += [PRIVATE / name for name in ("manifest.json", "validation.json")]
    needed += [PRIVATE / f"batch{i}.json.gz" for i in range(4)]
    if any(not path.is_file() for path in needed):
        pytest.skip("Requires ignored Phase 3/4 archives and token sensitivity checkpoints")
    reproduce(use_archives=True, output=tmp_path)
    for name in ("draw_summary.csv", "pair_comparisons.csv", "comparison_summary.csv"):
        assert (tmp_path / name).read_bytes() == (OUT / name).read_bytes()
