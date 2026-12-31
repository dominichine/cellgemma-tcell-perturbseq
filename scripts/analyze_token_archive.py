"""Recompute the historical stop table and transcript check from verified archives."""
from tcell_perturb.token_study import (
    IFN, RESULTS, STATES, SUPPLEMENTED, archives, draw_groups, finish_summary,
    read_pairs, require, score, transcripts, write_csv,
)


def main():
    _, _, _, records, _, observed = archives()
    counts = finish_summary(records)
    require([r["generations"] for r in counts] == [5280, 5280], "Arm denominator")
    groups = draw_groups(records)
    pairs = read_pairs()
    rows = []
    for gene in IFN[:2]:
        for state in STATES:
            key = SUPPLEMENTED, gene, state
            z = observed[gene, state]
            metrics, weights, order = score(groups[key], gene, z)
            for col in ("top100_mean_signed_z", "top50_mean_signed_z", "top100_sign_accuracy"):
                require(abs(metrics[col] - pairs[key][col]) < 1e-10, "Public score mismatch")
            rows.extend(transcripts(gene, state, weights, order, z))
    require(len(rows) == 24 and all(r["sign"] == "+" and r["measured_z"] < 0
                                    and r["rank"] <= 36 for r in rows), "ISG check failed")
    write_csv(RESULTS / "ifn_transcripts.csv", rows)
    write_csv(RESULTS / "phase3_finish_reasons.csv", counts)


if __name__ == "__main__":
    main()
