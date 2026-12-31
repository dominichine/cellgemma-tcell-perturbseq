"""Reproduce Figure 4 and its labelled ranks with the public Phase 4 table alone."""

import numpy as np

from tcell_perturb.token_study import (
    RESULTS, STATES, SUPPLEMENTED, rank_table, read_pairs, require, write_csv,
)

FIGURE = RESULTS / "figures" / "fig4_ifn_target_ranks.png"
METADATA = {
    "Title": "CellGemma Stage 1 residuals compared with measured CD4+ T-cell knockdown responses",
    "Source": ("https://github.com/dominichine/cellgemma-tcell-perturbseq/blob/"
               "9e6931f309736e8df3c2409c1686cbb911747e91/results/phase4_per_pair_scores.csv"),
    "Author": "Dominic Hine",
    "Description": ("Exploratory replot of 639 scores, flex_rescue_10x3p. Derived from CC BY 4.0 "
                    "data. Horizontal positions encode mean signed z. Vertical jitter separates "
                    "individual knockdowns."),
}


def render(pairs):
    import matplotlib as mpl
    from matplotlib import font_manager
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    fonts = {f.name for f in font_manager.fontManager.ttflist}
    choices = ["Helvetica Neue", "Arial", "Liberation Sans", "DejaVu Sans"]
    font = next(f for f in choices if f in fonts)
    ink, mid, sub, grid = "#102D40", "#405869", "#556D7C", "#DBE4EA"
    styles = {"STAT2": ("#B52A38", "o"), "IFNAR2": ("#AD580A", "s"), "IRF2": ("#00786F", "D")}
    with mpl.rc_context({"font.family": font, "axes.unicode_minus": True, "text.color": ink,
                         "xtick.color": mid, "ytick.color": mid, "figure.facecolor": "white"}):
        fig = Figure(figsize=(11.0, 6.4), dpi=180)
        FigureCanvasAgg(fig)
        ax = fig.add_axes([.171, .247, .799, .515])

        def msg(x, y, s, size=11, color=ink, weight="normal", **opts):
            fig.text(x, y, s, fontsize=size, color=color, fontweight=weight, va="center", **opts)

        msg(.040, .947, "CellGemma Stage 1   /   Primary human CD4+ T cells   /   GSE314342",
            11, sub, "bold")
        msg(.040, .877, "STAT2 and IFNAR2 had the two lowest scores in each state",
            20.4, ink, "bold")
        msg(.040, .811, "Each point shows one CRISPRi target scored using 10x Flex inputs "
            "supplemented with Jurkat reference values.", 11.5, mid)
        ax.set(xlim=(-2.67, 3.76), ylim=(-.53, 2.65))
        ax.set_yticks([])
        ax.set_xticks(np.arange(-2, 4), labels=["−2", "−1", "0", "+1", "+2", "+3"])
        ax.tick_params(axis="both", length=0, pad=5, labelsize=11)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for x in np.arange(-2, 4):
            ax.axvline(x, lw=1.15 if x == 0 else .7, color="#96A8B4" if x == 0 else grid,
                       zorder=0)
        for y in (1.53, .53, -.47):
            ax.axhline(y, lw=.55, color=grid, zorder=0)

        rng = np.random.default_rng(1229)
        labels = ("Resting", "8 h stimulated", "48 h stimulated")
        for idx, state in enumerate(STATES):
            points = sorted((r["top100_mean_signed_z"], gene)
                            for (a, gene, st), r in pairs.items() if a == SUPPLEMENTED and st == state)
            require(len(points) == (213, 214, 212)[idx], "Unexpected state coverage")
            require([g for _, g in points[:2]] == ["STAT2", "IFNAR2"], "Recheck title")
            y = 2 - idx
            fy = .247 + .515 * (y + .53) / 3.18
            msg(.040, fy + .012, labels[idx], 11.9, ink, "bold")
            msg(.040, fy - .023, f"{len(points)} targets", 10.5, sub)
            other = [x for x, g in points if g not in styles]
            offsets = rng.uniform(-.187, .187, len(other))
            ax.scatter(other, y + offsets, s=13, c="#738DA3", alpha=.59, lw=0, zorder=2)
            for x, gene in points:
                if gene not in styles:
                    continue
                color, marker = styles[gene]
                ax.plot([x, x], [y, y + .262], lw=.9, color=color, zorder=3)
                ax.scatter([x], [y], s=65, c=color, edgecolors="white", linewidths=1.2,
                           zorder=4, marker=marker)
                ax.text(x, y + .304, gene, fontsize=10.5, fontweight="bold", color=color,
                        ha="center", va="bottom", zorder=5,
                        bbox=dict(facecolor="white", edgecolor="none", pad=.7))
        msg(.57, .169, "Mean signed z-score for the 100 highest-ranked downstream genes",
            12, ink, "bold", ha="center")
        fig.add_artist(Line2D([.04, .965], [.131, .131], lw=.8, color=grid,
                              transform=fig.transFigure))
        msg(.040, .092, "The score averages observed z-scores versus non-targeting controls, "
            "each multiplied by the sign of its Stage 1 residual.", 10.7, mid)
        msg(.040, .052, "Residuals are relative to the Jurkat mean shift. The three highlighted "
            "targets were selected after inspecting the results.", 10.7, mid)
        # Some fallback fonts have wider glyphs than Helvetica Neue.
        fig.canvas.draw()
        for label in fig.texts:
            box = label.get_window_extent()
            if box.x1 > fig.bbox.width - 12:
                label.set_fontsize(label.get_fontsize() * (fig.bbox.width - box.x0 - 12) / box.width)
        FIGURE.parent.mkdir(exist_ok=True)
        fig.savefig(FIGURE, dpi=180, metadata=METADATA)


def main():
    pairs = read_pairs()
    table = rank_table(pairs)
    render(pairs)
    write_csv(RESULTS / "ifn_target_ranks.csv", table)


if __name__ == "__main__":
    main()
