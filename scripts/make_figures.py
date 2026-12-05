"""Draw the report's figures from the result tables.

Reads results/four_lines/{scores,programs,profile_uncertainty,same_stock,
same_stock_crossline,growth_knob}.csv (written by run_four_lines.py,
run_programs.py, check_profile_uncertainty.py, check_same_stock.py,
check_same_stock_crossline.py and check_growth_knob.py) and writes PNGs to
docs/figures/. No number is typed here.

Usage:
    python scripts/make_figures.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

RES = Path("results/four_lines")
OUT = Path("docs/figures")
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#9c9c9c"
LINES = ["RPE1", "HepG2", "K562", "Jurkat"]

plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": TEXT,
        "axes.labelcolor": TEXT2,
        "xtick.color": TEXT2,
        "ytick.color": TEXT,
        "axes.edgecolor": GRID,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "figure.dpi": 150,
    }
)


def style(ax):
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color=TEXT2, linewidth=0.8)


def knob_by_direction():
    d = pd.read_csv(RES / "scores.csv")
    d = d[(d.version == "main") & (d.subset == "most_different")]
    m = d.groupby(["source", "target", "model"]).pct.mean().unstack("model")
    m["L"] = m["M3 line"] - m["M3 all-line"]
    m = m.reset_index()
    m["order"] = m.target.map({t: i for i, t in enumerate(LINES)})
    m = m.sort_values(["order", "L"], ascending=[False, True])
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    for y, r in enumerate(m.itertuples()):
        c = BLUE if r.target == "RPE1" else GRAY
        ax.plot([0, r.L], [y, y], color=c, linewidth=2, solid_capstyle="round")
        ax.plot(r.L, y, "o", color=c, markersize=8, markeredgecolor="white", markeredgewidth=2)
    ax.set_yticks(range(len(m)), [f"{s} → {t}" for s, t in zip(m.source, m.target, strict=True)])
    style(ax)
    ax.set_xlabel("gain from the line-specific DepMap knob (points of error removed)")
    ax.set_title(
        "The line-specific knob helps only into RPE1",
        loc="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT / "knob_by_direction.png")


def depmap_match():
    d = pd.read_csv(RES / "profile_uncertainty.csv")
    d = d[d.genes == "own screen"].set_index("line").loc[LINES[::-1]]
    fig, ax = plt.subplots(figsize=(6.2, 2.8))
    for y, (line, r) in enumerate(d.iterrows()):
        c = BLUE if line == "RPE1" else GRAY
        ax.plot([r.lo, r.hi], [y, y], color=c, linewidth=2, solid_capstyle="round")
        ax.plot(r.rho, y, "o", color=c, markersize=8, markeredgecolor="white", markeredgewidth=2)
        ax.text(r.hi + 0.01, y, f"{r.rho:+.2f}", va="center", color=TEXT, fontsize=9)
    ax.set_yticks(range(len(d)), d.index)
    style(ax)
    ax.set_xlabel("Spearman: response size vs own departure from average essentiality")
    ax.set_title(
        "Only RPE1's own DepMap scores match how its cells respond",
        loc="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT / "depmap_match.png")


def p53_programs():
    d = pd.read_csv(RES / "programs.csv")
    d = d[(d.version == "main") & (d.test == "3b")]
    sets = {
        "HALLMARK_P53_PATHWAY": ("p53 targets", BLUE),
        "HALLMARK_E2F_TARGETS": ("E2F targets", ORANGE),
        "HALLMARK_G2M_CHECKPOINT": ("G2M checkpoint", AQUA),
    }
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    offsets = {"HALLMARK_P53_PATHWAY": 0.18, "HALLMARK_E2F_TARGETS": 0.0}
    offsets["HALLMARK_G2M_CHECKPOINT"] = -0.18
    rows = LINES[::-1]
    for key, (label, c) in sets.items():
        s = d[d.set == key].set_index("line").S.loc[rows]
        ys = [i + offsets[key] for i in range(len(rows))]
        ax.plot(
            s.values,
            ys,
            "o",
            color=c,
            markersize=8,
            markeredgecolor="white",
            markeredgewidth=2,
            label=label,
            linestyle="none",
        )
    ax.set_yticks(
        range(len(rows)),
        [f"{r} ({'p53 on' if r in ('RPE1', 'HepG2') else 'p53 off'})" for r in rows],
    )
    style(ax)
    ax.set_xlabel("S: rise with essentiality, beyond random genes")
    ax.set_title(
        "p53 targets rise with essentiality only where p53 works",
        loc="left",
        fontsize=11,
        fontweight="bold",
    )
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "p53_programs.png")


def same_stock():
    main = pd.read_csv(RES / "same_stock.csv").set_index("stat")
    cross = pd.read_csv(RES / "same_stock_crossline.csv").set_index("line")
    rows = [
        (f"{line} response, K562 CRISPRi screen", cross.loc[line], GRAY)
        for line in ("Jurkat", "RPE1", "HepG2")
    ]
    rows += [
        ("K562 response, DepMap K562", main.loc["P_depmap"], ORANGE),
        ("K562 response, K562 CRISPRi screen", main.loc["P_growth"], BLUE),
    ]
    fig, ax = plt.subplots(figsize=(6.8, 3.0))
    for y, (_, r, c) in enumerate(rows):
        ax.plot([r.lo, r.hi], [y, y], color=c, linewidth=2, solid_capstyle="round")
        ax.plot(r.value, y, "o", color=c, markersize=8, markeredgecolor="white", markeredgewidth=2)
        ax.text(r.hi + 0.01, y, f"{r.value:+.2f}", va="center", color=TEXT, fontsize=9)
    ax.set_yticks(range(len(rows)), [label for label, _, _ in rows])
    style(ax)
    ax.set_xlabel("partial Spearman, beyond the DepMap all-line average")
    ax.set_title(
        "A CRISPRi growth screen matches best",
        loc="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT / "same_stock.png")


def growth_knob():
    d = pd.read_csv(RES / "growth_knob.csv")
    tot = d.groupby(["source", "target", "model"])[["signal", "unexplained"]].sum()
    cap = (100 * (1 - tot.unexplained / tot.signal)).unstack("model")
    m = (cap["M3 growth"] - cap["M3 line"]).rename("gain").reset_index()
    m["order"] = m.target.map({t: i for i, t in enumerate(LINES)})
    m = m.sort_values(["order", "gain"], ascending=[False, True])
    colour = {"K562": ORANGE, "RPE1": BLUE}
    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    for y, r in enumerate(m.itertuples()):
        c = colour.get(r.target, GRAY)
        ax.plot([0, r.gain], [y, y], color=c, linewidth=2, solid_capstyle="round")
        ax.plot(r.gain, y, "o", color=c, markersize=8, markeredgecolor="white", markeredgewidth=2)
    ax.set_yticks(range(len(m)), [f"{s} → {t}" for s, t in zip(m.source, m.target, strict=True)])
    style(ax)
    ax.set_xlabel("points gained: CRISPRi growth knob minus DepMap line knob")
    ax.set_title(
        "The CRISPRi knob helps most into K562, least into RPE1",
        loc="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT / "growth_knob.png")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    knob_by_direction()
    depmap_match()
    p53_programs()
    same_stock()
    growth_knob()
    print(f"written to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
