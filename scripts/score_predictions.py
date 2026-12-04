"""Apply the written pass/fail rules of docs/predictions-p53.md to the results.

Reads results/four_lines/scores.csv (scripts/run_four_lines.py) and
results/four_lines/programs.csv (scripts/run_programs.py). Every rule below is
copied from the pre-registration and its amendments; nothing is tuned here.
Each prediction is scored in every version that applies to it, and a
conclusion that differs between versions is marked fragile.

Usage:
    python scripts/score_predictions.py [results/four_lines]
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

WORKING = {"RPE1", "HepG2"}  # p53 working, from DepMap (scripts/p53_status.py)
INTO_WORKING = [
    ("K562", "HepG2"),
    ("Jurkat", "HepG2"),
    ("RPE1", "HepG2"),
    ("Jurkat", "RPE1"),
    ("HepG2", "RPE1"),
]
INTO_ABSENT = [
    ("HepG2", "K562"),
    ("Jurkat", "K562"),
    ("K562", "Jurkat"),
    ("RPE1", "Jurkat"),
    ("HepG2", "Jurkat"),
]
EXPLORATORY = [("K562", "RPE1"), ("RPE1", "K562")]
SAME_STATUS = {"Jurkat": "K562", "K562": "Jurkat", "HepG2": "RPE1", "RPE1": "HepG2"}
OTHERS = [
    "HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT",
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
    "HALLMARK_MTORC1_SIGNALING",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
]


def mean_score(df, version, src, tgt, model, subset):
    sel = df[
        (df.version == version)
        & (df.source == src)
        & (df.target == tgt)
        & (df.model == model)
        & (df.subset == subset)
    ]
    assert len(sel) == 5, (version, src, tgt, model, subset, len(sel))
    return sel.pct.mean(), sel.pct.min(), sel.pct.max()


def verdict_1(values_w, values_a):
    mw, ma = np.mean(values_w), np.mean(values_a)
    pos = sum(v > 0 for v in values_w)
    if mw > ma and pos >= 4:
        return "SUPPORTED"
    if ma >= mw:
        return "REFUTED"
    return "NOT SUPPORTED (mean higher into p53-working, but fewer than 4 of 5 positive)"


def prediction_1(df, v, out):
    def L(s, t):
        return (
            mean_score(df, v, s, t, "M3 line", "most_different")[0]
            - mean_score(df, v, s, t, "M3 all-line", "most_different")[0]
        )

    def G(s, t):
        m = {
            k: mean_score(df, v, s, t, k, "most_different")[0]
            for k in ("M3 line", "M3 all-line", "oracle", "M1b")
        }
        return (m["M3 line"] - m["M3 all-line"]) / (m["oracle"] - m["M1b"])

    out.append("  Prediction 1 (L, points) and 1-gap (G), most-different quarter")
    out.append(f"    {'pair':18s} {'L':>7s} {'G':>7s}   M1b  M3line M3all oracle")
    res = {}
    for label, pairs in (
        ("into p53-working", INTO_WORKING),
        ("into p53-absent", INTO_ABSENT),
        ("K562<->RPE1, not counted", EXPLORATORY),
    ):
        out.append(f"    -- {label}")
        for s, t in pairs:
            m = [
                mean_score(df, v, s, t, k, "most_different")[0]
                for k in ("M1b", "M3 line", "M3 all-line", "oracle")
            ]
            res[(s, t)] = (L(s, t), G(s, t))
            out.append(
                f"    {s + '->' + t:18s} {res[(s, t)][0]:+7.2f} {res[(s, t)][1]:+7.3f}   "
                + " ".join(f"{x:5.1f}" for x in m)
            )
    Lw, La = [res[p][0] for p in INTO_WORKING], [res[p][0] for p in INTO_ABSENT]
    Gw, Ga = [res[p][1] for p in INTO_WORKING], [res[p][1] for p in INTO_ABSENT]
    v1, vg = verdict_1(Lw, La), verdict_1(Gw, Ga)
    out.append(
        f"    mean L: into working {np.mean(Lw):+.2f}, into absent {np.mean(La):+.2f}; "
        f"L > 0 in {sum(x > 0 for x in Lw)}/5 working  ->  Prediction 1 {v1}"
    )
    out.append(
        f"    mean G: into working {np.mean(Gw):+.3f}, into absent {np.mean(Ga):+.3f}; "
        f"G > 0 in {sum(x > 0 for x in Gw)}/5 working  ->  1-gap {vg}"
    )
    hep = [p for p in INTO_WORKING if p[1] == "HepG2"]
    l_hep, g_hep = np.mean([res[p][0] for p in hep]), np.mean([res[p][1] for p in hep])
    v1b = "p53 side (> +1 point)" if l_hep > 1 else "noise side (not above +1 point)"
    vgb = "p53 side (> 0.05)" if g_hep > 0.05 else "noise side (not above 0.05)"
    out.append(f"    1b: mean L into HepG2 {l_hep:+.2f} points -> {v1b}")
    out.append(f"    1b on the gap scale: mean G into HepG2 {g_hep:+.3f} -> {vgb}")
    return {"1": v1, "1-gap": vg, "1b": v1b, "1b-gap": vgb}


def prediction_2(df, v, out):
    out.append("  Prediction 2: M1b % error removed vs zero, all test perturbations")
    ok = True
    for tgt, want in SAME_STATUS.items():
        scores = {s: mean_score(df, v, s, tgt, "M1b", "all")[0] for s in SAME_STATUS if s != tgt}
        best = max(scores, key=scores.get)
        ok &= best == want
        cells = ", ".join(f"{s} {x:.1f}" for s, x in sorted(scores.items(), key=lambda kv: -kv[1]))
        out.append(
            f"    into {tgt:7s}: {cells}  "
            f"(predicted best {want}; {'yes' if best == want else 'NO'})"
        )
    verdict = "SUPPORTED" if ok else "REFUTED"
    out.append(f"    -> Prediction 2 {verdict}")
    return {"2": verdict}


def prediction_3(pr, v, out):
    p = pr[(pr.version == v) & (pr.test == "3")].set_index("line")
    S = p.S
    out.append("  Prediction 3: S = median(rho random) - rho p53, p53 program")
    for line in ("RPE1", "HepG2", "K562", "Jurkat"):
        r = p.loc[line]
        out.append(
            f"    {line:7s} S {r.S:+.3f}  (rho p53 {r.rho:+.3f}, random median "
            f"{r.rho_random_median:+.3f}, {int(r.k)} genes, {int(r.n)} perturbations)"
        )
    lo, hi = min(S["RPE1"], S["HepG2"]), max(S["K562"], S["Jurkat"])
    verdict = "SUPPORTED" if lo > hi else "REFUTED"
    out.append(f"    min(working) {lo:+.3f} vs max(absent) {hi:+.3f} -> Prediction 3 {verdict}")

    q = pr[(pr.version == v) & (pr.test == "3b")]
    out.append("  Prediction 3b: D_X = mean S in working lines - mean S in absent lines")
    D = {}
    for setname, g in q.groupby("set"):
        s = g.set_index("line").S
        D[setname] = (s["RPE1"] + s["HepG2"]) / 2 - (s["K562"] + s["Jurkat"]) / 2
        out.append(
            f"    {setname:36s} D {D[setname]:+.3f}   "
            + " ".join(f"{ln} {s[ln]:+.3f}" for ln in ("RPE1", "HepG2", "K562", "Jurkat"))
        )
    dp = D["HALLMARK_P53_PATHWAY"]
    v3b = "SUPPORTED" if dp > 0 and all(dp > D[x] for x in OTHERS) else "REFUTED"
    out.append(f"    -> Prediction 3b {v3b}")
    for x in ("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"):
        s = q[q.set == x].S
        same = (s > 0).all() or (s < 0).all()
        out.append(
            f"    sanity: {x} S has the same sign in all four lines: {'yes' if same else 'no'}"
        )
    return {"3": verdict, "3b": v3b}


def main(args):
    d = Path(args[0]) if args else Path("results/four_lines")
    scores = pd.read_csv(d / "scores.csv")
    programs = pd.read_csv(d / "programs.csv")
    out, verdicts = [], {}
    for v in ("main", "no_knockdown_rule", "min25", "grouped"):
        out.append(f"=== version: {v}")
        verdicts[v] = {**prediction_1(scores, v, out), **prediction_2(scores, v, out)}
        if v in set(programs.version):
            verdicts[v].update(prediction_3(programs, v, out))
        out.append("")
    out.append("=== summary (main first; fragile = not the same in every version)")
    for key in verdicts["main"]:
        vals = {v: verdicts[v][key] for v in verdicts if key in verdicts[v]}
        tag = "" if len(set(vals.values())) == 1 else "  FRAGILE"
        out.append(f"  {key:7s} " + " | ".join(f"{v}: {x}" for v, x in vals.items()) + tag)
    text = "\n".join(out)
    print(text)
    (d / "verdicts.txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
