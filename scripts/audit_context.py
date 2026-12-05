"""Run the data-quality checks on the cell-context layers (docs/data-quality.md).

Section 2 (DepMap expression, copy number, damaging mutations) and section 3
(ENCODE Hi-C compartments), for K562, RPE1, HepG2, Jurkat and HCT116. Check
2.4 compares DepMap expression with each Perturb-seq screen's control
cells; HCT116 joins it once its screen has been pseudobulked.

Processing choices, fixed here before any agreement was computed:

  * a gene's compartment value is the mean eigenvector over a 100 kb window
    centred on its GENCODE v44 transcription start site; bins that are
    exactly 0 are unmappable and treated as missing;
  * orientation (check 3.4) uses 1 Mb bins: each chromosome is flipped if
    its eigenvector correlates negatively with gene count per bin, and
    dropped if |Spearman| < 0.1, as it then cannot be oriented.

Writes results/context_audit/{depmap_identity,known_biology,coverage,
compartment_files,compartment_agreement}.csv and prints each check's result.

Usage:
    python scripts/audit_context.py
"""

import gzip
import json
import sys
import urllib.request
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
from run_four_lines import screens  # noqa: E402

from pertctx.config import load_config  # noqa: E402
from pertctx.deltas import load_pseudobulk  # noqa: E402
from pertctx.essentiality import ensembl_to_entrez  # noqa: E402

OUT = Path("results/context_audit")
LINES = {  # Model.csv StrippedCellLineName patterns
    "K562": r"^K562$",
    "RPE1": r"^RPE1SS(48|77)$",  # near-diploid clones only (check 2.3)
    "HepG2": r"^HEPG2$",
    "Jurkat": r"^JURKAT$",
    "HCT116": r"^HCT116$",
}
LAYERS = {
    "expression": "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    "copy_number": "OmicsCNGene.csv",
    "damaging_mutations": "OmicsSomaticMutationsMatrixDamaging.csv",
}
# Chosen per line by checks 3.2 and 3.3 (see docs/data-quality.md); the
# others are downloaded only to compare against (check 3.5).
COMPARTMENTS = {
    "K562": ["ENCFF699RSL", "ENCFF749YOA"],
    "RPE1": ["ENCFF598XQI"],
    "HepG2": ["ENCFF362IUE", "ENCFF341PPU", "ENCFF913RLG"],
    "Jurkat": ["ENCFF913PKW", "ENCFF646WUV"],
    "HCT116": ["ENCFF347IRJ"],
}
CUT = np.log1p(0.5)
WINDOW = 50_000


def models(dm):
    m = pd.read_csv(dm / "Model.csv", usecols=["ModelID", "StrippedCellLineName"])
    name = m.StrippedCellLineName.str.upper()
    return {line: list(m.ModelID[name.str.match(p)]) for line, p in LINES.items()}


def read_rows(path, ids):
    """Only the rows for the given models; columns renamed to Entrez ids."""
    keep = []
    for chunk in pd.read_csv(path, index_col=0, chunksize=200):
        keep.append(chunk.loc[chunk.index.intersection(ids)])
    df = pd.concat(keep)
    ez = [c.rsplit("(", 1)[1].rstrip(")") for c in df.columns]
    known = [z.isdigit() for z in ez]
    n_bad = len(known) - sum(known)
    print(f"  {Path(path).name}: {n_bad} of {len(known)} genes without an Entrez id, dropped")
    df = df.loc[:, known]
    df.columns = [int(z) for z, k in zip(ez, known, strict=True) if k]
    dup = df.columns.duplicated(keep=False)
    if dup.any():  # one Entrez id under two symbols: ambiguous, so dropped
        print(f"  {Path(path).name}: {dup.sum()} columns share an Entrez id, dropped")
        df = df.loc[:, ~dup]
    return df


def per_line(df, mods):
    return {
        line: df.loc[[i for i in ids if i in df.index]].mean(axis=0)
        for line, ids in mods.items()
        if any(i in df.index for i in ids)
    }


def gene_table(gtf):
    rows = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
            tss = int(f[3]) if f[6] == "+" else int(f[4])
            rows.append((gid, f[0], tss))
    return pd.DataFrame(rows, columns=["gene", "chrom", "tss"]).drop_duplicates("gene")


def oriented(bw, genes):
    """Per chromosome sign (+1, -1, or 0 = dropped) and the Spearman used."""
    out = {}
    for chrom, size in bw.chroms().items():
        n = size // 1_000_000
        if n < 5:
            continue
        ev = np.array(bw.stats(chrom, 0, n * 1_000_000, nBins=n, type="mean"), float)
        g = genes[genes.chrom == chrom].tss.to_numpy()
        dens = np.bincount(np.clip(g // 1_000_000, 0, n - 1), minlength=n)[:n]
        ok = np.isfinite(ev) & (ev != 0)
        rho = spearmanr(ev[ok], dens[ok])[0] if ok.sum() > 5 else np.nan
        sign = 0 if not np.isfinite(rho) or abs(rho) < 0.1 else int(np.sign(rho))
        out[chrom] = (sign, float(rho))
    return out


def gene_values(bw, genes, signs):
    vals = np.full(len(genes), np.nan)
    chroms = bw.chroms()
    for k, (chrom, tss) in enumerate(zip(genes.chrom, genes.tss, strict=True)):
        if signs.get(chrom, (0, 0))[0] == 0:
            continue
        lo, hi = max(0, tss - WINDOW), min(chroms[chrom], tss + WINDOW)
        iv = bw.intervals(chrom, lo, hi) or []
        v = [x for _, _, x in iv if x != 0]
        if v:
            vals[k] = signs[chrom][0] * float(np.mean(v))
    return vals


def encode_record(acc):
    def get(url):
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        return json.loads(urllib.request.urlopen(req, timeout=60).read())

    f = get(f"https://www.encodeproject.org/files/{acc}/?format=json")
    e = get(f"https://www.encodeproject.org{f['dataset']}?format=json&frame=embedded")
    treat, mods = set(), set()
    for r in e.get("replicates", []):
        b = r["library"]["biosample"]
        treat |= {t.get("treatment_term_name") for t in b.get("treatments", [])}
        mods |= {m.get("category") for m in b.get("applied_modifications", [])}
    flags = [
        f"{lvl}: {a['category']}"
        for src in (f, e)
        for lvl in ("ERROR", "NOT_COMPLIANT")
        for a in src.get("audit", {}).get(lvl, [])
    ]
    return {
        "file": acc,
        "experiment": e["accession"],
        "assay": e["assay_title"],
        "replicates": len(e.get("replicates", [])),
        "treatments": ";".join(sorted(t for t in treat if t)) or "none",
        "modifications": ";".join(sorted(m for m in mods if m)) or "none",
        "audit_flags": ";".join(sorted(set(flags))) or "none",
    }


def main():
    data = load_config().paths.data_dir
    dm = data / "raw" / "depmap_24q4"
    OUT.mkdir(parents=True, exist_ok=True)
    mods = models(dm)
    ids = sorted({i for v in mods.values() for i in v})
    print("2.3 RPE1 clones:", mods["RPE1"])

    e2z = ensembl_to_entrez(dm / "Gene.csv")
    layers = {k: per_line(read_rows(dm / f, ids), mods) for k, f in LAYERS.items()}
    for k, d in layers.items():
        print(f"2.2 {k}: lines present {sorted(d)}; missing {sorted(set(LINES) - set(d))}")

    # Screens' control expression, for 2.4 and coverage.
    files = screens(data)
    orion = data / "interim" / "orion2025_hct116" / "hct116_raw_bulk.h5ad"
    if orion.exists():
        files["HCT116"] = orion
    base = {}
    for line, p in files.items():
        b = load_pseudobulk(p, line)
        base[line] = pd.Series(b.log_expr[b.is_control].mean(axis=0), index=b.genes)
    expressed = set().union(*[set(s.index[s > CUT]) for s in base.values()])

    # 2.4 identity.
    expr = layers["expression"]
    rows = []
    for dline, prof in expr.items():
        for sline, s in base.items():
            g = [x for x in s.index[s > CUT] if e2z.get(x) in prof.index]
            rho = spearmanr(prof[[e2z[x] for x in g]].to_numpy(), s[g].to_numpy())[0]
            rows.append({"depmap": dline, "screen": sline, "genes": len(g), "spearman": rho})
    ident = pd.DataFrame(rows)
    ident.to_csv(OUT / "depmap_identity.csv", index=False)
    wide = ident.pivot(index="depmap", columns="screen", values="spearman")
    print("\n2.4 DepMap expression vs screen controls (Spearman):")
    print(wide.round(3).to_string())
    for line in wide.index.intersection(wide.columns):
        best = wide.loc[line].idxmax()
        print(f"  {line}: best screen {best} -> {'pass' if best == line else 'FAIL'}")

    # 2.5 known biology.
    tp53, abl1 = 7157, 25
    mut, cn = layers["damaging_mutations"], layers["copy_number"]
    bio = []
    for line in LINES:
        m = mut[line].get(tp53, np.nan) if line in mut else np.nan
        bio.append({"line": line, "TP53_damaging": m})
    k = cn["K562"]
    bio.append(
        {
            "line": "K562",
            "ABL1_copy_number": k.get(abl1),
            "ABL1_percentile": float((k < k.get(abl1)).mean() * 100),
        }
    )
    bio = pd.DataFrame(bio)
    bio.to_csv(OUT / "known_biology.csv", index=False)
    print("\n2.5 known biology:")
    print(bio.to_string(index=False))

    # 2.6 coverage of expressed genes.
    cov = []
    for k, d in layers.items():
        for line, prof in d.items():
            have = sum(
                1
                for g in expressed
                if e2z.get(g) in prof.index and np.isfinite(prof.get(e2z.get(g), np.nan))
            )
            cov.append({"layer": k, "line": line, "coverage": have / len(expressed)})

    # Section 3: ENCODE compartments.
    genes = gene_table(data / "raw" / "gencode" / "gencode.v44.basic.annotation.gtf.gz")
    recs, vals = [], {}
    for line, accs in COMPARTMENTS.items():
        for acc in accs:
            rec = {"line": line, **encode_record(acc)}
            bw = pyBigWig.open(str(data / "raw" / "encode" / "compartments" / f"{acc}.bigWig"))
            signs = oriented(bw, genes)
            rec["chromosomes_flipped"] = sum(s == -1 for s, _ in signs.values())
            rec["chromosomes_dropped"] = ",".join(c for c, (s, _) in signs.items() if s == 0)
            rec["min_abs_rho"] = round(min(abs(r) for _, r in signs.values() if np.isfinite(r)), 3)
            v = gene_values(bw, genes, signs)
            vals[(line, acc)] = pd.Series(v, index=genes.gene)
            gv = vals[(line, acc)]
            rec["coverage"] = float(np.isfinite(gv.reindex(sorted(expressed))).mean())
            recs.append(rec)
    rec_df = pd.DataFrame(recs)
    rec_df.to_csv(OUT / "compartment_files.csv", index=False)
    print("\n3.2-3.4, 3.7 compartment files:")
    print(rec_df.drop(columns=["experiment"]).to_string(index=False))

    agree = []
    for (l1, a1), (l2, a2) in combinations(vals, 2):
        x, y = vals[(l1, a1)], vals[(l2, a2)]
        ok = np.isfinite(x) & np.isfinite(y)
        agree.append(
            {
                "a": f"{l1} {a1}",
                "b": f"{l2} {a2}",
                "same_line": l1 == l2,
                "spearman": spearmanr(x[ok], y[ok])[0],
                "genes": int(ok.sum()),
            }
        )
    agree = pd.DataFrame(agree)
    agree.to_csv(OUT / "compartment_agreement.csv", index=False)
    print("\n3.5 same line, two files:")
    print(agree[agree.same_line].round(3).to_string(index=False))
    print("\n3.6 between lines (first-listed file per line):")
    first = {f"{line} {accs[0]}" for line, accs in COMPARTMENTS.items()}
    print(
        agree[~agree.same_line & agree.a.isin(first) & agree.b.isin(first)]
        .round(3)
        .to_string(index=False)
    )

    cov = pd.DataFrame(cov)
    cov.to_csv(OUT / "coverage.csv", index=False)
    print("\n2.6 coverage of the screens' expressed genes:")
    print(cov.pivot(index="layer", columns="line", values="coverage").round(3).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
