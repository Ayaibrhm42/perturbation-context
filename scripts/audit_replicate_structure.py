"""Audit whether perturbation datasets record a unit of biological replication.

A reproducibility ceiling is only honest between genuinely independent
replicates. Splitting one transduced pool of cells into random halves, or into
sequencing lanes, does not give that: cells descended from the same clone land
on both sides. See docs/replicate-structure.md.

This reads only each file's obs metadata, over HTTP range requests where the
file is remote, so a 65 GB dataset costs a few megabytes to audit. Columns are
sorted into:

  BIOLOGICAL  a separate transduction, donor or clone -- usable as a replicate
  TECHNICAL   a lane, well or batch of one pool -- not usable on its own
  PERTURBATION  which perturbation the cell received
  OTHER       everything else

Usage:
    python scripts/audit_replicate_structure.py NAME=URL_OR_PATH [NAME=... ]
"""

import re
import sys

import h5py

from pertctx.remote import RangeReader

# Matched against lowercased column names, most specific first.
BIOLOGICAL = [
    r"clone",
    r"lineage",
    r"transduc",
    r"infect",
    r"\bdonor\b",
    r"patient",
    r"subject",
    r"individual",
    r"(^|_)replicate",
    r"(^|_)rep(licate)?(_|$)",
    r"biorep",
]
TECHNICAL = [
    r"gem_?group",
    r"\blane\b",
    r"\bwell\b",
    r"plate",
    r"\bbatch\b",
    r"channel",
    r"library",
    r"\brun\b",
    r"experiment",
    r"\bchip\b",
]
PERTURBATION = [
    r"sgid",
    r"sgrna",
    r"guide",
    r"\bgene\b",
    r"gene_id",
    r"perturb",
    r"target",
    r"condition",
    r"treatment",
    r"\bdrug\b",
    r"compound",
    r"knockout",
    r"\bko\b",
]


def classify(col):
    c = col.lower()
    for pats, label in (
        (BIOLOGICAL, "BIOLOGICAL"),
        (TECHNICAL, "TECHNICAL"),
        (PERTURBATION, "PERTURBATION"),
    ):
        if any(re.search(p, c) for p in pats):
            return label
    return "OTHER"


def obs_columns(handle):
    """Column names of an AnnData obs group, both modern and legacy layouts."""
    obs = handle["obs"]
    if isinstance(obs, h5py.Dataset):  # legacy compound dataset
        return list(obs.dtype.names or []), obs.shape[0]

    order = obs.attrs.get("column-order")
    if order is not None:
        cols = [c.decode() if isinstance(c, bytes) else str(c) for c in order]
    else:
        cols = [k for k in obs.keys() if not k.startswith("__")]

    idx = obs.attrs.get("_index", "_index")
    idx = idx.decode() if isinstance(idx, bytes) else str(idx)
    n = obs[idx].shape[0] if idx in obs else None
    if n is None and cols:
        first = obs[cols[0]]
        n = first["codes"].shape[0] if isinstance(first, h5py.Group) else first.shape[0]
    return cols, n


def audit_one(name, target):
    print(f"=== {name}")
    reader = None
    try:
        if target.startswith("http"):
            reader = RangeReader(target)
            print(f"  remote size : {reader.size / 1e9:.2f} GB")
            src = reader
        else:
            src = target

        with h5py.File(src, "r") as h:
            cols, n = obs_columns(h)
            groups = {"BIOLOGICAL": [], "TECHNICAL": [], "PERTURBATION": [], "OTHER": []}
            for c in cols:
                groups[classify(c)].append(c)

            print(f"  cells       : {n:,}" if n else "  cells       : unknown")
            print(f"  obs columns : {len(cols)}")
            for label in ("BIOLOGICAL", "TECHNICAL", "PERTURBATION", "OTHER"):
                if groups[label]:
                    print(f"    {label:13s}: {', '.join(groups[label])}")
            verdict = "YES" if groups["BIOLOGICAL"] else "NO"
            print(f"  >>> records biological replication: {verdict}")
    except Exception as exc:  # noqa: BLE001 - report and continue the audit
        print(f"  FAILED: {type(exc).__name__}: {exc}")
    finally:
        if reader is not None:
            print(f"  fetched     : {reader.n_bytes / 1e6:.1f} MB in {reader.n_req} requests")
            reader.close()
    print()


def main(args):
    if not args:
        print(__doc__)
        return 1
    for arg in args:
        if "=" not in arg:
            print(f"skipping {arg!r}: expected NAME=URL_OR_PATH")
            continue
        name, target = arg.split("=", 1)
        audit_one(name, target)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
