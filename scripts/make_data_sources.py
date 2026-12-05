"""Regenerate configs/data_sources.yaml from each source's live API / checksum file.

Usage:  python scripts/make_data_sources.py

If any source cannot be reached after retries, the script exits with an error
and leaves the existing manifest untouched, so a partial manifest is never written.
"""

import hashlib
import json
import sys
import time
import urllib.request
from pathlib import Path

UA = {"User-Agent": "pertctx-data-manifest/0.0.1"}


def _open(req, attempts=4):
    for i in range(attempts):
        try:
            return urllib.request.urlopen(req, timeout=60)
        except OSError as err:
            if i == attempts - 1:
                raise
            print(f"retrying {req.full_url} ({err})", file=sys.stderr)
            time.sleep(15 * (i + 1))


def get(url):
    return _open(urllib.request.Request(url, headers=UA)).read().decode()


out = []

fig = json.loads(get("https://api.figshare.com/v2/articles/20029387"))
want = {
    "K562_essential_raw_singlecell_01.h5ad": "replogle2022_k562_essential_raw_singlecell",
    "rpe1_raw_singlecell_01.h5ad": "replogle2022_rpe1_raw_singlecell",
    "K562_essential_raw_bulk_01.h5ad": "replogle2022_k562_essential_raw_bulk",
    "rpe1_raw_bulk_01.h5ad": "replogle2022_rpe1_raw_bulk",
}
for f in fig["files"]:
    if f["name"] not in want:
        continue
    key = want[f["name"]]
    md5 = f["computed_md5"] or f["supplied_md5"]
    note = (
        ""
        if f["computed_md5"]
        else (
            "\n  # figshare reports no computed MD5 for this file; "
            "md5 is the authors' supplied value"
        )
    )
    out.append(f"""{key}:{note}
  url: {f["download_url"]}
  filename: replogle2022/{f["name"]}
  size_bytes: {f["size"]}
  md5: "{md5}"
  source: figshare article 20029387 (doi:{fig["doi"]}), {fig["license"]["name"]}
  citation: Replogle et al. 2022, Cell 185(14):2559-2575""")

NORMAN_CITATION = (
    "Norman et al. 2019, Science 365(6455):786-793; "
    "processed by Roohani et al. 2024, Nat Biotechnol (GEARS)"
)
dv = json.loads(get("https://dataverse.harvard.edu/api/files/6154020"))["data"]["dataFile"]
out.append(f"""norman2019_gears:
  # GEARS-processed Norman 2019 (log-normalised, not raw counts); unzip after download
  url: https://dataverse.harvard.edu/api/access/datafile/6154020
  filename: norman2019/{dv["filename"]}
  size_bytes: {dv["filesize"]}
  md5: "{dv["md5"]}"
  source: Harvard Dataverse file 6154020 (GEARS data release)
  citation: {NORMAN_CITATION}""")

# Nadig's HepG2 and Jurkat CRISPRi screens, via scPerturb's harmonised release.
# These are single-cell files, not pseudobulk like Replogle's -- scripts that
# use them pseudobulk first. They are the third and fourth cell lines, which is
# what lets "cell-line specific" be separated from "RPE1 is unusual".
NADIG_CITATION = (
    "Nadig, Replogle, Pogson et al. 2025, Nat Genet (doi:10.1038/s41588-025-02169-3); "
    "harmonised by Peidli et al. 2024, Nat Methods (scPerturb)"
)
zen = json.loads(get("https://zenodo.org/api/records/13350497"))
zen_files = {f["key"]: f for f in zen["files"]}
for fname, key, line in [
    ("NadigOConner2024_hepg2.h5ad", "nadig2025_hepg2_singlecell", "HepG2"),
    ("NadigOConner2024_jurkat.h5ad", "nadig2025_jurkat_singlecell", "Jurkat"),
]:
    f = zen_files[fname]
    algo, _, digest = f["checksum"].partition(":")
    if algo != "md5":
        raise SystemExit(f"zenodo gave a {algo} checksum for {fname}, expected md5")
    out.append(f"""{key}:
  # {line} CRISPRi, single-cell counts (scPerturb harmonised)
  url: https://zenodo.org/records/13350497/files/{fname}?download=1
  filename: nadig2025/{fname}
  size_bytes: {f["size"]}
  md5: "{digest}"
  source: Zenodo record 13350497 (doi:{zen["doi"]}), {zen["metadata"]["license"]["id"]}
  citation: {NADIG_CITATION}""")

base = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/"
name = "gencode.v44.basic.annotation.gtf.gz"
md5 = [ln.split()[0] for ln in get(base + "MD5SUMS").splitlines() if ln.endswith(name)][0]
size = _open(urllib.request.Request(base + name, method="HEAD", headers=UA)).headers[
    "Content-Length"
]
out.append(f"""gencode_v44_basic_gtf:
  url: {base}{name}
  filename: gencode/{name}
  size_bytes: {size}
  md5: "{md5}"
  source: GENCODE release 44 via EMBL-EBI FTP (MD5 from the release's MD5SUMS file)
  citation: Frankish et al. 2023, Nucleic Acids Res 51(D1):D942-D949""")

# DepMap 24Q4: the latest release on figshare. Newer releases are only on the
# DepMap portal, which blocks automated downloads.
dm = json.loads(get("https://api.figshare.com/v2/articles/27993248"))
dm_files = {f["name"]: f for f in dm["files"]}
for fname, key, note in [
    ("CRISPRGeneEffect.csv", "depmap_24q4_crispr_gene_effect", "Chronos gene effect scores"),
    ("Model.csv", "depmap_24q4_model", "cell line metadata (maps ACH- IDs to names)"),
    (
        "Gene.csv",
        "depmap_24q4_gene",
        "gene table (Ensembl -> Entrez ids in score headers)",
    ),
    # Cell-level context layers (docs/data-survey.md)
    (
        "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        "depmap_24q4_expression",
        "baseline expression, log2(TPM+1), protein-coding genes",
    ),
    ("OmicsCNGene.csv", "depmap_24q4_copy_number", "gene-level relative copy number"),
    (
        "OmicsSomaticMutationsMatrixDamaging.csv",
        "depmap_24q4_damaging_mutations",
        "damaging somatic mutations, gene x model matrix",
    ),
    ("OmicsProfiles.csv", "depmap_24q4_omics_profiles", "omics profile -> model ids"),
    (
        "OmicsDefaultModelProfiles.csv",
        "depmap_24q4_default_profiles",
        "default omics profile per model",
    ),
]:
    f = dm_files[fname]
    out.append(f"""{key}:
  # {note}
  url: {f["download_url"]}
  filename: depmap_24q4/{fname}
  size_bytes: {f["size"]}
  md5: "{f["computed_md5"] or f["supplied_md5"]}"
  source: figshare article 27993248 (doi:{dm["doi"]}), {dm["license"]["name"]}
  citation: {dm["title"]}, Broad Institute DepMap (doi:{dm["doi"]})""")

# EMBL-EBI Complex Portal, a dated release rather than "current", which moves.
# The release publishes SHA256 sums, not MD5: the file is fetched once, checked
# against the release's own SHA256, and its MD5 recorded for the downloader.
CP_RELEASE = "2026-11-20"
CP_BASE = f"https://ftp.ebi.ac.uk/pub/databases/intact/complex/{CP_RELEASE}"
CP_FILE = "complextab/9606.tsv"
sums = dict(
    reversed(line.split(None, 1)) for line in get(f"{CP_BASE}/SHA256SUMS").splitlines() if line
)
cp_bytes = _open(urllib.request.Request(f"{CP_BASE}/{CP_FILE}", headers=UA)).read()
if hashlib.sha256(cp_bytes).hexdigest() != sums[CP_FILE].strip():
    raise SystemExit(f"Complex Portal {CP_FILE}: SHA256 does not match the release's SHA256SUMS")
out.append(f"""complex_portal_human:
  # curated human protein complexes; MD5 computed after verifying the release SHA256
  url: {CP_BASE}/{CP_FILE}
  filename: complex_portal_{CP_RELEASE}/9606.tsv
  size_bytes: {len(cp_bytes)}
  md5: "{hashlib.md5(cp_bytes, usedforsecurity=False).hexdigest()}"
  source: EMBL-EBI Complex Portal release {CP_RELEASE} (sha256 {sums[CP_FILE].strip()})
  # licence not stated in the release folder or readable from the site; check before redistributing
  citation: Balu et al. 2025, Nucleic Acids Res 53(D1):D644-D650 (doi:10.1093/nar/gkae1085)""")

# Horlbeck et al. 2016 (eLife), K562 CRISPRi gene growth phenotypes: the
# same-stock test (docs/predictions-same-stock.md). eLife publishes no MD5;
# its CDN is S3, whose ETag for a single-part object is the MD5.
HORLBECK_WHAT = "gene growth phenotypes, hCRISPRi-v2, K562"
el = json.loads(get("https://api.elifesciences.org/articles/19760"))
supp8 = [f for f in el["additionalFiles"] if f["label"] == "Supplementary file 8"][0]
head = _open(urllib.request.Request(supp8["uri"], method="HEAD", headers=UA)).headers
etag = head["ETag"].strip('"')
if len(etag) != 32 or "-" in etag:
    raise SystemExit(f"eLife {supp8['filename']}: ETag {etag} is not a plain MD5")
out.append(f"""horlbeck2016_k562_crispri_gene_growth:
  # MD5 is the S3 ETag the eLife CDN serves for this single-part object
  url: {supp8["uri"]}
  filename: horlbeck2016/{supp8["filename"]}
  size_bytes: {head["Content-Length"]}
  md5: "{etag}"
  source: eLife 5:e19760, supplementary file 8 ({HORLBECK_WHAT}), {el["copyright"]["license"]}
  citation: Horlbeck et al. 2016, eLife 5:e19760, doi:{el["doi"]}""")

# ENCODE in situ / intact Hi-C genome compartments (bigWig, GRCh38), one or two
# candidates per line; the audit (docs/data-quality.md) picks which is used.
# Size and MD5 come from each file's ENCODE record.
ENCODE_COMPARTMENTS = {
    "K562": ["ENCFF699RSL", "ENCFF749YOA"],
    "RPE1": ["ENCFF598XQI"],
    "HepG2": ["ENCFF913RLG", "ENCFF362IUE", "ENCFF341PPU"],
    "Jurkat": ["ENCFF646WUV", "ENCFF913PKW"],
    "HCT116": ["ENCFF347IRJ"],
}
for line, accessions in ENCODE_COMPARTMENTS.items():
    for acc in accessions:
        f = json.loads(get(f"https://www.encodeproject.org/files/{acc}/?format=json"))
        exp = json.loads(get(f"https://www.encodeproject.org{f['dataset']}?format=json"))
        if f["status"] != "released" or f["assembly"] != "GRCh38":
            raise SystemExit(f"ENCODE {acc}: status {f['status']}, assembly {f['assembly']}")
        out.append(f"""encode_compartments_{line.lower()}_{acc.lower()}:
  # {line}: {exp["assay_title"]}, {exp["biosample_summary"]}
  url: https://www.encodeproject.org{f["href"]}
  filename: encode/compartments/{acc}.bigWig
  size_bytes: {f["file_size"]}
  md5: "{f["md5sum"]}"
  source: ENCODE {f["dataset"].strip("/").split("/")[-1]} / {acc}, ENCODE data use policy
  citation: ENCODE Project Consortium, Nature 583:699-710 (2020), doi:10.1038/s41586-020-2493-4""")

header = """# Every external data file the project downloads.
#
# Generated from each source's own API / checksum file, never typed by hand.
# `pertctx data download <name>` saves a file to <data_dir>/raw/<filename>
# and rejects it unless its size and MD5 match the values below.
"""
target = Path(__file__).resolve().parents[1] / "configs" / "data_sources.yaml"
tmp = target.with_suffix(".yaml.tmp")
tmp.write_text(header + "\n" + "\n\n".join(out) + "\n")
tmp.replace(target)  # atomic: only reached if every source succeeded
print(f"wrote {len(out)} sources to {target}", file=sys.stderr)
