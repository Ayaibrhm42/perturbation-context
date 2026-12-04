"""Tests for complex-aware grouping and splitting."""

import numpy as np

from pertctx.complexes import _accession, complex_groups, group_thirds, load_complexes


def test_accession_strips_stoichiometry_and_isoform():
    assert _accession("P84022(1)") == "P84022"
    assert _accession("P12345-2(0)") == "P12345"
    assert _accession("CHEBI:15422(0)") == "CHEBI:15422"


def test_complexes_map_uniprot_to_ensembl(tmp_path):
    gene = tmp_path / "Gene.csv"
    gene.write_text("symbol,ensembl_gene_id,uniprot_ids\nA,EA,P1\nB,EB,P2\nC,EC,P3|P3b\nD,ED,P4\n")
    tsv = tmp_path / "9606.tsv"
    tsv.write_text(
        "#Complex ac\tExpanded participant list\n"
        "CPX-1\tP1(1)|P2(1)\n"
        "CPX-2\tP3b-2(2)|CHEBI:1(0)\n"  # one protein after mapping: dropped
        "CPX-3\tP3(1)|P4(1)\n"
    )
    cx = load_complexes(tsv, gene)
    assert cx == {"CPX-1": {"EA", "EB"}, "CPX-3": {"EC", "ED"}}


def test_shared_subunit_links_two_complexes_into_one_group():
    cx = {"c1": {"A", "B"}, "c2": {"B", "C"}, "c3": {"D", "E"}}
    g = complex_groups(["A", "B", "C", "D", "E", "F"], cx)
    assert g[0] == g[1] == g[2]
    assert g[3] == g[4] != g[0]
    assert len({g[5], g[0], g[3]}) == 3  # F is alone


def test_genes_outside_the_targets_do_not_link_anything():
    cx = {"c1": {"A", "X"}, "c2": {"X", "B"}}  # X is not a target
    g = complex_groups(["A", "B"], cx)
    assert g[0] != g[1]


def test_thirds_never_split_a_group_and_cover_everything():
    groups = np.array([0] * 30 + list(range(1, 71)))
    parts = group_thirds(groups, np.random.default_rng(0))
    assert sorted(np.concatenate(parts)) == list(range(100))
    seen = [set(groups[p]) for p in parts]
    assert all(seen[i].isdisjoint(seen[j]) for i in range(3) for j in range(i + 1, 3))


def test_thirds_are_balanced():
    groups = np.array([0] * 30 + list(range(1, 71)))
    sizes = sorted(len(p) for p in group_thirds(groups, np.random.default_rng(1)))
    assert sizes[-1] - sizes[0] <= 1


def test_largest_group_is_not_always_in_the_first_part():
    groups = np.array([0] * 30 + list(range(1, 71)))
    where = {
        next(k for k, p in enumerate(group_thirds(groups, np.random.default_rng(s))) if 0 in p)
        for s in range(20)
    }
    assert len(where) > 1
