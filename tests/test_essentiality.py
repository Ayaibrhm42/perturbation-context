"""Tests for DepMap essentiality features, on tiny hand-built tables."""

import numpy as np
import pytest

from pertctx.essentiality import (
    ensembl_to_entrez,
    essentiality,
    line_models,
    load_gene_effect,
    transfer_features,
)


@pytest.fixture
def depmap(tmp_path):
    ge = tmp_path / "CRISPRGeneEffect.csv"
    ge.write_text(
        ",AAA (1),BBB (2),RENAMED (3)\n"
        "ACH-K,-1.0,0.0,-0.5\n"
        "ACH-R1,-0.2,-1.0,-0.1\n"
        "ACH-R2,-0.4,-0.6,-0.3\n"
        "ACH-X,-0.6,-0.2,-0.2\n"
    )
    gene = tmp_path / "Gene.csv"
    gene.write_text(
        "symbol,entrez_id,ensembl_gene_id\n"
        "AAA,1,ENSG_A\n"
        "BBB,2,ENSG_B\n"
        "NEWNAME,3,ENSG_C\n"  # symbol differs from the score header
        "NOSCREEN,9,ENSG_D\n"  # in the gene table, never screened
        "NOENS,4,\n"
    )
    model = tmp_path / "Model.csv"
    model.write_text(
        "ModelID,StrippedCellLineName\n"
        "ACH-K,K562\n"
        "ACH-R1,RPE1SS6\n"
        "ACH-R2,RPE1SS48\n"
        "ACH-R3,RPE1SS111\n"  # an RPE1 clone with no CRISPR screen
        "ACH-X,OTHER\n"
    )
    return ge, gene, model


def test_headers_parse_to_entrez_ids(depmap):
    assert list(load_gene_effect(depmap[0]).columns) == [1, 2, 3]


def test_mapping_skips_genes_without_ensembl(depmap):
    e2z = ensembl_to_entrez(depmap[1])
    assert e2z == {"ENSG_A": 1, "ENSG_B": 2, "ENSG_C": 3, "ENSG_D": 9}


def test_matching_by_entrez_survives_a_renamed_symbol(depmap):
    ge, e2z = load_gene_effect(depmap[0]), ensembl_to_entrez(depmap[1])
    assert essentiality(["ENSG_C"], ge, e2z, ["ACH-K"])[0] == pytest.approx(-0.5)


def test_rpe1_uses_every_screened_clone_and_only_those(depmap):
    ge = load_gene_effect(depmap[0])
    assert line_models(depmap[2], ge, "RPE1") == ["ACH-R1", "ACH-R2"]
    assert line_models(depmap[2], ge, "k562") == ["ACH-K"]


def test_unknown_line_raises(depmap):
    ge = load_gene_effect(depmap[0])
    with pytest.raises(KeyError):
        line_models(depmap[2], ge, "HELA")


def test_clones_are_averaged(depmap):
    ge, e2z = load_gene_effect(depmap[0]), ensembl_to_entrez(depmap[1])
    got = essentiality(["ENSG_A", "ENSG_B"], ge, e2z, ["ACH-R1", "ACH-R2"])
    assert got == pytest.approx([-0.3, -0.8])


def test_missing_targets_are_nan_not_zero(depmap):
    """Zero would claim 'not essential'; the truth is 'unknown'."""
    ge, e2z = load_gene_effect(depmap[0]), ensembl_to_entrez(depmap[1])
    got = essentiality(["ENSG_D", "ENSG_UNKNOWN"], ge, e2z, ["ACH-K"])
    assert np.isnan(got).all()


def test_all_line_mean_uses_every_line(depmap):
    ge, e2z = load_gene_effect(depmap[0]), ensembl_to_entrez(depmap[1])
    assert essentiality(["ENSG_A"], ge, e2z)[0] == pytest.approx(-0.55)


def test_transfer_features_columns(depmap):
    feats, names, models = transfer_features(["ENSG_A", "ENSG_D"], "K562", "RPE1", *depmap)
    assert names == ["chronos_src", "chronos_tgt", "chronos_tgt_minus_src", "chronos_all_lines"]
    assert feats[0] == pytest.approx([-1.0, -0.3, 0.7, -0.55])
    assert np.isnan(feats[1]).all()
    assert models == {"K562": ["ACH-K"], "RPE1": ["ACH-R1", "ACH-R2"]}
