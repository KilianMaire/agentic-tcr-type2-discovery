"""Tests du mapping orthologue. On vérifie surtout qu'on ne force rien."""
from src.germline import ortholog_map as om


def test_normalize_handles_mgi_and_alleles():
    assert om.normalize_gene("Trbv29") == "TRBV29"
    assert om.normalize_gene("TRBV29*01") == "TRBV29"
    assert om.normalize_gene("  trbv13-2 ") == "TRBV13-2"
    assert om.normalize_gene("") == ""
    assert om.normalize_gene(None) == ""


def test_gene_type():
    assert om.gene_type("TRBV29") == "TRBV"
    assert om.gene_type("TRAJ31") == "TRAJ"
    assert om.gene_type("foo") == ""


def test_divergent_mouse_gene_has_no_one_to_one():
    res = om.to_human("Trbv29")
    assert res.status == "no_one_to_one"
    assert res.target == ""


def test_divergent_mouse_gene_flagged_no_one_to_one():
    # exemple de gène V de souris sans orthologue humain 1:1
    assert om.ortholog_status("TRBV29", "mouse").status == "no_one_to_one"


def test_unknown_gene_is_unknown_not_guessed():
    res = om.to_human("TRBV99")
    assert res.status == "unknown"
    assert res.target == ""


def test_j_numbering_parallel_maps():
    res = om.to_human("TRBJ2-7")
    assert res.status == "mapped"
    assert res.target == "TRBJ2-7"
    assert res.confidence == "numbering"


def test_shared_ortholog_key_none_when_not_mappable():
    assert om.shared_ortholog_key("TRBV29", "mouse") is None
    assert om.shared_ortholog_key("TRBJ2-7", "mouse") is not None


def test_no_one_to_one_table_lists_divergent_gene():
    genes = {r["gene"] for r in om.no_one_to_one_table()}
    assert "TRBV29" in genes
