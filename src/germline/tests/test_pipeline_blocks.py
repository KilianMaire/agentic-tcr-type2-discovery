"""Tests des briques data/usage/enrichment/convergence sur fixtures."""
import numpy as np
import pytest

from src.germline import data, usage, enrichment, convergence, lab_segments


@pytest.fixture(scope="module")
def tidy():
    df, report = data.load_paired_cells(source="fixture")
    return df, report


def test_load_drops_seumois_no_tcr_or_keeps_paired(tidy):
    df, report = tidy
    assert not df.empty
    # toutes les lignes retenues ont un TCR apparié
    assert df["has_paired_tcr"].astype(str).str.lower().isin({"true", "1"}).all()
    # report mentionne chaque dataset fixture
    assert any("appariées" in v for v in report.values())


def test_usage_freqs_sum_to_one_per_group(tidy):
    df, _ = tidy
    u = usage.usage_by_dataset(df, "TRBV")
    sums = u.groupby(["dataset_id", "species"])["freq"].sum()
    assert np.allclose(sums.values, 1.0)


def test_orthogroup_usage_excludes_unmappable(tidy):
    df, _ = tidy
    # TRBV29 n'a pas d'orthogroupe, ne doit pas apparaitre dans l'usage orthogroupe
    og = usage.usage_orthogroup(df, chain="beta", segment_kind="V")
    assert not og["og"].astype(str).str.contains("TRBV29").any()


def test_benjamini_hochberg_monotone_and_bounded():
    p = [0.001, 0.01, 0.2, 0.5, 0.9]
    q = enrichment.benjamini_hochberg(p)
    assert (q >= 0).all() and (q <= 1).all()
    assert (q[0] <= q[-1])


def test_enrichment_runs_per_dataset(tidy):
    df, _ = tidy
    res = enrichment.enrichment_per_dataset(
        df, "tcr_beta_v_norm", "condition", "allergic", "nonallergic", min_count=2
    )
    # structure attendue
    for col in ("dataset_id", "gene", "pvalue", "qvalue"):
        assert col in res.columns


def test_convergence_clusters_and_fallback(tidy):
    df, _ = tidy
    res = convergence.cluster_cdr3(df, chain="beta", threshold=0.25)
    assert res.method in {"tcrdist3", "levenshtein_norm"}
    assert res.summary is not None and not res.summary.empty
    assert {"is_convergent", "is_cross_dataset"}.issubset(res.summary.columns)


def test_shared_kmer_motifs_shape(tidy):
    df, _ = tidy
    m = convergence.shared_kmer_motifs(df, chain="beta", k=4, min_donors=2)
    for col in ("motif", "n_donors", "n_datasets"):
        assert col in m.columns


def test_segment_positioning(tidy):
    df, _ = tidy
    # segments d'intérêt génériques fournis par l'utilisateur (exemple)
    segs = lab_segments.make_segments([
        {"imgt": "TRBV29", "chain": "beta", "kind": "V", "species": "mouse",
         "note": "exemple segment V souris"},
    ])
    pos = lab_segments.position_in_usage(df, usage.usage_by_dataset, segments=segs)
    assert "imgt" in pos.columns
    # le segment fourni est présent dans les datasets souris fixtures
    trbv = pos[pos["imgt"] == "TRBV29"]
    assert trbv["present"].any()


def test_orthology_reports_no_one_to_one():
    segs = lab_segments.make_segments([
        {"imgt": "TRBV29", "chain": "beta", "kind": "V", "species": "mouse"},
    ])
    rows = lab_segments.lab_segment_orthology(segments=segs)
    statuses = {r["imgt"]: r["ortholog_status"] for r in rows}
    assert statuses["TRBV29"] == "no_one_to_one"
