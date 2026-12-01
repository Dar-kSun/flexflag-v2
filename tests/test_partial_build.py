"""A dataset build must not quietly succeed on a partial download.

The build scripts write every exclusion to dropped.csv with a reason, and a failed
download used to sit there next to the documented scientific criteria. A rate-limited
run therefore looked successful: it wrote a smaller dataset, every later step re-fitted
on it, and 07_export_rule.py overwrote the published rule with no error raised. One
throttled rebuild kept 563 of 916 discovery pairs.
"""

import pytest

from flexflag.evaluate import refuse_on_network_drops

FILTERED = [
    {"uniprot": "P00001", "reason": "APObind TM-score < 0.5"},
    {"uniprot": "P00002", "reason": "no small-molecule ligand (peptide ligands are out of scope)"},
    {"uniprot": "P00003", "reason": "identity < 0.9"},
]
THROTTLED = {
    "uniprot": "P00004",
    "reason": "error: 429 Client Error: Too Many Requests for url: https://example/x.cif",
}


def test_a_build_that_only_applied_its_filters_is_accepted():
    refuse_on_network_drops(FILTERED, "discovery")  # must not raise


def test_no_exclusions_at_all_is_accepted():
    refuse_on_network_drops([], "discovery")


def test_a_single_download_failure_stops_the_build():
    with pytest.raises(SystemExit) as excinfo:
        refuse_on_network_drops([*FILTERED, THROTTLED], "discovery")
    message = str(excinfo.value)
    assert "refusing to write a partial discovery dataset" in message
    assert "1 of 4 exclusions are download failures" in message
    assert "429" in message  # the reason, so the cause is obvious
    assert "fewer --workers" in message  # and what to do about it
    assert "--allow-network-drops" in message  # and the deliberate override


def test_the_override_lets_a_partial_build_through_but_says_so(capsys):
    refuse_on_network_drops([*FILTERED, THROTTLED], "external", allow=True)
    out = capsys.readouterr().out
    assert "1 external proteins were dropped because a download failed" in out
    assert "will not match the published ones" in out


def test_the_commonest_failures_are_named():
    dropped = [dict(THROTTLED, uniprot=f"P{i:05d}") for i in range(7)]
    with pytest.raises(SystemExit) as excinfo:
        refuse_on_network_drops(dropped, "discovery")
    assert "7 x error: 429" in str(excinfo.value)


def test_a_reason_that_merely_mentions_an_error_is_still_a_filter():
    """Only the `error: ` prefix the scripts write counts as a network failure."""
    dropped = [{"uniprot": "P1", "reason": "no candidate pair could be labelled (no error)"}]
    refuse_on_network_drops(dropped, "discovery")  # must not raise


def test_rows_without_a_reason_do_not_crash_the_guard():
    refuse_on_network_drops([{"uniprot": "P1"}], "discovery")


# ------------------------------------------------- caches derived from the dataset


def dataset(accessions):
    import pandas as pd

    return pd.DataFrame({"uniprot": list(accessions), "sequence": ["ACDEFGHIKL"] * len(accessions)})


def test_a_cached_clustering_that_covers_the_dataset_is_reused(tmp_path, monkeypatch):
    import flexflag.evaluate as ev

    path = tmp_path / "clusters.csv"
    path.write_text("uniprot,cluster\nP1,c1\nP2,c2\nP3,c3\n", encoding="utf-8")
    monkeypatch.setattr(ev, "cluster", lambda *a: pytest.fail("should not have re-clustered"))
    got = ev.clusters_table(dataset(["P1", "P2"]), path)
    assert got.to_dict() == {"P1": "c1", "P2": "c2"}


def test_a_cached_clustering_that_misses_a_protein_is_rebuilt(tmp_path, monkeypatch):
    """The rebuild bug, pinned.

    Both datasets are built from live databases, so the protein list moves between
    runs: one rebuild grew the external set from 833 to 842. The cached clustering
    still covered only the old 833, and reading it with `.loc` on the new list ended
    `08_robustness.py` in a KeyError after an hour of work. Coverage, not mere
    existence, has to decide whether the cache can be used.
    """
    import pandas as pd

    import flexflag.evaluate as ev

    path = tmp_path / "clusters.csv"
    path.write_text("uniprot,cluster\nP1,c1\nP2,c2\n", encoding="utf-8")
    calls = []

    def fake_cluster(accessions, sequences):
        calls.append(list(accessions))
        return pd.Series(
            {a: f"new{i}" for i, a in enumerate(accessions)}, name="cluster"
        ).rename_axis("uniprot")

    monkeypatch.setattr(ev, "cluster", fake_cluster)
    got = ev.clusters_table(dataset(["P1", "P2", "P3"]), path)  # P3 is new
    assert calls == [["P1", "P2", "P3"]]  # re-clustered over the whole dataset
    assert set(got.index) == {"P1", "P2", "P3"}
    # ... and the refreshed clustering is written back, covering the new protein.
    assert "P3" in path.read_text(encoding="utf-8")


def test_the_same_coverage_rule_guards_the_feature_cache(tmp_path, monkeypatch):
    import flexflag.evaluate as ev

    path = tmp_path / "features.csv"
    path.write_text("uniprot,a\nP1,1\nP2,2\n", encoding="utf-8")
    monkeypatch.setattr(ev, "compute_features", lambda u: {"a": 9})
    reused = ev.features_table(dataset(["P1"]), path)
    assert reused.a.tolist() == [1]
    rebuilt = ev.features_table(dataset(["P1", "P3"]), path)
    assert rebuilt.a.tolist() == [9, 9]
