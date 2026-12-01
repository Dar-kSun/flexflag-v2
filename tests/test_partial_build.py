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
