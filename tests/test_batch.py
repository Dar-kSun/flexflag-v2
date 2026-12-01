"""`flexflag batch` and `flexflag annotate`, offline.

AlphaFold DB is replaced by a synthetic pLDDT profile per accession, so these tests
exercise the whole path -- target parsing, ranking, actions, the cost line, pocket
provenance, HTML/CSV/JSON output -- without a network and without pinning anything to
the real database. Every pocket is supplied, so no pocket search runs either.
"""

import csv
import json
import re
from pathlib import Path

import numpy as np
import pytest
from typer.testing import CliRunner

import flexflag.data.alphafold as alphafold
from flexflag.batch import (
    DEFAULT_COST_UNIT,
    Target,
    assess_all,
    budget,
    read_targets,
    summary_lines,
    target_from_token,
)
from flexflag.check import RULE
from flexflag.cli import app
from flexflag.report import LIMITS, POSITION

FIX = Path(__file__).parent / "fixtures"

# The genuine accessors, kept before the offline fixture replaces them.
_real_plddt = alphafold.plddt
_real_entry_info = alphafold.entry_info

# Pocket pLDDT wanted per band, from rule.json's edges [91.8, 94.6, 96.4, 97.9].
BAND_PLDDT = [85.0, 93.0, 95.5, 97.0, 99.0]
POCKET = "1-10"


def profile(value: float, length: int = 60) -> np.ndarray:
    """A pLDDT profile whose first 10 residues average `value`."""
    out = np.full(length, 80.0)
    out[:10] = value
    return out


def accession(i: int) -> str:
    return f"P{i:05d}"


def plddt_for(uniprot: str) -> np.ndarray:
    """Cycle the five bands across a list of accessions, deterministically."""
    return profile(BAND_PLDDT[int(uniprot[1:]) % len(BAND_PLDDT)])


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setattr(alphafold, "plddt", plddt_for)
    monkeypatch.setattr(
        alphafold,
        "entry_info",
        lambda u: {"sequence": "A" * 60, "description": f"test protein {u}", "af_version": 6},
    )
    # Any attempt to reach the PDB is a test failure, not a slow test.
    import flexflag.data.rcsb as rcsb

    monkeypatch.setattr(
        rcsb, "entries_for_uniprot", lambda *a, **k: pytest.fail("batch went to the network")
    )


def run(*args):
    out = CliRunner().invoke(app, [str(a) for a in args])
    assert out.exit_code == 0, out.output
    return out.output


# ------------------------------------------------------------------ reading a list


def test_accession_and_structure_tokens_are_told_apart():
    assert target_from_token("P24941").uniprot == "P24941"
    assert target_from_token("P24941").structure is None
    assert target_from_token("model.cif").structure == "model.cif"
    assert target_from_token("model.cif").uniprot is None


@pytest.mark.parametrize(
    ("name", "text"),
    [
        ("targets.csv", "uniprot,residues\nP00001,1-10\nP00002,1-10\n"),
        ("targets.tsv", "uniprot\tresidues\nP00001\t1-10\nP00002\t1-10\n"),
        ("targets.txt", "# a comment\nP00001\n\nP00002\n"),
        ("targets.json", '[{"uniprot": "P00001"}, {"uniprot": "P00002"}]'),
        ("plain.json", '["P00001", "P00002"]'),
    ],
)
def test_every_accepted_input_shape_reads_the_same_two_targets(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    targets, _, _ = read_targets(path)
    assert [t.uniprot for t in targets] == ["P00001", "P00002"]
    assert [t.order for t in targets] == [0, 1]


def test_extra_columns_are_carried_through(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("uniprot,priority,assay\nP00001,high,SPR\n", encoding="utf-8")
    targets, delimiter, header = read_targets(path)
    assert delimiter == "," and header == ["uniprot", "priority", "assay"]
    assert targets[0].extra["assay"] == "SPR"


def test_a_table_with_no_recognisable_column_is_an_error(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("protein,notes\nfoo,bar\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no column named"):
        read_targets(path)


# ------------------------------------------------------------- ranking and actions


def table(tmp_path, accessions, *extra):
    """Run `batch` over these accessions and return (ranked CSV rows, stdout)."""
    listing = tmp_path / "targets.csv"
    listing.write_text(
        "uniprot,residues\n" + "".join(f"{a},{POCKET}\n" for a in accessions), encoding="utf-8"
    )
    out = tmp_path / "r.csv"
    output = run("batch", listing, "-o", tmp_path / "r.html", "--csv", out, "--quiet", *extra)
    with out.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh)), output


def test_rows_are_ranked_riskiest_first(tmp_path):
    rows, _ = table(tmp_path, [accession(i) for i in range(5)])
    plddts = [float(r["pocket_plddt"]) for r in rows]
    assert plddts == sorted(plddts)
    assert [int(r["rank"]) for r in rows] == [1, 2, 3, 4, 5]
    assert [r["verdict"] for r in rows] == ["HIGHEST", "ELEVATED", "MODERATE", "LOW", "LOWEST"]


def test_every_row_carries_an_action(tmp_path):
    rows, _ = table(tmp_path, [accession(i) for i in range(5)])
    assert all(r["recommended_action"] for r in rows)
    # Default cut is the two riskiest bands; band 3 is the watch case.
    assert rows[0]["recommended_action"] == "sample conformations before docking"
    assert rows[1]["recommended_action"] == "sample conformations before docking"
    assert "ensemble only if this target is a priority" in rows[2]["recommended_action"]
    assert rows[4]["recommended_action"] == "dock the single frame"
    assert [r["flagged_for_ensemble"] for r in rows] == ["true", "true", "false", "false", "false"]


def test_the_band_cut_is_a_policy_the_caller_sets(tmp_path):
    rows, _ = table(tmp_path, [accession(i) for i in range(5)], "--ensemble-bands", "1")
    assert [r["flagged_for_ensemble"] for r in rows] == [
        "true",
        "false",
        "false",
        "false",
        "false",
    ]


def test_band_rates_come_from_the_frozen_rule(tmp_path):
    rows, _ = table(tmp_path, [accession(i) for i in range(5)])
    for row in rows:
        band = int(row["band"]) - 1
        assert float(row["band_rate_external"]) == pytest.approx(
            RULE["bands"]["external"][band]["frac_gt_2A"], abs=5e-4
        )


# -------------------------------------------------------------------- the cost line


def test_cost_line_states_the_default_assumption_inline(tmp_path):
    _, output = table(tmp_path, [accession(i) for i in range(5)])
    compute = next(ln for ln in output.splitlines() if ln.startswith("Compute:"))
    assert "ensemble runs" in compute
    assert "estimate, not a measurement" in compute
    assert "the documented default" in compute
    assert "--cost-per-ensemble" in compute


def test_a_user_supplied_unit_cost_is_used_and_labelled_as_theirs(tmp_path):
    _, output = table(
        tmp_path,
        [accession(i) for i in range(5)],
        "--cost-per-ensemble",
        "120",
        "--cost-unit",
        "GPU-hours",
    )
    compute = next(ln for ln in output.splitlines() if ln.startswith("Compute:"))
    assert "240 GPU-hours instead of 600 GPU-hours" in compute  # 2 of 5 flagged
    assert "120 GPU-hours per target (your figure" in compute
    assert "estimate, not a measurement" in compute


def test_the_aggregate_line_counts_targets_and_names_the_cut(tmp_path):
    _, output = table(tmp_path, [accession(i) for i in range(5)])
    assert "5 targets" in output
    assert "2 flagged for ensemble sampling (bands 1-2 (highest / elevated))" in output
    assert "3 to dock as a single frame" in output


def test_no_saving_is_not_dressed_up_as_one(tmp_path):
    _, output = table(tmp_path, [accession(0), accession(1)], "--ensemble-bands", "5")
    compute = next(ln for ln in output.splitlines() if ln.startswith("Compute:"))
    assert "the same as running everything" in compute
    assert "100%" not in compute


def test_a_list_nothing_could_be_flagged_on_claims_no_saving(tmp_path):
    listing = tmp_path / "t.txt"
    listing.write_text("P00001\nP00002\n", encoding="utf-8")
    output = run("batch", listing, "-o", tmp_path / "r.html", "--pocket-mode", "none", "--quiet")
    compute = next(ln for ln in output.splitlines() if ln.startswith("Compute:"))
    assert "no target on this list could be flagged" in compute
    assert "%" not in compute


def test_budget_counts_add_up():
    targets = [
        Target(key=accession(i), uniprot=accession(i), residues=list(range(1, 11)))
        for i in range(5)
    ]
    rows = assess_all(targets, workers=2)
    bud = budget(rows)
    assert bud.n_total == 5
    assert bud.n_flagged + bud.n_unflagged + bud.n_failed == bud.n_total
    assert bud.unit == DEFAULT_COST_UNIT and bud.default_cost is True
    assert "budget policy" in " ".join(summary_lines(rows, bud, 2))


# ----------------------------------------------------------------- pocket provenance


def test_a_supplied_pocket_is_marked_supplied(tmp_path):
    rows, output = table(tmp_path, [accession(0)])
    assert rows[0]["pocket_detected"] == "false"
    assert rows[0]["pocket_source"] == "supplied"
    assert "detected rather than supplied" not in output


def test_a_detected_pocket_is_marked_detected_per_row_and_in_the_summary(tmp_path, monkeypatch):
    import flexflag.batch as batch
    from flexflag.pockets import Pocket

    made_up = Pocket(list(range(1, 11)), "detected: made up", True)
    monkeypatch.setattr(batch, "detect", lambda u, mode="auto": made_up)
    listing = tmp_path / "t.txt"
    listing.write_text(f"{accession(0)}\n{accession(1)}\n", encoding="utf-8")
    out = tmp_path / "r.csv"
    output = run("batch", listing, "-o", tmp_path / "r.html", "--csv", out, "--quiet")
    with out.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert all(r["pocket_detected"] == "true" for r in rows)
    assert all(r["pocket_source"] == "detected: made up" for r in rows)
    assert "2 of 2 were detected rather than supplied" in output
    assert "a different pocket definition gives a different verdict" in output.lower()


# ------------------------------------------------------------------------- the output


def test_honesty_lines_are_on_every_run(tmp_path):
    _, output = table(tmp_path, [accession(0)])
    assert "does not predict the other conformation" in output
    assert "not part of the validated rule" in output


def test_html_is_one_self_contained_file(tmp_path):
    accessions = [accession(i) for i in range(5)]
    table(tmp_path, accessions)
    page = (tmp_path / "r.html").read_text(encoding="utf-8")
    assert page.startswith("<!doctype html>")
    assert not re.search(r'(src|href)\s*=\s*"[^"]*//', page)  # nothing fetched from anywhere
    assert "<script" not in page
    assert POSITION in page
    for limit in LIMITS:
        assert limit.split(".")[0] in page
    for acc in accessions:
        assert acc in page


def test_json_carries_the_assumptions_with_the_numbers(tmp_path):
    listing = tmp_path / "t.csv"
    listing.write_text(f"uniprot,residues\n{accession(0)},{POCKET}\n", encoding="utf-8")
    out = tmp_path / "r.json"
    run("batch", listing, "-o", tmp_path / "r.html", "--json", out, "--quiet")
    doc = json.loads(out.read_text(encoding="utf-8"))
    assert doc["meta"]["rule_frozen"] is True
    assert doc["meta"]["position"] == POSITION
    assert "estimate, not a measurement" in doc["meta"]["cost_assumption"]
    assert "not part of the rule" in doc["meta"]["ensemble_bands_note"]
    assert doc["meta"]["limits"] == LIMITS
    assert doc["targets"][0]["pocket_residues"] == list(range(1, 11))


def test_annotate_returns_the_table_in_the_callers_order(tmp_path):
    listing = tmp_path / "t.csv"
    order = [accession(4), accession(0), accession(2)]  # lowest risk first on purpose
    listing.write_text(
        "uniprot,priority,residues\n" + "".join(f"{a},high,{POCKET}\n" for a in order),
        encoding="utf-8",
    )
    run("annotate", listing, "--quiet")
    with (tmp_path / "t.flexflag.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert [r["uniprot"] for r in rows] == order  # input order, not risk order
    assert [r["flexflag_rank"] for r in rows] == ["3", "1", "2"]  # ranking kept as a column
    assert [r["priority"] for r in rows] == ["high"] * 3  # nothing removed
    assert all(r["flexflag_action"] for r in rows)
    assert all("not a conformation" in r["flexflag_note"] for r in rows)


# --------------------------------------------------------------------- at scale


def test_one_invocation_over_more_than_a_hundred_accessions(tmp_path):
    accessions = [accession(i) for i in range(1, 121)]
    listing = tmp_path / "many.csv"
    listing.write_text(
        "uniprot,residues\n" + "".join(f"{a},{POCKET}\n" for a in accessions), encoding="utf-8"
    )
    out, page = tmp_path / "many.out.csv", tmp_path / "many.html"
    output = run("batch", listing, "-o", page, "--csv", out, "--quiet", "--workers", "8")
    with out.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 120
    assert all(r["recommended_action"] for r in rows)
    assert all(r["verdict"] for r in rows)
    assert "120 targets" in output
    assert page.exists()
    assert page.read_text(encoding="utf-8").count("<tr>") == 121  # 120 rows + the header row


def test_one_broken_target_does_not_lose_the_rest(tmp_path, monkeypatch):
    """A screen of 100 targets must not be thrown away because one of them failed."""
    import requests

    import flexflag.batch as batch

    real = batch.check_one

    def flaky(uniprot, *a, **k):
        if uniprot == accession(2):
            raise requests.HTTPError("429 Client Error: Too Many Requests")
        return real(uniprot, *a, **k)

    monkeypatch.setattr(batch, "check_one", flaky)
    rows, output = table(tmp_path, [accession(i) for i in range(5)])
    assert len(rows) == 5
    broken = next(r for r in rows if r["target"] == accession(2))
    assert broken["verdict"] == "not checked"
    assert "HTTPError" in broken["error"]  # the row says what went wrong
    assert broken["recommended_action"]  # still has an action: supply a pocket
    assert sum(bool(r["band"]) for r in rows) == 4  # the other four are scored
    assert "1 could not be flagged" in output


def test_a_table_of_accessions_and_structures_uses_the_given_structure(tmp_path, monkeypatch):
    """`uniprot,pdb` is a common pipeline table: the pocket comes from the structure."""
    import flexflag.data.alphafold as af

    # The real committed AlphaFold DB fixtures, so the UniProt numbering lines up.
    monkeypatch.setattr(af, "fetch", lambda url, subdir, name, retries=3: FIX / "afdb" / name)
    monkeypatch.setattr(af, "plddt", _real_plddt)
    monkeypatch.setattr(af, "entry_info", _real_entry_info)
    listing = tmp_path / "t.csv"
    listing.write_text(f"uniprot,pdb\nP69441,{FIX / '1ake_A.cif'}\n", encoding="utf-8")
    out = tmp_path / "r.csv"
    run("batch", listing, "-o", tmp_path / "r.html", "--csv", out, "--quiet")
    with out.open(encoding="utf-8") as fh:
        row = next(iter(csv.DictReader(fh)))
    assert row["pocket_detected"] == "false"
    assert "AP5 in 1ake_A chain A" in row["pocket_source"]
    assert row["verdict"] == "MODERATE"  # the adenylate kinase blind spot, as documented
