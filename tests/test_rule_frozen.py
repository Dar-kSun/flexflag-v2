"""The published rule is frozen. These are the numbers the README quotes.

Every result in this repo comes from one rule with two coefficients and four band
edges. Adding a batch mode, a pocket detector or anything else must not move them, so
they are pinned here. If a change makes this file fail, the change is wrong unless the
README, results/ and the version are all being reissued deliberately.
"""

import pytest

from flexflag.check import RULE

PINNED = {
    "threshold_A": 2.0,
    "intercept": 6.821383896561411,
    "coef_site_plddt": -0.09572703513444403,
    "band_edges": [91.8074, 94.58328, 96.44188, 97.94448],
    "n_apobind": 912,
    "n_external": 833,
}

# Observed fraction above the threshold per band, riskiest first.
EXTERNAL_RATES = [
    0.2357142857142857,
    0.18620689655172415,
    0.08982035928143713,
    0.028708133971291867,
    0.01744186046511628,
]
EXTERNAL_SIZES = [140, 145, 167, 209, 172]


@pytest.mark.parametrize(("key", "value"), PINNED.items())
def test_rule_coefficients_are_unchanged(key, value):
    assert RULE[key] == value


def test_band_rates_and_set_sizes_are_unchanged():
    external = RULE["bands"]["external"]
    assert [b["n"] for b in external] == EXTERNAL_SIZES
    assert sum(b["n"] for b in external) == RULE["n_external"]
    for band, rate in zip(external, EXTERNAL_RATES, strict=True):
        assert band["frac_gt_2A"] == pytest.approx(rate, abs=1e-12)


def test_the_headline_aurocs_are_unchanged():
    assert RULE["external_auroc_site_plddt"]["value"] == pytest.approx(0.762, abs=5e-4)
    assert RULE["external_auroc_protein_plddt"]["value"] == pytest.approx(0.440, abs=5e-4)


def test_risk_rises_as_pocket_plddt_falls():
    """The sign of the coefficient is the whole claim; pin it separately."""
    assert RULE["coef_site_plddt"] < 0


def test_the_bands_are_ordered_riskiest_first():
    rates = [b["frac_gt_2A"] for b in RULE["bands"]["external"]]
    assert rates == sorted(rates, reverse=True)
    assert RULE["band_edges"] == sorted(RULE["band_edges"])
