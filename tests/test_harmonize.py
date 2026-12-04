import math

import numpy as np
import pytest
from scipy.stats import fisher_exact

from capf.harmonize import (
    RecordView, fisher_strand, gq_from_pl, harmonize, phred_from_z, strand_odds_ratio,
)


def test_fisher_strand_matches_scipy_for_small_tables():
    p = fisher_exact([[10, 12], [8, 1]])[1]
    assert fisher_strand(10, 12, 8, 1) == pytest.approx(-10 * math.log10(p))


def test_fisher_strand_rescales_large_tables():
    # 1000 reads are scaled to a total of 200 (factor 5) before testing.
    large = fisher_strand(250, 250, 400, 100)
    assert large == pytest.approx(fisher_strand(50, 50, 80, 20), rel=1e-9)
    # Without rescaling the same proportions would be far more extreme.
    p_unscaled = fisher_exact([[250, 250], [400, 100]])[1]
    assert large < -10 * math.log10(p_unscaled)


def test_sor_is_zero_like_for_balanced_and_large_for_biased():
    balanced = strand_odds_ratio(20, 20, 10, 10)
    biased = strand_odds_ratio(20, 20, 19, 1)
    assert balanced < 1 and biased > balanced + 1


def test_sor_matches_gatk_formula():
    rf, rr, af, ar = (v + 1 for v in (30, 25, 12, 3))
    r = (rf * ar) / (rr * af)
    expected = math.log(r + 1 / r) + math.log(min(rf, rr) / max(rf, rr)) - math.log(min(af, ar) / max(af, ar))
    assert strand_odds_ratio(30, 25, 12, 3) == pytest.approx(expected)


def test_phred_from_z_is_symmetric_and_zero_at_zero():
    assert phred_from_z(0) == pytest.approx(0.0)
    assert phred_from_z(-2.5) == pytest.approx(phred_from_z(2.5))
    assert phred_from_z(1.96) == pytest.approx(-10 * math.log10(0.05), rel=1e-3)


def test_gq_from_pl():
    assert gq_from_pl([30, 0, 50]) == 30
    assert gq_from_pl([0, 200, 400]) == 99


def _rv(info=None, fmt=None, info_number=None, fmt_number=None, qual=50.0, gt=(0, 1)):
    return RecordView(qual=qual, info=info or {}, fmt=fmt or {},
                      info_number=info_number or {}, fmt_number=fmt_number or {}, gt=gt)


def test_same_evidence_gives_same_features_across_caller_encodings():
    """Core property: strand bias and VAF do not depend on the tag schema."""
    counts = (14, 11, 9, 1)  # ref fwd, ref rev, alt fwd, alt rev
    freebayes = _rv(
        info={"DP": 35, "SRF": 14, "SRR": 11, "SAF": (9,), "SAR": (1,), "RO": 25, "AO": (10,)},
        info_number={"DP": 1, "SRF": 1, "SRR": 1, "SAF": "A", "SAR": "A", "RO": 1, "AO": "A"},
    )
    bcftools = _rv(info={"DP": 35, "DP4": counts}, info_number={"DP": 1, "DP4": 4})
    gatk_sb = _rv(info={"DP": 35}, info_number={"DP": 1},
                  fmt={"SB": counts, "AD": (25, 10)}, fmt_number={"SB": 4, "AD": "R"})
    feats = [harmonize(rv)[0] for rv in (freebayes, bcftools, gatk_sb)]
    for name in ("FS", "SOR", "VAF", "QD", "DP"):
        values = [f[name] for f in feats]
        assert np.allclose(values, values[0]), (name, values)
    assert feats[0]["VAF"] == pytest.approx(10 / 35)


def test_multiallelic_per_allele_indexing():
    rv = _rv(fmt={"AD": (20, 5, 15)}, fmt_number={"AD": "R"}, gt=(1, 2))
    rv.alt_index = 1
    values, sources = harmonize(rv)
    assert values["VAF"] == pytest.approx(15 / 35)
    assert sources["VAF"] == "FORMAT/AD"


def test_missing_features_are_nan_with_no_source():
    values, sources = harmonize(_rv())
    assert math.isnan(values["FS"]) and sources["FS"] is None
    assert values["QUAL"] == 50.0
