import numpy as np
import pytest
from sklearn.metrics import roc_auc_score

from capf.audit import status
from capf.evaluation import confusion_metrics, threshold_at_sensitivity
from capf.stats import delong_paired, holm, mcnemar_exact


def test_delong_aucs_match_sklearn_and_identical_scores_give_p1():
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, 400)
    s1 = y + rng.normal(0, 1, 400)
    s2 = y + rng.normal(0, 2, 400)
    res = delong_paired(y, s1, s2)
    assert res["AUC1"] == pytest.approx(roc_auc_score(y, s1))
    assert res["AUC2"] == pytest.approx(roc_auc_score(y, s2))
    assert res["P"] < 0.05
    same = delong_paired(y, s1, s1)
    assert np.isnan(same["P"]) or same["P"] == pytest.approx(1.0)


def test_holm_matches_manual():
    adj = holm([0.01, 0.04, 0.03])
    assert adj == pytest.approx([0.03, 0.06, 0.06])


def test_mcnemar_exact():
    c1 = np.array([1] * 10 + [0] * 0 + [1] * 50, bool)
    c2 = np.array([0] * 10 + [1] * 0 + [1] * 50, bool)
    res = mcnemar_exact(c1, c2)
    assert res["ONLY_1_CORRECT"] == 10 and res["P"] < 0.01


def test_threshold_achieves_at_least_target_sensitivity():
    rng = np.random.default_rng(1)
    y = rng.integers(0, 2, 1000)
    s = rng.normal(size=1000) + y
    for target in (0.9, 0.99, 1.0):
        t = threshold_at_sensitivity(y, s, target)
        achieved = ((s >= t) & (y == 1)).sum() / y.sum()
        assert achieved >= target


def test_end_to_end_recall_counts_missed_variants():
    m = confusion_metrics(np.array([1, 1, 0, 0]), np.array([1, 0, 1, 0]), missed_by_caller=2)
    assert m["FILTER_RECALL"] == 0.5
    assert m["E2E_RECALL"] == 0.25
    assert m["PRECISION"] == 0.5


def test_status_labels():
    assert list(status([1, 0, 1, 0], [1, 1, 0, 0])) == ["TP", "FP", "FN", "TN"]


def test_region_specs():
    import pandas as pd
    from capf.evaluation import in_regions

    t = pd.DataFrame({"CHROM": ["20", "20", "20", "21"], "POS": [10, 32000000, 32000001, 5]})
    assert list(in_regions(t, ["20:32000001-"])) == [False, False, True, False]
    assert list(in_regions(t, ["chr21"])) == [False, False, False, True]
    assert list(in_regions(t, ["20:-32000000"])) == [True, True, False, False]


def test_false_call_ap_chance_and_perfect():
    from capf.evaluation import false_call_ap

    y = np.array([1] * 98 + [0] * 2)
    perfect = np.r_[np.ones(98), np.zeros(2)]
    assert false_call_ap(y, perfect) == pytest.approx(1.0)
    rng = np.random.default_rng(0)
    y = (rng.random(20000) > 0.02).astype(int)
    chance = false_call_ap(y, rng.random(20000))
    assert chance == pytest.approx((y == 0).mean(), abs=0.01)


def test_rank_invariance_proposition():
    """Within-caller percentile ranks do not depend on a strictly increasing
    recalibration of the caller score (Proposition 1)."""
    from scipy.stats import rankdata

    from capf.simulation import h_source, h_target

    rng = np.random.default_rng(3)
    s = rng.normal(size=5000)
    r0 = rankdata(h_source(s))
    for cal in ("scale", "power", "log"):
        assert np.array_equal(rankdata(h_target(s, cal, rng)), r0)
    assert not np.array_equal(rankdata(h_target(s, "noisy", rng)), r0)


def test_simulation_replicate_runs():
    from capf.models import build_models
    from capf.simulation import Scenario, run_replicate

    rows = run_replicate(Scenario(calibration="log", n=3000), 1,
                         build_models({"enabled": ["LR"]}), sensitivity=0.95)
    sets = {r["FEATURE_SET"] for r in rows}
    assert sets == {"raw", "evidence", "rank", "oracle"}
    assert all(0 <= r["FALSE_CALL_AP"] <= 1 for r in rows)


def test_legacy_metric_name_is_read():
    """Result files written by earlier versions (ARTEFACT_AP) still load."""
    import pandas as pd

    from capf.evaluation import normalize_legacy

    old = pd.DataFrame({"ARTEFACT_AP": [0.9], "ARTEFACT_AP_SE": [0.01], "METRIC": ["ARTEFACT_AP"]})
    new = normalize_legacy(old)
    assert {"FALSE_CALL_AP", "FALSE_CALL_AP_SE"} <= set(new.columns) and new["METRIC"].iloc[0] == "FALSE_CALL_AP"
