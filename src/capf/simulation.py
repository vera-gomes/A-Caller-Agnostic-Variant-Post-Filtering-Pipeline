"""Simulation study: transfer of a post-filter between callers.

Data-generating model
---------------------
Each candidate call i has a truth label Y_i (1 = true variant, 0 = false call)
and a binary sequence context C_i (e.g. a homopolymer). Read-level evidence
E_i = (VAF, DP, SB, MQ, POS) is generated from class-conditional
distributions that mimic the patterns of short-read false calls (low allele
fraction, strand bias, low mapping quality, read-end bias). This evidence is
the same whichever caller is used.

Every caller summarises the candidate by a latent confidence

    S*_i = b' z(E_i) + gamma U_i - delta C_i + eps_i,

where z() standardises the evidence, U_i is information that only the
caller's statistical model uses (e.g. local haplotype assembly) and is not
part of the read evidence, and eps_i is noise. The caller does not report
S*, but its own score Q_{ic} = h_c(S*_i), with h_c strictly increasing and
caller specific (the caller's calibration). Callers can also differ in the
fraction of false calls among their candidates (composition) and in the
evidence features they report (availability).

A filter is trained on a source caller s and applied, without labels and
without retraining, to a target caller t, with three feature sets:

    raw       evidence + the caller score Q
    evidence  evidence only
    rank      evidence + R = within-caller percentile rank of Q

and, as an in-domain reference, an oracle trained on labelled target data.
Decision thresholds for a target sensitivity are learned on the source only.

Proposition (monotone invariance of within-caller ranks). If Q_c = h_c(S*)
with h_c strictly increasing and S* continuous, the percentile rank
R_c = F_c(Q_c), with F_c the distribution function of Q_c among the caller's
candidates, equals G_c(S*), with G_c the distribution function of S* among
those candidates. R_c therefore does not depend on h_c; if G_s = G_t the
rank feature is the same function of S* in both callers, and in general
|R_s - R_t| <= sup_x |G_s(x) - G_t(x)| at equal S*. The simulation varies
calibration (h_t), composition (which changes G_t) and availability, and
includes a non-monotone recalibration that violates the assumption.
"""

from __future__ import annotations

import itertools
import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import rankdata

from .evaluation import false_call_ap, threshold_at_sensitivity

log = logging.getLogger(__name__)

EVIDENCE = ("VAF", "DP", "SB", "MQ", "POS")


# ---------------------------------------------------------------------------
# Data generation
# ---------------------------------------------------------------------------


@dataclass
class Scenario:
    calibration: str = "none"        # h_t relative to h_s
    false_fraction_target: float = 0.02
    availability: str = "full"       # evidence reported by the target caller
    false_fraction_source: float = 0.02
    n: int = 10_000                  # candidates per caller
    gamma: float = 1.0               # weight of caller-only information U


def _latent(rng: np.random.Generator, n: int, false_fraction: float, gamma: float) -> pd.DataFrame:
    """Class-conditional generation. Parameters were set so that the task is
    of the same difficulty as in the HG001 chr20 data: with 2% false calls and
    10,000 candidates, LightGBM on the read evidence alone reaches an
    false-call AP of about 0.73, on the caller score alone about 0.71,
    and on both about 0.87."""
    y = (rng.random(n) >= false_fraction).astype(int)
    c = np.where(y == 1, rng.random(n) < 0.10, rng.random(n) < 0.30).astype(int)
    het = rng.random(n) < 0.6
    vaf = np.where(y == 1, np.where(het, rng.beta(20, 20, n), rng.beta(40, 2, n)), rng.beta(6, 14, n))
    dp = rng.poisson(35, n) + 5
    sb_art = rng.random(n) < 0.25
    sb = np.where(y == 1, rng.exponential(2, n), np.where(sb_art, rng.exponential(12, n), rng.exponential(2, n)))
    mq_art = rng.random(n) < 0.40
    mq = np.where(y == 1, rng.normal(59, 1.5, n), np.where(mq_art, rng.normal(52, 6, n), rng.normal(59, 2, n)))
    mq = np.clip(mq, 0, 60)
    pos = np.where(y == 1, np.abs(rng.normal(0, 1, n)), np.abs(rng.normal(0.5, 1.3, n)))
    u = np.where(y == 1, rng.normal(1, 1, n), rng.normal(-1, 1, n))

    def z(x):
        return (x - x.mean()) / (x.std() + 1e-12)

    # Signs: true variants have higher VAF and MQ, lower strand and position bias.
    s_star = (0.6 * z(vaf) - 0.3 * z(sb) + 0.4 * z(mq) - 0.2 * z(pos)
              + gamma * u - 0.4 * c + rng.normal(0, 0.3, n))
    return pd.DataFrame({"LABEL": y, "CONTEXT": c, "VAF": vaf, "DP": dp.astype(float),
                         "SB": sb, "MQ": mq, "POS": pos, "S_STAR": s_star})


def h_source(s: np.ndarray) -> np.ndarray:
    """Source caller's score: a QUAL-like positive, convex transform."""
    return 30.0 * np.exp(s / 2.0)


def h_target(s: np.ndarray, calibration: str, rng: np.random.Generator) -> np.ndarray:
    """Target caller's score as a function of S* (strictly increasing unless
    stated). Severity grows from 'none' to 'log'; 'noisy' adds independent
    noise before the transform, so the target score is no longer a monotone
    function of S* (violates the proposition's assumption)."""
    q = h_source(s)
    if calibration == "none":
        return q
    if calibration == "scale":       # same shape, different units
        return 5.0 * q + 20.0
    if calibration == "power":       # compresses high values
        return 10.0 * q ** 0.5
    if calibration == "log":         # strong change of shape and scale
        return 8.0 * np.log1p(q)
    if calibration == "noisy":
        return h_source(s + rng.normal(0, 1.0, len(s)))
    raise ValueError(calibration)


def caller_data(rng: np.random.Generator, n: int, false_fraction: float, gamma: float,
                calibration: Optional[str], availability: str = "full") -> pd.DataFrame:
    d = _latent(rng, n, false_fraction, gamma)
    d["Q"] = h_source(d["S_STAR"].to_numpy()) if calibration is None else h_target(
        d["S_STAR"].to_numpy(), calibration, rng)
    d["R"] = rankdata(d["Q"].to_numpy()) / len(d)
    if availability == "partial":    # target caller does not report strand or position bias
        d["SB"] = np.nan
        d["POS"] = np.nan
    return d


FEATURE_SETS = {
    "raw": list(EVIDENCE) + ["CONTEXT", "Q"],
    "evidence": list(EVIDENCE) + ["CONTEXT"],
    "rank": list(EVIDENCE) + ["CONTEXT", "R"],
}


# ---------------------------------------------------------------------------
# One replicate
# ---------------------------------------------------------------------------


def _oof_scores(model, X, y, folds: int, seed: int) -> np.ndarray:
    from sklearn.model_selection import StratifiedKFold

    from .models import fit_model, score

    out = np.empty(len(y))
    for tr, te in StratifiedKFold(folds, shuffle=True, random_state=seed).split(X, y):
        out[te] = score(fit_model(model, X.iloc[tr], y[tr]), X.iloc[te])
    return out


def run_replicate(scenario: Scenario, seed: int, models: Dict, sensitivity: float = 0.99,
                  inner_folds: int = 3) -> List[Dict]:
    from .models import fit_model, score

    rng = np.random.default_rng(seed)
    src = caller_data(rng, scenario.n, scenario.false_fraction_source, scenario.gamma, None)
    tgt = caller_data(rng, scenario.n, scenario.false_fraction_target, scenario.gamma,
                      scenario.calibration, scenario.availability)
    y_s, y_t = src["LABEL"].to_numpy(), tgt["LABEL"].to_numpy()
    rows = []
    for fs, cols in FEATURE_SETS.items():
        cols = [c for c in cols if tgt[c].notna().any()]  # train on what the target reports
        for name, model in models.items():
            fitted = fit_model(model, src[cols], y_s)
            t = threshold_at_sensitivity(y_s, _oof_scores(model, src[cols], y_s, inner_folds, seed), sensitivity)
            s_t = score(fitted, tgt[cols])
            rows.append(_metrics(scenario, seed, fs, name, y_t, s_t, t))
    # Oracle: trained and evaluated on the target (half / half), raw features.
    cols = [c for c in FEATURE_SETS["raw"] if tgt[c].notna().any()]
    half = rng.permutation(len(tgt))
    tr, te = half[: len(tgt) // 2], half[len(tgt) // 2:]
    for name, model in models.items():
        fitted = fit_model(model, tgt.iloc[tr][cols], y_t[tr])
        t = threshold_at_sensitivity(y_t[tr], _oof_scores(model, tgt.iloc[tr][cols], y_t[tr], inner_folds, seed),
                                     sensitivity)
        rows.append(_metrics(scenario, seed, "oracle", name, y_t[te], score(fitted, tgt.iloc[te][cols]), t))
    return rows


def _metrics(sc: Scenario, seed: int, fs: str, model: str, y: np.ndarray, s: np.ndarray, t: float) -> Dict:
    keep = s >= t
    n_true, n_false = int((y == 1).sum()), int((y == 0).sum())
    return {
        "CALIBRATION": sc.calibration, "FALSE_FRACTION_TARGET": sc.false_fraction_target,
        "AVAILABILITY": sc.availability, "GAMMA": sc.gamma, "N": sc.n, "SEED": seed,
        "FEATURE_SET": fs, "MODEL": model,
        "FALSE_CALL_AP": false_call_ap(y, s),
        "FILTER_RECALL": float((keep & (y == 1)).sum() / max(n_true, 1)),
        "FP_REMOVED": float((~keep & (y == 0)).sum() / max(n_false, 1)),
        "PRECISION": float((keep & (y == 1)).sum() / max(keep.sum(), 1)),
    }


# ---------------------------------------------------------------------------
# Study
# ---------------------------------------------------------------------------


def scenarios(cfg: Dict) -> List[Scenario]:
    grid = cfg.get("grid", {})
    out = []
    for cal, ff, av in itertools.product(
        grid.get("calibration", ["none", "scale", "power", "log", "noisy"]),
        grid.get("false_fraction_target", [0.02, 0.05, 0.10]),
        grid.get("availability", ["full", "partial"]),
    ):
        out.append(Scenario(calibration=cal, false_fraction_target=ff, availability=av,
                            false_fraction_source=cfg.get("false_fraction_source", 0.02),
                            n=cfg.get("n", 10_000), gamma=cfg.get("gamma", 1.0)))
    return out


def run_study(cfg: Dict, n_jobs: int = 1) -> pd.DataFrame:
    from joblib import Parallel, delayed

    from .models import build_models

    models = build_models(cfg.get("models", {"enabled": ["LR", "LGB"]}), random_state=cfg.get("seed", 2026))
    if n_jobs != 1:  # parallelism is across replicates; one thread per model fit
        for m in models.values():
            est = m.steps[-1][1]
            if "n_jobs" in est.get_params() and type(est).__name__ != "LogisticRegression":
                est.set_params(n_jobs=1)
    reps = cfg.get("replicates", 100)
    base = cfg.get("seed", 2026)
    jobs = [(sc, base + 1000 * i + r) for i, sc in enumerate(scenarios(cfg)) for r in range(reps)]
    log.info("simulation: %d scenarios x %d replicates", len(jobs) // reps, reps)
    rows = Parallel(n_jobs=n_jobs, verbose=5)(
        delayed(run_replicate)(sc, seed, models, cfg.get("sensitivity", 0.99)) for sc, seed in jobs)
    return pd.DataFrame([r for rr in rows for r in rr])


def summarise(results: pd.DataFrame) -> pd.DataFrame:
    """Monte Carlo mean and standard error per scenario, feature set and model."""
    keys = ["CALIBRATION", "FALSE_FRACTION_TARGET", "AVAILABILITY", "FEATURE_SET", "MODEL"]
    metrics = ["FALSE_CALL_AP", "FILTER_RECALL", "FP_REMOVED", "PRECISION"]
    g = results.groupby(keys, observed=True)[metrics]
    mean, se = g.mean(), g.std() / np.sqrt(g.count())
    out = mean.add_suffix("_MEAN").join(se.add_suffix("_SE")).reset_index()
    out["REPLICATES"] = g.size().to_numpy()
    return out
