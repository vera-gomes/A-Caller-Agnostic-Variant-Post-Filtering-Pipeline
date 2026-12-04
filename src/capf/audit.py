"""Per-variant audit on out-of-fold predictions.

For every candidate call and every model the audit records the score, the
keep/remove decision at a chosen target sensitivity and the resulting status
(TP, FP, FN or TN, from the filter's point of view). Because the decisions
come from out-of-fold predictions with thresholds learned on training data,
"uniquely correct" calls reflect generalisation, not memorisation.

Status convention (filter perspective, label from the benchmark engine):
    TP  true variant kept        FN  true variant removed
    FP  false call kept          TN  false call removed
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
import pandas as pd


def status(label: np.ndarray, keep: np.ndarray) -> np.ndarray:
    label = np.asarray(label).astype(int)
    keep = np.asarray(keep).astype(int)
    out = np.empty(len(label), dtype=object)
    out[(label == 1) & (keep == 1)] = "TP"
    out[(label == 0) & (keep == 1)] = "FP"
    out[(label == 1) & (keep == 0)] = "FN"
    out[(label == 0) & (keep == 0)] = "TN"
    return out


def audit_table(oof: pd.DataFrame, keep_col: str, models: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Wide per-variant table: one row per (caller, variant), one status and
    one score column per ``<feature_set>/<model>``, plus agreement summaries.

    Added columns
    -------------
    N_CORRECT      number of models that classify the variant correctly
    UNIQUE_MODEL   the single model that is correct when exactly one is
    SCORE_RANK_SD  standard deviation of the per-model score percentiles
                   (scores are converted to within-model percentiles so that
                   probabilities and log-density ratios are comparable);
                   high values flag variants on which models disagree
    """
    sub = oof if models is None else oof[oof["MODEL"].isin(models)]
    sub = sub.copy()
    sub["KEY"] = sub["FEATURE_SET"] + "/" + sub["MODEL"]
    sub["STATUS"] = status(sub["LABEL"], sub[keep_col])
    sub["PCT"] = sub.groupby(["CALLER", "KEY"], observed=True)["SCORE"].rank(pct=True)
    index = ["CALLER", "VARIANT_ID", "CHROM", "POS", "REF", "ALT", "VARTYPE", "LABEL"]
    st = sub.pivot_table(index=index, columns="KEY", values="STATUS", aggfunc="first", observed=True)
    pct = sub.pivot_table(index=index, columns="KEY", values="PCT", aggfunc="first", observed=True)
    sc = sub.pivot_table(index=index, columns="KEY", values="SCORE", aggfunc="first", observed=True)
    keys = list(st.columns)
    correct = st.isin(["TP", "TN"])
    wide = pd.concat(
        [st.add_prefix("STATUS:"), sc.add_prefix("SCORE:")], axis=1
    ).reset_index()
    wide["N_CORRECT"] = correct.sum(axis=1).to_numpy()
    only = correct.to_numpy()
    unique = np.where(only.sum(axis=1) == 1, np.array(keys, dtype=object)[only.argmax(axis=1)], None)
    wide["UNIQUE_MODEL"] = unique
    wide["SCORE_RANK_SD"] = pct.std(axis=1).to_numpy()
    wide["KEEP"] = keep_col
    return wide


def unique_summary(audit: pd.DataFrame) -> pd.DataFrame:
    """Counts of uniquely correct TP and TN calls per caller and model."""
    rows = []
    status_cols = [c for c in audit.columns if c.startswith("STATUS:")]
    for caller, g in audit.groupby("CALLER", observed=True):
        u = g[g["UNIQUE_MODEL"].notna()]
        for col in status_cols:
            key = col.split(":", 1)[1]
            mine = u[u["UNIQUE_MODEL"] == key]
            rows.append({
                "CALLER": caller, "MODEL": key,
                "UNIQUE_TP": int((mine[col] == "TP").sum()),
                "UNIQUE_TN": int((mine[col] == "TN").sum()),
                "UNIQUE_TP_SNP": int(((mine[col] == "TP") & (mine["VARTYPE"] == "SNP")).sum()),
                "UNIQUE_TP_INDEL": int(((mine[col] == "TP") & (mine["VARTYPE"] == "INDEL")).sum()),
                "UNIQUE_TN_SNP": int(((mine[col] == "TN") & (mine["VARTYPE"] == "SNP")).sum()),
                "UNIQUE_TN_INDEL": int(((mine[col] == "TN") & (mine["VARTYPE"] == "INDEL")).sum()),
                "N_VARIANTS": len(g),
            })
    return pd.DataFrame(rows)


def review_queue(audit: pd.DataFrame, top: int = 1000) -> pd.DataFrame:
    """Variants most worth manual review: the models disagree most, ranked
    by the spread of their score percentiles (label-free, so it can be used
    on samples without a benchmark)."""
    return audit.sort_values("SCORE_RANK_SD", ascending=False).head(top)
