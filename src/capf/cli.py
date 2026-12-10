"""Command-line interface.

    capf build-table   labelled feature table for one caller and sample
    capf audit-tags    which source supplied each canonical feature, per caller
    capf evaluate      within-caller evaluation (feature-set ablation, models,
                       baselines, per-variant audit, paired statistics)
    capf transfer      cross-caller transfer (train on one caller, test on another)
    capf external      train on one sample, test on another sample
    capf annotate-strat  add GIAB stratification columns to existing tables
    capf simulate      simulation study of cross-caller transfer
    capf figures       publication figures (PDF + PNG + source TSV)
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import yaml

from . import __version__
from .audit import audit_table, review_queue, unique_summary
from .context import ContextAnnotator
from .evaluation import (
    baseline_oof,
    make_splits,
    precision_at_matched_recall,
    run_cv,
    run_transfer,
    subsample_train,
    summarize,
    summarize_transfer,
)
from .models import build_models
from .stats import paired_bootstrap, pairwise_tests, wide_by_model
from .table import build_table, compact, count_baseline, read_table, save_json, write_table

log = logging.getLogger("capf")


def _setup_logging(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    handlers = [logging.StreamHandler(sys.stderr), logging.FileHandler(out_dir / "capf.log", mode="a")]
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s",
                        handlers=handlers, force=True)


def _load_config(path: str | None) -> Dict:
    if not path:
        return {}
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def _parse_strat(items: List[str] | None) -> Dict[str, str]:
    out = {}
    for item in items or []:
        name, _, path = item.partition("=")
        if not path:
            raise SystemExit(f"--strat expects NAME=path.bed, got {item!r}")
        out[name] = path
    return out


def _save(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, compression="gzip" if path.suffix == ".gz" else None)
    log.info("wrote %s (%d rows)", path, len(df))


# ---------------------------------------------------------------------------
# build-table
# ---------------------------------------------------------------------------


def cmd_build_table(args) -> None:
    out = Path(args.out)
    _setup_logging(out.parent)
    context = ContextAnnotator(args.reference, _parse_strat(args.strat))
    bam = None
    if args.bam:
        from .bamfeatures import BamAnnotator

        bam = BamAnnotator(args.bam, reference=args.reference)
    table, audit = build_table(args.calls, args.caller, label_file=args.labels,
                               regions_bed=args.regions, sample=args.sample,
                               context=context, bam=bam, chromosomes=args.chromosomes,
                               fp_ca=args.fp_ca)
    if args.sample_name:
        table["SAMPLE"] = args.sample_name
    write_table(table, out)
    stem = out.name
    for suffix in (".gz", ".tsv"):
        stem = stem[: -len(suffix)] if stem.endswith(suffix) else stem
    _save(audit, out.parent / f"{stem}.feature_sources.tsv")
    if args.baseline:
        save_json(count_baseline(args.baseline, args.chromosomes), out.parent / f"{stem}.missed_by_caller.json")


# ---------------------------------------------------------------------------
# audit-tags
# ---------------------------------------------------------------------------


def feature_availability_table(df: pd.DataFrame) -> pd.DataFrame:
    """Fraction of calls with a value per caller and feature, aggregating
    over any number of per-chromosome source tables (by counts, not by
    averaging fractions)."""
    n = df.groupby(["caller", "feature", "source"], as_index=False)["n"].sum()
    total = n.groupby(["caller", "feature"])["n"].transform("sum")
    n["fraction"] = n["n"] / total
    return n


def cmd_audit_tags(args) -> None:
    df = feature_availability_table(pd.concat([pd.read_csv(p, sep="\t") for p in args.sources]))
    avail = (
        df[df["source"] != "missing"].groupby(["feature", "caller"])["fraction"].sum()
        .unstack("caller").fillna(0.0).round(3)
    )
    main_source = (
        df[df["source"] != "missing"].sort_values("n", ascending=False)
        .groupby(["caller", "feature"]).head(1)
        .pivot(index="feature", columns="caller", values="source")
    )
    print("Fraction of records with a value, per canonical feature and caller:\n")
    print(avail.to_string())
    print("\nMain source tag:\n")
    print(main_source.to_string())
    if args.out:
        _save(df, Path(args.out))


# ---------------------------------------------------------------------------
# evaluate (within caller)
# ---------------------------------------------------------------------------


def _read_arg(arg: str) -> pd.DataFrame:
    """One --tables argument = one caller; may be a glob over per-chromosome tables."""
    import glob

    paths = sorted(glob.glob(arg)) or [arg]
    return read_table(paths)


def _missed(paths: List[str] | None, callers: List[str]) -> Dict:
    """One --missed argument per caller, in --tables order; globs allowed."""
    import glob

    from .table import merge_missed

    out = {}
    for caller, arg in zip(callers, paths or []):
        dicts = []
        for path in sorted(glob.glob(arg)) or [arg]:
            with open(path, encoding="utf-8") as fh:
                dicts.append(json.load(fh))
        out[caller] = merge_missed(dicts)
    return out


def prespecified_contrasts(stats_dir: Path, contrasts: List[List[str]]) -> pd.DataFrame:
    """Pre-specified paired comparisons across all callers, Holm-corrected
    as one family (instead of correcting over every possible pair).

    Each contrast is ``[A, B]`` with ``<feature_set>/<model>`` names; the
    estimate is A - B with its paired block-bootstrap CI and p-value, for
    every bootstrapped metric.
    """
    import glob

    from scipy.stats import norm

    from .evaluation import normalize_legacy
    from .stats import holm

    rows = []
    for f in sorted(glob.glob(str(stats_dir / "*.bootstrap.tsv"))):
        caller = Path(f).name.split(".")[0]
        b = normalize_legacy(pd.read_csv(f, sep="\t"))
        pairs = b[b["MODEL_B"].notna()]
        for a, c in contrasts:
            for metric, g in pairs.groupby("METRIC"):
                r = g[(g["MODEL_A"] == a) & (g["MODEL_B"] == c)]
                sign = 1
                if r.empty:
                    r, sign = g[(g["MODEL_A"] == c) & (g["MODEL_B"] == a)], -1
                if r.empty:
                    continue
                r = r.iloc[0]
                lo, hi = sorted([sign * r["CI_LO"], sign * r["CI_HI"]])
                # Normal-approximation p-value from the bootstrap SE (taken
                # from the percentile CI). The percentile p-value has a
                # resolution of 1/(n_boot+1), too coarse for a Holm family.
                se = (hi - lo) / (2 * 1.959964)
                p_norm = float(2 * norm.sf(abs(sign * r["ESTIMATE"]) / se)) if se > 0 else float("nan")
                rows.append({"CALLER": caller, "METRIC": metric, "KEEP": r["KEEP"], "A": a, "B": c,
                             "DIFF": sign * r["ESTIMATE"], "CI_LO": lo, "CI_HI": hi, "SE_BOOT": se,
                             "P_BOOT": r["P_BOOT"], "P_NORMAL": p_norm})
    out = pd.DataFrame(rows)
    if not out.empty:
        for metric, idx in out.groupby("METRIC").groups.items():
            out.loc[idx, "P_HOLM"] = holm(out.loc[idx, "P_NORMAL"].to_numpy())
    return out


def apply_fp_ca(table: pd.DataFrame, mode: str) -> pd.DataFrame:
    """Label convention for vcfeval FP_CA calls (right allele, wrong genotype).

    ``negative`` (default): false calls. ``positive``: true calls.
    ``exclude``: removed from training and evaluation.
    """
    is_ca = (table["ENGINE_CALL"].astype(str) == "FP_CA").to_numpy()
    log.info("FP_CA convention %s: %d calls affected", mode, int(is_ca.sum()))
    if mode == "positive":
        table = table.copy()
        table.loc[is_ca, "LABEL"] = 1
        return table
    if mode == "exclude":
        return table[~is_ca].reset_index(drop=True)
    return table


def cmd_evaluate(args) -> None:
    """Within-caller evaluation, one caller at a time to bound memory."""
    import gc

    from .table import merge_missed

    out = Path(args.out)
    _setup_logging(out)
    cfg = _load_config(args.config)
    ev = cfg.get("evaluation", {})
    sens = ev.get("sensitivities", [0.90, 0.99, 0.999])
    models = build_models(cfg.get("models"), random_state=cfg.get("random_state", 42))
    if getattr(args, "models", None):
        models = {k: v for k, v in models.items() if k in args.models}
    feature_sets = args.feature_sets or ev.get("feature_sets", ["native", "harmonized", "agnostic"])
    fp_ca = getattr(args, "fp_ca", "negative")
    threshold_source = getattr(args, "threshold_source", None) or ev.get("threshold_source", "inner_cv")
    if fp_ca != "negative" and args.missed:
        log.warning("--fp-ca %s: end-to-end recall is not computed (benchmark FN counts assume "
                    "genotype-level matching)", fp_ca)
        args.missed = None
    keep_main = f"KEEP_{ev.get('audit_sensitivity', 0.99):g}"
    n_boot = ev.get("n_boot", 1000)
    block = ev.get("bootstrap_block_bp", 1_000_000)
    seed = ev.get("seed", 123)

    metrics = []
    for i, arg in enumerate(args.tables):
        table = _read_arg(arg)
        caller = str(table["CALLER"].iloc[0])
        if fp_ca != "negative":
            table = apply_fp_ca(table, fp_ca)
        missed = _missed([args.missed[i]], [caller]) if args.missed else {}
        log.info("evaluating %s: %d labelled calls", caller, len(table))
        splits = make_splits(table, ev.get("split", "group_kfold"), ev.get("n_splits", 5),
                             ev.get("test_chroms"), ev.get("block_bp", 5_000_000))
        frames = []
        for fs in feature_sets:
            try:
                oof, thr = run_cv(table, models, fs, splits, sens,
                                  threshold_source, ev.get("inner_splits", 3),
                                  ev.get("block_bp", 5_000_000), cfg.get("random_state", 42),
                                  ev.get("max_train_rows"), ev.get("threshold_by"),
                                  ev.get("calibration_fraction", 0.2))
            except ValueError as err:
                log.warning("%s / %s skipped: %s", caller, fs, err)
                continue
            frames.append(oof)
            _save(thr, out / "thresholds" / f"{caller}.{fs}.tsv")
        frames.append(baseline_oof(table, splits, sens, ev.get("threshold_by")))
        del table
        gc.collect()
        oof = pd.concat(frames, ignore_index=True)
        del frames
        _save(oof, out / "oof" / f"{caller}.tsv.gz")

        strata = ["VARTYPE"] + sorted(c for c in oof.columns if c.startswith("STRAT_"))
        metrics.append(summarize(oof, missed, strata))
        _save(precision_at_matched_recall(oof, "HARD_FILTER", caller),
              out / "matched" / f"{caller}.vs_hard_filter.tsv")
        scored = oof[~oof["MODEL"].isin(["CALLER_FILTER", "HARD_FILTER"])]
        wide = wide_by_model(scored, caller)
        _save(pairwise_tests(wide, keep_main), out / "stats" / f"{caller}.pairwise_tests.tsv")
        boot = [paired_bootstrap(wide, "FALSE_CALL_AP", None, n_boot, block, seed),
                paired_bootstrap(wide, "PRECISION", keep_main, n_boot, block, seed)]
        _save(pd.concat(boot), out / "stats" / f"{caller}.bootstrap.tsv")
        audit = audit_table(scored, keep_main)
        _save(audit, out / "audit" / f"{caller}.per_variant.tsv.gz")
        _save(unique_summary(audit), out / "audit" / f"{caller}.unique_summary.tsv")
        _save(review_queue(audit), out / "audit" / f"{caller}.review_queue.tsv")
        del oof, scored, wide, audit
        gc.collect()

    _save(pd.concat(metrics, ignore_index=True), out / "metrics.tsv")
    contrasts = ev.get("contrasts")
    if contrasts:
        _save(prespecified_contrasts(out / "stats", contrasts), out / "stats" / "contrasts.tsv")
    with open(out / "run_info.json", "w", encoding="utf-8") as fh:
        json.dump({"capf_version": __version__, "config": cfg, "tables": args.tables,
                   "feature_sets": feature_sets, "models": list(models), "fp_ca": fp_ca,
                   "threshold_source": threshold_source}, fh, indent=2, default=str)


# ---------------------------------------------------------------------------
# transfer and external validation
# ---------------------------------------------------------------------------


def cmd_transfer(args) -> None:
    out = Path(args.out)
    _setup_logging(out)
    cfg = _load_config(args.config)
    ev = cfg.get("evaluation", {})
    models = build_models(cfg.get("models"), random_state=cfg.get("random_state", 42))
    if ev.get("transfer_models"):
        models = {k: v for k, v in models.items() if k in ev["transfer_models"]}
    if getattr(args, "models", None):
        models = {k: v for k, v in models.items() if k in args.models}
    test_chroms = args.test_chroms or ev.get("test_chroms")
    if not test_chroms:
        raise SystemExit("transfer needs --test-chroms (chromosomes held out from training)")
    from .evaluation import in_regions, subsample_train

    tables = {}
    for arg in args.tables:
        t = _read_arg(arg)
        # Keep every held-out call but only a training subsample, so that
        # genome-wide tables of all callers fit in memory together.
        is_test = in_regions(t, test_chroms)
        train_idx = np.flatnonzero(~is_test)
        keep_train = subsample_train(train_idx, t["LABEL"].to_numpy().astype(int),
                                     ev.get("max_train_rows"), cfg.get("random_state", 42))
        keep = np.sort(np.concatenate([keep_train, np.flatnonzero(is_test)]))
        tables[str(t["CALLER"].iloc[0])] = t.iloc[keep].reset_index(drop=True)
        del t
    frames = []
    for fs in args.feature_sets or ["harmonized", "agnostic"]:
        frames.append(run_transfer(tables, models, test_chroms, fs, ev.get("sensitivities", [0.9, 0.99, 0.999]),
                                   ev.get("inner_splits", 3), ev.get("block_bp", 5_000_000),
                                   cfg.get("random_state", 42), ev.get("max_train_rows"),
                                   ev.get("threshold_by"),
                                   getattr(args, "thresholds", None) or ("inner_cv", "quantile"),
                                   getattr(args, "sources", None)))
    pred = pd.concat(frames, ignore_index=True)
    del frames
    _save(pred, out / "transfer_predictions.tsv.gz")
    # Summarise from compact columns only: on genome-wide data the full
    # table with string identifiers does not fit in memory twice.
    from .evaluation import PRED_DTYPES

    keep = [c for c in pred.columns if c in PRED_DTYPES or c.startswith("KEEP_")]
    pred = pred[keep].astype({c: PRED_DTYPES[c] for c in keep if c in PRED_DTYPES})
    _save(summarize_transfer(pred), out / "transfer_metrics.tsv")


def shift_diagnostics(caller, fs, model, y_tr, ref, vt_tr, y_te, s_te, vt_te) -> List[Dict]:
    """How the training (inner-CV) and test score distributions differ.

    Uses test labels, so it is a diagnostic, not part of any decision rule:
    false-call fraction, quantiles of the scores of true calls and of false
    calls in each sample, and two-sample Kolmogorov-Smirnov statistics.
    """
    from scipy.stats import ks_2samp

    rows = []
    vt_tr, vt_te = np.asarray(vt_tr).astype(str), np.asarray(vt_te).astype(str)
    for vt in ["ALL"] + sorted(set(vt_te)):
        a = np.ones(len(y_tr), bool) if vt == "ALL" else vt_tr == vt
        b = np.ones(len(y_te), bool) if vt == "ALL" else vt_te == vt
        row = {"CALLER": caller, "FEATURE_SET": fs, "MODEL": model, "VARTYPE": vt,
               "N_TRAIN": int(a.sum()), "N_TEST": int(b.sum()),
               "FALSE_FRACTION_TRAIN": float((y_tr[a] == 0).mean()) if a.any() else np.nan,
               "FALSE_FRACTION_TEST": float((y_te[b] == 0).mean()) if b.any() else np.nan}
        for lab, name in ((1, "TRUE"), (0, "FALSE")):
            ra, rb = ref[a][y_tr[a] == lab], s_te[b][y_te[b] == lab]
            if len(ra) and len(rb):
                for q in (0.01, 0.05, 0.5):
                    row[f"{name}_Q{q:g}_TRAIN"] = float(np.quantile(ra, q))
                    row[f"{name}_Q{q:g}_TEST"] = float(np.quantile(rb, q))
                row[f"{name}_KS"] = float(ks_2samp(ra, rb).statistic)
        rows.append(row)
    return rows


def cmd_external(args) -> None:
    """Train on every table of the training sample, test on the other sample.

    Same caller on both sides; thresholds from inner CV on the training
    sample only. No chromosome restriction is needed because the samples are
    different individuals, but ``--test-chroms`` can be used to also exclude
    the test chromosomes from training (strictest setting).
    """
    out = Path(args.out)
    _setup_logging(out)
    cfg = _load_config(args.config)
    ev = cfg.get("evaluation", {})
    models = build_models(cfg.get("models"), random_state=cfg.get("random_state", 42))
    def by_caller(paths):
        # Several tables of the same caller (e.g. two training individuals)
        # are stacked; columns missing from one of them are filled with NaN.
        groups: Dict[str, List[pd.DataFrame]] = {}
        for t in (_read_arg(p) for p in paths):
            groups.setdefault(str(t["CALLER"].iloc[0]), []).append(t)
        return {c: (ts[0] if len(ts) == 1 else compact(pd.concat(ts, ignore_index=True)))
                for c, ts in groups.items()}

    train = by_caller(args.train)
    test = by_caller(args.test)
    from .evaluation import (ID_COLS, calibration_split, decide, decide_quantile, genomic_groups,
                             inner_scores)
    from .models import feature_columns, fit_model, score

    modes = getattr(args, "thresholds", None) or ["inner_cv"]
    if getattr(args, "models", None):
        models = {k: v for k, v in models.items() if k in args.models}
    diag = []

    frames = []
    for caller in sorted(set(train) & set(test)):
        tr, te = train[caller], test[caller]
        if getattr(args, "fp_ca", "negative") != "negative":
            tr, te = apply_fp_ca(tr, args.fp_ca), apply_fp_ca(te, args.fp_ca)
        from .evaluation import subsample_train

        keep = subsample_train(np.arange(len(tr)), tr["LABEL"].to_numpy().astype(int),
                               ev.get("max_train_rows"), cfg.get("random_state", 42))
        tr = tr.iloc[keep].reset_index(drop=True)
        if args.test_chroms:
            from .evaluation import in_regions

            tr = tr[~in_regions(tr, args.test_chroms)].reset_index(drop=True)
            te = te[in_regions(te, args.test_chroms)].reset_index(drop=True)
        train_name = ("+".join(sorted(tr["SAMPLE"].astype(str).unique())) if "SAMPLE" in tr else "train")
        y_tr_all = tr["LABEL"].to_numpy().astype(int)
        vt_tr_all = tr["VARTYPE"].astype(str).to_numpy()
        vt_te_all = te["VARTYPE"].astype(str).to_numpy()
        by_all = ev.get("threshold_by")
        # Untrained baselines: QUAL and external filters' scores present in
        # both samples. "inner_cv" = threshold on the training sample's score.
        for col in ["QUAL"] + [c for c in tr.columns if c.startswith("XSCORE_") and c in te.columns]:
            a, b = tr[col].to_numpy(dtype=float), te[col].to_numpy(dtype=float)
            if np.isnan(a).all() or np.isnan(b).all():
                continue
            low = np.nanmin(np.concatenate([a, b])) - 1
            a, b = np.where(np.isnan(a), low, a), np.where(np.isnan(b), low, b)
            binary = set(np.unique(tr[col].dropna())) <= {0.0, 1.0} and col != "QUAL"
            for mode in [m for m in modes if m in ("inner_cv", "quantile")]:
                rule = decide if mode == "inner_cv" else decide_quantile
                if binary:  # a filter decision (e.g. PASS): its own operating point
                    rule = (lambda y_, a_, g1, b_, g2, sv, by_: ((b_ >= 1).astype(int), {}))
                frame = te[ID_COLS].copy()
                frame["TRAIN_ON"] = f"{train_name}:{caller}"
                frame["MODEL"] = col.replace("XSCORE_", "")
                frame["FEATURE_SET"], frame["SCORE"], frame["N_FEATURES"] = "baseline", b, 1
                frame["THRESHOLD"] = mode
                for sv in ev.get("sensitivities", [0.9, 0.99, 0.999]):
                    frame[f"KEEP_{sv:g}"], _ = rule(y_tr_all, a, vt_tr_all, b, vt_te_all, sv, by_all)
                frames.append(frame)
        for fs in args.feature_sets or ["native", "agnostic"]:
            cols = feature_columns(tr, fs)
            missing = [c for c in cols if c not in te.columns or te[c].isna().all()]
            # Native annotations depend on how each sample's VCF was produced
            # (a caller may emit an optional tag in one run and not in another);
            # for those, use the annotations both samples have and say so.
            native_missing = [c for c in missing if c.startswith("N_")]
            if native_missing:
                log.warning("%s / %s: test sample lacks native annotations %s; using the shared ones",
                            caller, fs, native_missing)
                cols = [c for c in cols if c not in native_missing]
                missing = [c for c in missing if c not in native_missing]
            if missing:
                # Silently dropping them would evaluate a different model from
                # the one reported internally (e.g. test tables built without
                # stratification columns).
                raise SystemExit(f"{caller} / {fs}: test tables lack training features {missing}; "
                                 "annotate them first (e.g. capf annotate-strat)")
            y = tr["LABEL"].to_numpy().astype(int)
            groups = genomic_groups(tr, ev.get("inner_splits", 3), ev.get("block_bp", 5_000_000))
            vt_tr = tr["VARTYPE"].astype(str).to_numpy()
            vt_te = te["VARTYPE"].astype(str).to_numpy()
            sens = ev.get("sensitivities", [0.9, 0.99, 0.999])
            by = ev.get("threshold_by")
            for name, model in models.items():
                fitted = fit_model(model, tr[cols], y, groups)
                ref = inner_scores(model, tr[cols], y, groups, ev.get("inner_splits", 3), fitted=fitted)
                s = score(fitted, te[cols])
                diag += shift_diagnostics(caller, fs, name, y, ref, vt_tr,
                                          te["LABEL"].to_numpy().astype(int), s, vt_te)
                runs = [("inner_cv", s, lambda sv, s=s, ref=ref: decide(y, ref, vt_tr, s, vt_te, sv, by)),
                        ("quantile", s, lambda sv, s=s, ref=ref: decide_quantile(y, ref, vt_tr, s, vt_te, sv, by))]
                if "conformal" in modes:
                    is_cal = calibration_split(groups, ev.get("calibration_fraction", 0.2),
                                               cfg.get("random_state", 42))
                    f_c = fit_model(model, tr[cols][~is_cal], y[~is_cal], groups[~is_cal])
                    ref_c, s_c = score(f_c, tr[cols][is_cal]), score(f_c, te[cols])
                    runs.append(("conformal", s_c, lambda sv, s_c=s_c, ref_c=ref_c: decide(
                        y[is_cal], ref_c, vt_tr[is_cal], s_c, vt_te, sv, by, conformal=True)))
                for mode, sc, rule in runs:
                    if mode not in modes:
                        continue
                    frame = te[ID_COLS].copy()
                    frame["TRAIN_ON"] = f"{train_name}:{caller}"
                    frame["MODEL"], frame["FEATURE_SET"], frame["SCORE"] = name, fs, sc
                    frame["N_FEATURES"] = len(cols)
                    frame["THRESHOLD"] = mode
                    for sv in sens:
                        frame[f"KEEP_{sv:g}"], _ = rule(sv)
                    frames.append(frame)
    pred = pd.concat(frames, ignore_index=True)
    _save(pd.DataFrame(diag), out / "shift_diagnostics.tsv")
    _save(pred, out / "external_predictions.tsv.gz")
    _save(summarize_transfer(pred), out / "external_metrics.tsv")


def cmd_transfer_metrics(args) -> None:
    """Metrics from an existing transfer or external prediction table."""
    from .evaluation import read_predictions

    out = Path(args.out)
    _setup_logging(out.parent)
    _save(summarize_transfer(read_predictions(args.predictions)), out)


def cmd_contrasts(args) -> None:
    """Recompute pre-specified contrasts from existing bootstrap tables."""
    cfg = _load_config(args.config)
    stats = Path(args.eval) / "stats"
    _save(prespecified_contrasts(stats, cfg["evaluation"]["contrasts"]), stats / "contrasts.tsv")


def cmd_reassess(args) -> None:
    """Re-evaluate saved out-of-fold predictions on a subset of regions and/or
    under another convention for genotype-only errors (vcfeval FP_CA).

    No model is refitted: scores and keep/filter decisions are those of the
    original run; only the evaluated records and their labels change.
    ``--fp-ca negative`` keeps the training convention (allele-correct,
    genotype-wrong calls are false), ``positive`` counts them as true calls
    and ``exclude`` drops them.
    """
    import gc
    import glob

    from .evaluation import in_regions, summarize

    out = Path(args.out)
    _setup_logging(out)
    cfg = _load_config(args.config)
    ev = cfg.get("evaluation", {})
    keep_main = f"KEEP_{ev.get('audit_sensitivity', 0.99):g}"
    n_boot = ev.get("n_boot", 1000)
    block = ev.get("bootstrap_block_bp", 1_000_000)
    seed = ev.get("seed", 123)
    engine = {}
    for arg in args.tables or []:
        for path in sorted(glob.glob(arg)) or [arg]:
            t = pd.read_csv(path, sep="\t", usecols=["VARIANT_ID", "CALLER", "ENGINE_CALL"],
                            dtype={"VARIANT_ID": str, "CALLER": str, "ENGINE_CALL": "category"})
            engine.setdefault(str(t["CALLER"].iloc[0]), []).append(t[["VARIANT_ID", "ENGINE_CALL"]])
    engine = {c: pd.concat(f, ignore_index=True).drop_duplicates("VARIANT_ID") for c, f in engine.items()}
    if args.fp_ca != "negative" and not engine:
        raise SystemExit("--fp-ca positive/exclude needs --tables (for vcfeval ENGINE_CALL)")

    metrics, counts = [], []
    for path in sorted(glob.glob(str(Path(args.eval) / "oof" / "*.tsv.gz"))):
        oof = pd.read_csv(path, sep="\t", dtype={"VARIANT_ID": str, "CHROM": str})
        caller = str(oof["CALLER"].iloc[0])
        if args.regions:
            oof = oof[in_regions(oof, args.regions)].reset_index(drop=True)
        if caller in engine:
            oof = oof.merge(engine[caller], on="VARIANT_ID", how="left")
            fp_ca = (oof["ENGINE_CALL"].astype(str) == "FP_CA").to_numpy()
            one = oof.drop_duplicates("VARIANT_ID")
            for vt, g in [("ALL", one)] + list(one.groupby("VARTYPE")):
                ca = (g["ENGINE_CALL"].astype(str) == "FP_CA")
                counts.append({"CALLER": caller, "VARTYPE": vt, "N": len(g),
                               "N_FALSE": int((g["LABEL"] == 0).sum()), "N_FP_CA": int(ca.sum()),
                               "FP_CA_SHARE_OF_FALSE": float(ca.sum() / max(1, (g["LABEL"] == 0).sum()))})
            del one
            if args.fp_ca == "positive":
                oof.loc[fp_ca, "LABEL"] = 1
            elif args.fp_ca == "exclude":
                oof = oof[~fp_ca].reset_index(drop=True)
            oof = oof.drop(columns="ENGINE_CALL")
        log.info("%s: %d records after selection", caller, oof["VARIANT_ID"].nunique())
        strata = ["VARTYPE"] + sorted(c for c in oof.columns if c.startswith("STRAT_"))
        metrics.append(summarize(oof, None, strata))
        scored = oof[~oof["MODEL"].isin(["CALLER_FILTER", "HARD_FILTER"])]
        wide = wide_by_model(scored, caller)
        boot = [paired_bootstrap(wide, "FALSE_CALL_AP", None, n_boot, block, seed),
                paired_bootstrap(wide, "PRECISION", keep_main, n_boot, block, seed)]
        _save(pd.concat(boot), out / "stats" / f"{caller}.bootstrap.tsv")
        del oof, scored, wide
        gc.collect()
    m = pd.concat(metrics, ignore_index=True)
    m.insert(0, "FP_CA", args.fp_ca)
    m.insert(0, "REGIONS", ",".join(args.regions) if args.regions else "ALL")
    _save(m, out / "metrics.tsv")
    if counts:
        _save(pd.DataFrame(counts), out / "fp_ca_counts.tsv")
    if ev.get("contrasts"):
        _save(prespecified_contrasts(out / "stats", ev["contrasts"]), out / "stats" / "contrasts.tsv")
    with open(out / "run_info.json", "w", encoding="utf-8") as fh:
        json.dump({"capf_version": __version__, "eval": args.eval, "regions": args.regions,
                   "fp_ca": args.fp_ca, "tables": args.tables}, fh, indent=2, default=str)


def _eval_setup(args):
    cfg = _load_config(args.config)
    ev = cfg.get("evaluation", {})
    models = build_models(cfg.get("models"), random_state=cfg.get("random_state", 42))
    if getattr(args, "models", None):
        models = {k: v for k, v in models.items() if k in args.models}
    return cfg, ev, models


def cmd_learning_curve(args) -> None:
    """Average precision for false calls against the amount of labelled
    training data, with the leakage-controlled splits of ``evaluate``."""
    from .extras import learning_curve

    out = Path(args.out)
    _setup_logging(out)
    cfg, ev, models = _eval_setup(args)
    frames = []
    for arg in args.tables:
        table = _read_arg(arg)
        splits = make_splits(table, ev.get("split", "group_kfold"), ev.get("n_splits", 5),
                             ev.get("test_chroms"), ev.get("block_bp", 5_000_000))
        if ev.get("max_train_rows"):
            splits = [(subsample_train(tr, table["LABEL"].to_numpy().astype(int), ev["max_train_rows"],
                                       cfg.get("random_state", 42)), te, f) for tr, te, f in splits]
        frames.append(learning_curve(table, models, args.feature_sets, args.fractions,
                                     args.repeats, splits, ev.get("seed", 123)))
        del table
    _save(pd.concat(frames, ignore_index=True), out / "learning_curve.tsv")


def cmd_importance(args) -> None:
    """Grouped and single-feature permutation importance on held-out folds."""
    from .extras import permutation_importance

    out = Path(args.out)
    _setup_logging(out)
    cfg, ev, models = _eval_setup(args)
    name = args.model
    frames = []
    for arg in args.tables:
        table = _read_arg(arg)
        splits = make_splits(table, ev.get("split", "group_kfold"), ev.get("n_splits", 5),
                             ev.get("test_chroms"), ev.get("block_bp", 5_000_000))
        if ev.get("max_train_rows"):
            splits = [(subsample_train(tr, table["LABEL"].to_numpy().astype(int), ev["max_train_rows"],
                                       cfg.get("random_state", 42)), te, f) for tr, te, f in splits]
        for fs in args.feature_sets:
            imp = permutation_importance(table, models[name], fs, args.repeats, splits, ev.get("seed", 123))
            imp.insert(2, "MODEL", name)
            frames.append(imp)
        del table
    _save(pd.concat(frames, ignore_index=True), out / "importance.tsv")


def cmd_annotate_strat(args) -> None:
    """Add (or replace) GIAB stratification columns in existing tables,
    without rebuilding them from the VCF and BAM."""
    from .context import IntervalSet, normalize_chrom
    from .table import read_table, write_table

    strat = _parse_strat(args.strat)
    sets = {name: IntervalSet.from_bed(path) for name, path in strat.items()}
    for path in args.tables:
        t = read_table(path)
        t = t.drop(columns=[c for c in t.columns if c.startswith("STRAT_")])
        chroms = t["CHROM"].astype(str).to_numpy()
        pos0 = t["POS"].to_numpy() - 1
        span = np.maximum(t["REF"].astype(str).str.len().to_numpy(), 1)
        for name, iv in sets.items():
            t[f"STRAT_{name}"] = np.fromiter(
                (iv.overlaps(c, p, p + l) for c, p, l in zip(chroms, pos0, span)), dtype=bool, count=len(t)
            ).astype("float32")
            log.info("%s: STRAT_%s covers %.1f%% of calls", path, name, 100 * t[f"STRAT_{name}"].mean())
        write_table(t, path)


def cmd_annotate_score(args) -> None:
    """Add scores of an external filter (e.g. VQSR VQSLOD, GATK CNN_1D/CNN_2D)
    to existing tables as ``XSCORE_<TAG>`` columns.

    The VCF must be split into biallelic records (``bcftools norm -m -any``)
    and on the same reference as the tables; records are matched on
    chromosome, position, REF and ALT. Calls absent from the VCF, or without
    the tag, get NaN. ``XSCORE_`` columns are never model features; they
    are evaluated as untrained baselines (``evaluate`` and ``external``).
    """
    import pysam

    from .context import normalize_chrom
    from .table import read_table, write_table

    tags = list(args.tags or []) + (["PASS"] if args.filter_pass else [])
    if not tags:
        raise SystemExit("give --tags and/or --filter-pass")
    scores: Dict[str, Dict[tuple, float]] = {tag: {} for tag in tags}
    with pysam.VariantFile(args.vcf) as vf:
        for rec in vf:
            if not rec.alts:
                continue
            key = (normalize_chrom(rec.chrom), rec.pos, rec.ref, rec.alts[0])
            if args.filter_pass:
                flt = list(rec.filter.keys())
                scores["PASS"][key] = 1.0 if (not flt or flt == ["PASS"]) else 0.0
            for tag in args.tags or []:
                if tag in rec.info:
                    v = rec.info[tag]
                    v = v[0] if isinstance(v, tuple) else v
                    if v is not None:
                        scores[tag][key] = float(v)
    for tag in tags:
        log.info("%s: %d records with %s", args.vcf, len(scores[tag]), tag)
    for path in args.tables:
        t = read_table(path)
        keys = list(zip(t["CHROM"].astype(str).map(normalize_chrom), t["POS"].astype(int),
                        t["REF"].astype(str), t["ALT"].astype(str)))
        for tag in tags:
            col = f"XSCORE_{args.name or tag}" if len(tags) == 1 else f"XSCORE_{tag}"
            t[col] = np.array([scores[tag].get(k, np.nan) for k in keys], dtype="float32")
            log.info("%s: %s present for %.1f%% of calls", path, col, 100 * t[col].notna().mean())
        write_table(t, path)


def cmd_paper(args) -> None:
    """Tables, figures and in-text numbers of the manuscript from summary results."""
    from .paper import build

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    _setup_logging(out)
    done = build(Path(args.results), out)
    log.info("tables: %s", ", ".join(done["tables"]))
    log.info("figures: %s", ", ".join(done["figures"]))
    if done["failed"]:
        for f in done["failed"]:
            log.error("failed: %s", f)
        raise SystemExit(1)


def cmd_simulate(args) -> None:
    from .simulation import run_study, summarise

    out = Path(args.out)
    _setup_logging(out)
    cfg = _load_config(args.config)
    if args.replicates:
        cfg["replicates"] = args.replicates
    res = run_study(cfg, n_jobs=args.jobs)
    _save(res, out / "simulation_replicates.tsv.gz")
    _save(summarise(res), out / "simulation_summary.tsv")
    from .report import simulation as fig_sim

    fig_sim(summarise(res), out / "figures")
    with open(out / "run_info.json", "w", encoding="utf-8") as fh:
        json.dump({"capf_version": __version__, "config": cfg}, fh, indent=2, default=str)


def cmd_figures(args) -> None:
    from .report import make_all

    make_all(Path(args.out), args.eval, args.transfer, args.external, args.sources)


# ---------------------------------------------------------------------------


def main(argv: List[str] | None = None) -> None:
    p = argparse.ArgumentParser(prog="capf", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=f"capf {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    b = sub.add_parser("build-table", help="labelled feature table for one caller")
    b.add_argument("--calls", required=True, help="vcfeval-annotated calls.vcf.gz, or raw calls with --labels")
    b.add_argument("--caller", required=True)
    b.add_argument("--labels", help="TSV with CHROM POS REF ALT LABEL (any benchmarking engine)")
    b.add_argument("--baseline", help="vcfeval baseline.vcf.gz, to count variants the caller missed")
    b.add_argument("--regions", help="BED restricting the table (e.g. benchmark regions)")
    b.add_argument("--reference", help="indexed reference FASTA, for context features")
    b.add_argument("--bam", help="BAM/CRAM, for read-level features")
    b.add_argument("--strat", action="append", help="stratification NAME=file.bed (repeatable)")
    b.add_argument("--sample", help="sample column in the VCF (default: first)")
    b.add_argument("--sample-name", help="sample label stored in the table (e.g. HG002)")
    b.add_argument("--chromosomes", nargs="+")
    b.add_argument("--fp-ca", choices=["negative", "skip"], default="negative",
                   help="vcfeval FP_CA calls (right allele, wrong genotype): label as false (default) or drop")
    b.add_argument("--out", required=True)
    b.set_defaults(func=cmd_build_table)

    a = sub.add_parser("audit-tags", help="feature availability per caller")
    a.add_argument("sources", nargs="+", help="*.feature_sources.tsv files from build-table")
    a.add_argument("--out")
    a.set_defaults(func=cmd_audit_tags)

    e = sub.add_parser("evaluate", help="within-caller evaluation")
    e.add_argument("--tables", nargs="+", required=True)
    e.add_argument("--missed", nargs="+", help="*.missed_by_caller.json, same order as --tables")
    e.add_argument("--feature-sets", nargs="+")
    e.add_argument("--models", nargs="+", help="subset of the configured models")
    e.add_argument("--threshold-source", choices=["inner_cv", "conformal", "train"],
                   help="how operating thresholds are learned (default: config, else inner_cv)")
    e.add_argument("--fp-ca", choices=["negative", "positive", "exclude"], default="negative",
                   help="label convention for allele-correct, genotype-wrong calls (vcfeval FP_CA)")
    e.add_argument("--config")
    e.add_argument("--out", required=True)
    e.set_defaults(func=cmd_evaluate)

    t = sub.add_parser("transfer", help="cross-caller transfer")
    t.add_argument("--tables", nargs="+", required=True)
    t.add_argument("--test-chroms", nargs="+",
                   help="held-out chromosomes or ranges, e.g. 20 or 20:32000000-")
    t.add_argument("--feature-sets", nargs="+")
    t.add_argument("--models", nargs="+", help="subset of the configured transfer models")
    t.add_argument("--sources", nargs="+",
                   help="training sources to run (caller names or ALL_BUT_<caller>); default all")
    t.add_argument("--thresholds", nargs="+", choices=["inner_cv", "quantile"],
                   help="threshold rules (default both)")
    t.add_argument("--config")
    t.add_argument("--out", required=True)
    t.set_defaults(func=cmd_transfer)

    x = sub.add_parser("external", help="train on one sample, test on another")
    x.add_argument("--train", nargs="+", required=True, help="tables of the training sample")
    x.add_argument("--test", nargs="+", required=True, help="tables of the test sample")
    x.add_argument("--test-chroms", nargs="+")
    x.add_argument("--feature-sets", nargs="+")
    x.add_argument("--models", nargs="+", help="subset of the configured models")
    x.add_argument("--fp-ca", choices=["negative", "positive", "exclude"], default="negative",
                   help="label convention for genotype-only errors, applied to both samples")
    x.add_argument("--thresholds", nargs="+", choices=["inner_cv", "quantile", "conformal"],
                   help="threshold rules to compare (default: inner_cv)")
    x.add_argument("--config")
    x.add_argument("--out", required=True)
    x.set_defaults(func=cmd_external)

    tm = sub.add_parser("transfer-metrics", help="metrics from an existing prediction table")
    tm.add_argument("--predictions", required=True, help="transfer_predictions.tsv.gz or external_predictions.tsv.gz")
    tm.add_argument("--out", required=True, help="output TSV, e.g. .../transfer_metrics.tsv")
    tm.set_defaults(func=cmd_transfer_metrics)

    k = sub.add_parser("contrasts", help="recompute pre-specified contrasts from bootstrap tables")
    k.add_argument("--eval", required=True, help="output directory of `capf evaluate`")
    k.add_argument("--config", default="config/default.yaml")
    k.set_defaults(func=cmd_contrasts)

    r_ = sub.add_parser("reassess", help="re-evaluate saved predictions on a region subset or FP_CA convention")
    r_.add_argument("--eval", required=True, help="evaluate output directory (uses its oof/)")
    r_.add_argument("--regions", nargs="*", help="keep only these regions (e.g. 21 22)")
    r_.add_argument("--fp-ca", choices=["negative", "positive", "exclude"], default="negative")
    r_.add_argument("--tables", nargs="*", help="feature tables (globs) to read vcfeval ENGINE_CALL")
    r_.add_argument("--config", required=True)
    r_.add_argument("--out", required=True)
    r_.set_defaults(func=cmd_reassess)

    pp = sub.add_parser("paper", help="manuscript tables, figures and numbers from summary results")
    pp.add_argument("--results", default="reproduce/results", help="directory with the summary result files")
    pp.add_argument("--out", default="paper/generated")
    pp.set_defaults(func=cmd_paper)

    asc = sub.add_parser("annotate-score", help="add an external filter's score (e.g. VQSLOD, CNN_2D) to tables")
    asc.add_argument("--vcf", required=True, help="biallelic VCF with the score in INFO")
    asc.add_argument("--tags", nargs="+", help="INFO tags to import")
    asc.add_argument("--filter-pass", action="store_true",
                     help="also import the FILTER decision (1 = PASS) as a fixed keep rule")
    asc.add_argument("--name", help="column suffix when importing a single tag")
    asc.add_argument("--tables", nargs="+", required=True)
    asc.set_defaults(func=cmd_annotate_score)

    lc = sub.add_parser("learning-curve", help="performance against training-set size")
    lc.add_argument("--tables", nargs="+", required=True)
    lc.add_argument("--feature-sets", nargs="+", default=["native", "agnostic"])
    lc.add_argument("--fractions", nargs="+", type=float, default=[0.01, 0.05, 0.1, 0.25, 0.5, 1.0])
    lc.add_argument("--repeats", type=int, default=3)
    lc.add_argument("--models", nargs="+")
    lc.add_argument("--config", required=True)
    lc.add_argument("--out", required=True)
    lc.set_defaults(func=cmd_learning_curve)

    im = sub.add_parser("importance", help="permutation importance (features and feature families)")
    im.add_argument("--tables", nargs="+", required=True)
    im.add_argument("--feature-sets", nargs="+", default=["agnostic"])
    im.add_argument("--model", default="LGB")
    im.add_argument("--repeats", type=int, default=5)
    im.add_argument("--config", required=True)
    im.add_argument("--out", required=True)
    im.set_defaults(func=cmd_importance)

    s_ = sub.add_parser("annotate-strat", help="add stratification columns to existing tables")
    s_.add_argument("--tables", nargs="+", required=True)
    s_.add_argument("--strat", action="append", required=True, help="NAME=file.bed (repeatable)")
    s_.set_defaults(func=cmd_annotate_strat)

    m = sub.add_parser("simulate", help="simulation study of cross-caller transfer")
    m.add_argument("--config", default="config/simulation.yaml")
    m.add_argument("--jobs", type=int, default=1, help="parallel replicates")
    m.add_argument("--replicates", type=int, help="override replicates per scenario")
    m.add_argument("--out", required=True)
    m.set_defaults(func=cmd_simulate)

    f = sub.add_parser("figures", help="publication figures")
    f.add_argument("--eval", help="output directory of `capf evaluate`")
    f.add_argument("--transfer", help="output directory of `capf transfer`")
    f.add_argument("--external", help="output directory of `capf external`")
    f.add_argument("--sources", nargs="+", help="*.feature_sources.tsv from build-table")
    f.add_argument("--out", required=True)
    f.set_defaults(func=cmd_figures)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":  # pragma: no cover
    main()
