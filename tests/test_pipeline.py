"""End-to-end checks on synthetic data, including leakage controls."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from capf.context import ContextAnnotator
from capf.evaluation import baseline_oof, make_splits, run_cv, run_transfer, summarize, summarize_transfer
from capf.models import build_models, feature_columns
from capf.table import build_table, count_baseline

from simulate import write_dataset

FAST = {"enabled": ["LR", "LGB", "GM"], "LGB": {"n_estimators": 50}}


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    out = tmp_path_factory.mktemp("sim")
    info = write_dataset(Path(out), n_true=600, n_false=400)
    ctx = ContextAnnotator(info["reference"], {"HOMOPOL": info["strat"]})
    tables = {}
    for caller, paths in info["callsets"].items():
        tables[caller], _ = build_table(paths["calls"], caller, context=ctx)
    return info, tables


def test_tables_are_labelled_and_exclude_out_records(data):
    info, tables = data
    for caller, t in tables.items():
        assert set(t["LABEL"].unique()) == {0, 1}
        assert t["VARIANT_ID"].is_unique
        calls = set(t["ENGINE_CALL"].astype(str))
        assert "OUT" not in calls and "FP_CA" in calls
        assert (t.loc[t["ENGINE_CALL"].astype(str) == "FP_CA", "LABEL"] == 0).all()


def test_baseline_counts_missed(data):
    info, _ = data
    for caller, paths in info["callsets"].items():
        from capf.table import missed_count

        counts = count_baseline(paths["baseline"])
        assert missed_count(counts, counts["BY_CHROM"].keys()) == paths["missed"]
        one = count_baseline(paths["baseline"], ["chr20"])
        assert set(one["BY_CHROM"]) <= {"20"}


def test_agnostic_feature_set_is_identical_across_callers(data):
    _, tables = data
    sets = [set(feature_columns(t, "agnostic")) for t in tables.values()]
    native = [set(feature_columns(t, "native")) for t in tables.values()]
    assert len(set.intersection(*sets)) >= 10
    # The native annotation spaces share almost nothing (here only depth),
    # which is the limitation the harmonised layer removes.
    assert set.intersection(*native) <= {"N_I_DP", "N_F_DP"}


def test_group_splits_never_share_a_chromosome(data):
    _, tables = data
    t = tables["gatk"]
    for train, test, _ in make_splits(t, "group_kfold", 3):
        assert not set(t["CHROM"].iloc[train]) & set(t["CHROM"].iloc[test])


def test_cv_produces_one_out_of_fold_prediction_per_variant(data):
    _, tables = data
    t = tables["freebayes"]
    splits = make_splits(t, "group_kfold", 3)
    oof, thr = run_cv(t, build_models(FAST), "agnostic", splits, (0.9, 0.99), inner_splits=2)
    counts = oof.groupby("MODEL")["VARIANT_ID"].nunique()
    assert (counts == len(t)).all()
    assert oof.groupby(["MODEL", "VARIANT_ID"]).size().max() == 1
    metrics = summarize(oof)
    lr = metrics[(metrics.MODEL == "LR") & (metrics.STRATUM == "ALL") & (metrics.TARGET_SENSITIVITY == 0.9)]
    assert lr["ROC_AUC"].iloc[0] > 0.7
    # Thresholds learned on training data give approximately the target recall.
    assert 0.8 < lr["FILTER_RECALL"].iloc[0] <= 1.0


def test_shuffled_labels_give_chance_performance(data):
    """Guard against leakage: with permuted labels there is nothing to learn."""
    _, tables = data
    t = tables["gatk"].copy()
    t["LABEL"] = np.random.default_rng(0).permutation(t["LABEL"].to_numpy())
    oof, _ = run_cv(t, build_models({"enabled": ["LR", "LGB"], "LGB": {"n_estimators": 50}}),
                    "agnostic", make_splits(t, "group_kfold", 3), (0.9,), inner_splits=2)
    m = summarize(oof)
    auc = m[(m.STRATUM == "ALL")]["ROC_AUC"]
    assert (auc.between(0.38, 0.62)).all(), auc.tolist()


def test_baselines_and_transfer_run(data):
    _, tables = data
    t = tables["bcftools"]
    b = baseline_oof(t, make_splits(t, "group_kfold", 3), (0.99,))
    assert set(b["MODEL"]) == {"QUAL", "CALLER_FILTER", "HARD_FILTER"}
    pred = run_transfer(tables, build_models({"enabled": ["LR"]}), ["chr20", "chr5"], "agnostic",
                        (0.99,), inner_splits=2)
    assert set(pred["TRAIN_ON"]) >= {"gatk", "ALL_BUT_gatk"}
    assert set(pred["CHROM"].unique()) <= {"20", "5"}


def test_subsampling_keeps_class_balance_and_never_touches_test(data):
    from capf.evaluation import subsample_train

    _, tables = data
    t = tables["gatk"]
    y = t["LABEL"].to_numpy().astype(int)
    idx = np.arange(len(t))
    sub = subsample_train(idx, y, 300, seed=1)
    assert len(sub) == pytest.approx(300, abs=2)
    assert abs(y[sub].mean() - y.mean()) < 0.02
    oof, _ = run_cv(t, build_models({"enabled": ["LR"]}), "agnostic",
                    make_splits(t, "group_kfold", 3), (0.9,), inner_splits=2, max_train_rows=300)
    assert oof["VARIANT_ID"].nunique() == len(t)


def test_per_chromosome_tables_concatenate(data, tmp_path):
    from capf.table import read_table, write_table

    _, tables = data
    t = tables["freebayes"]
    for chrom, g in t.groupby("CHROM", observed=True):
        write_table(g, tmp_path / f"fb.{chrom}.tsv.gz")
    back = read_table(sorted(tmp_path.glob("fb.*.tsv.gz")))
    assert len(back) == len(t)
    assert back["LABEL"].sum() == t["LABEL"].sum()


def test_rank_and_evidence_sets_and_per_type_thresholds(data):
    _, tables = data
    t = tables["bcftools"]
    assert {"QUAL_RANK", "GQ_RANK"} <= set(t.columns)
    assert t["QUAL_RANK"].between(0, 1).all()
    ev = feature_columns(t, "evidence_vcf")
    assert "QUAL" not in ev and "GQ" not in ev and "VAF" in ev
    rk = feature_columns(t, "agnostic_vcf_rank")
    assert "QUAL_RANK" in rk and "QUAL" not in rk
    oof, thr = run_cv(t, build_models({"enabled": ["LR"]}), "agnostic_vcf_rank",
                      make_splits(t, "group_kfold", 3), (0.95,), inner_splits=2, threshold_by="VARTYPE")
    assert set(thr["GROUP"]) >= {"SNP"}
    m = summarize(oof)
    snp = m[(m.STRATUM == "VARTYPE") & (m.LEVEL == "SNP")]["FILTER_RECALL"].iloc[0]
    assert snp > 0.85


def test_annotate_strat_cli(data, tmp_path):
    from capf.cli import main
    from capf.table import read_table, write_table

    info, tables = data
    path = tmp_path / "g.tsv.gz"
    write_table(tables["gatk"].drop(columns=[c for c in tables["gatk"].columns if c.startswith("STRAT_")]), path)
    main(["annotate-strat", "--tables", str(path), "--strat", f"HP={info['strat']}"])
    t = read_table(path)
    assert "STRAT_HP" in t.columns and 0 < t["STRAT_HP"].mean() < 1


def test_transfer_metrics_from_file(data, tmp_path):
    from capf.cli import main

    _, tables = data
    pred = run_transfer(tables, build_models({"enabled": ["LR"]}), ["chr20"], "agnostic", (0.99,), inner_splits=2)
    path = tmp_path / "transfer_predictions.tsv.gz"
    pred.to_csv(path, sep="\t", index=False)
    main(["transfer-metrics", "--predictions", str(path), "--out", str(tmp_path / "m.tsv")])
    m = pd.read_csv(tmp_path / "m.tsv", sep="\t")
    direct = summarize_transfer(pred)
    assert len(m) == len(direct)
    assert np.allclose(m["FALSE_CALL_AP"].to_numpy(), direct["FALSE_CALL_AP"].to_numpy(), atol=1e-6)


def test_transfer_feature_space_is_per_pair(data):
    """A caller that does not report a feature must not remove it from
    transfer pairs it is not part of (regression: sparse Octopus VCF)."""
    _, tables = data
    tables = {c: t.copy() for c, t in tables.items()}
    sparse = sorted(tables)[-1]
    tables[sparse]["VAF"] = np.nan
    pred = run_transfer(tables, build_models({"enabled": ["LR"]}), ["chr20"], "harmonized",
                        (0.99,), inner_splits=2)
    nf = pred.groupby(["TRAIN_ON", "CALLER"], observed=True)["N_FEATURES"].first()
    others = [c for c in tables if c != sparse]
    full = nf[(others[0], others[1])]
    assert nf[(others[0], others[0])] == full
    assert nf[(others[0], sparse)] == full - 1
    assert nf[(sparse, others[0])] == full - 1
    m = summarize_transfer(pred)
    assert "N_FEATURES" in m.columns


def test_reassess_regions_and_fp_ca(data, tmp_path):
    """Saved predictions re-evaluated on a region subset and with FP_CA
    counted as true calls; no model is refitted."""
    import yaml

    from capf.cli import main
    from capf.table import write_table

    _, tables = data
    path = tmp_path / "bcftools.tsv.gz"
    write_table(tables["bcftools"], path)
    cfg = {"models": {"enabled": ["LR"]},
           "evaluation": {"feature_sets": ["harmonized"], "split": "group_kfold", "n_splits": 2,
                          "inner_splits": 2, "sensitivities": [0.99], "n_boot": 20,
                          "contrasts": [["harmonized/LR", "baseline/QUAL"]]}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["evaluate", "--tables", str(path), "--config", str(cfg_path), "--out", str(tmp_path / "ev")])
    chrom = str(tables["bcftools"]["CHROM"].iloc[0])
    for mode in ("negative", "positive", "exclude"):
        out = tmp_path / f"re_{mode}"
        main(["reassess", "--eval", str(tmp_path / "ev"), "--regions", chrom, "--fp-ca", mode,
              "--tables", str(path), "--config", str(cfg_path), "--out", str(out)])
        m = pd.read_csv(out / "metrics.tsv", sep="\t")
        assert set(m["FP_CA"]) == {mode}
        counts = pd.read_csv(out / "fp_ca_counts.tsv", sep="\t")
        assert counts.loc[counts["VARTYPE"] == "ALL", "N_FP_CA"].iloc[0] > 0
        assert (out / "stats" / "contrasts.tsv").exists()
    n = {mode: pd.read_csv(tmp_path / f"re_{mode}" / "metrics.tsv", sep="\t").query(
        "STRATUM == 'ALL' and MODEL == 'LR'")["N_FALSE"].iloc[0] for mode in ("negative", "positive", "exclude")}
    assert n["positive"] == n["exclude"] < n["negative"]


def test_evaluate_fp_ca_conventions(data, tmp_path):
    import yaml

    from capf.cli import apply_fp_ca, main
    from capf.table import write_table

    _, tables = data
    t = tables["gatk"]
    n_ca = int((t["ENGINE_CALL"].astype(str) == "FP_CA").sum())
    assert n_ca > 0
    assert apply_fp_ca(t, "positive")["LABEL"].sum() == t["LABEL"].sum() + n_ca
    assert len(apply_fp_ca(t, "exclude")) == len(t) - n_ca
    path = tmp_path / "gatk.tsv.gz"
    write_table(t, path)
    cfg = {"models": {"enabled": ["LR", "GM"]},
           "evaluation": {"feature_sets": ["harmonized"], "n_splits": 2, "inner_splits": 2,
                          "sensitivities": [0.99], "n_boot": 10}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["evaluate", "--tables", str(path), "--config", str(cfg_path), "--models", "LR",
          "--fp-ca", "exclude", "--out", str(tmp_path / "ev")])
    m = pd.read_csv(tmp_path / "ev" / "metrics.tsv", sep="\t")
    assert set(m["MODEL"]) - {"QUAL", "CALLER_FILTER", "HARD_FILTER"} == {"LR"}
    assert m.query("STRATUM == 'ALL'")["N"].iloc[0] == len(t) - n_ca


def test_external_refuses_missing_features(data, tmp_path):
    """Test tables without a training feature (e.g. no STRAT_ columns) must
    stop the run instead of silently fitting a reduced model."""
    import yaml

    from capf.cli import main
    from capf.table import write_table

    _, tables = data
    t = tables["gatk"]
    tr, te = tmp_path / "tr.tsv.gz", tmp_path / "te.tsv.gz"
    write_table(t, tr)
    from capf.models import feature_columns

    dropped = feature_columns(t, "agnostic_vcf")[-1]
    write_table(t.drop(columns=[dropped]), te)
    cfg = {"models": {"enabled": ["LR"]}, "evaluation": {"inner_splits": 2, "sensitivities": [0.99]}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    args = ["external", "--train", str(tr), "--config", str(cfg_path), "--feature-sets", "agnostic_vcf"]
    with pytest.raises(SystemExit):
        main(args + ["--test", str(te), "--out", str(tmp_path / "x1")])
    main(args + ["--test", str(tr), "--out", str(tmp_path / "x2")])
    m = pd.read_csv(tmp_path / "x2" / "external_metrics.tsv", sep="\t")
    assert m["N_FEATURES"].notna().all()


def test_conformal_threshold_coverage():
    """Split-conformal threshold: coverage >= target for exchangeable true
    calls, averaged over many calibration/test draws."""
    from capf.evaluation import threshold_at_sensitivity

    rng = np.random.default_rng(0)
    target, n_cal, hits = 0.9, 50, []
    for _ in range(2000):
        cal, new = rng.normal(size=n_cal), rng.normal()
        t = threshold_at_sensitivity(np.ones(n_cal), cal, target, conformal=True)
        hits.append(new >= t)
    assert np.mean(hits) >= target - 0.01
    # too few calibration positives for the target: keep everything
    assert threshold_at_sensitivity(np.ones(10), rng.normal(size=10), 0.99, conformal=True) == -np.inf


def test_quantile_rule_invariant_to_monotone_shift():
    """Label-free quantile matching gives the same decisions after a
    strictly increasing transformation of the test scores."""
    from capf.evaluation import decide_quantile

    rng = np.random.default_rng(1)
    y = (rng.random(5000) > 0.03).astype(int)
    ref = rng.normal(size=5000) + 2 * y
    vt_tr = np.where(rng.random(5000) < 0.8, "SNP", "INDEL")
    test = rng.normal(size=3000) + 2 * (rng.random(3000) > 0.03)
    vt_te = np.where(rng.random(3000) < 0.8, "SNP", "INDEL")
    k1, r1 = decide_quantile(y, ref, vt_tr, test, vt_te, 0.99, by="VARTYPE")
    k2, _ = decide_quantile(y, ref, vt_tr, np.exp(3 * test) + 5, vt_te, 0.99, by="VARTYPE")
    assert np.array_equal(k1, k2)
    assert 0 < 1 - k1.mean() < 0.2 and set(r1) == {"SNP", "INDEL"}


def test_evaluate_conformal_and_external_modes(data, tmp_path):
    import yaml

    from capf.cli import main
    from capf.table import write_table

    _, tables = data
    path = tmp_path / "gatk.tsv.gz"
    write_table(tables["gatk"], path)
    cfg = {"models": {"enabled": ["LR"]},
           "evaluation": {"feature_sets": ["harmonized"], "n_splits": 2, "inner_splits": 2,
                          "sensitivities": [0.9], "audit_sensitivity": 0.9, "n_boot": 10,
                          "threshold_by": "VARTYPE"}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["evaluate", "--tables", str(path), "--config", str(cfg_path),
          "--threshold-source", "conformal", "--out", str(tmp_path / "ev")])
    assert (tmp_path / "ev" / "metrics.tsv").exists()
    main(["external", "--train", str(path), "--test", str(path), "--config", str(cfg_path),
          "--feature-sets", "harmonized", "--thresholds", "inner_cv", "quantile", "conformal",
          "--out", str(tmp_path / "ex")])
    m = pd.read_csv(tmp_path / "ex" / "external_metrics.tsv", sep="\t")
    assert set(m["THRESHOLD"]) == {"inner_cv", "quantile", "conformal"}
    d = pd.read_csv(tmp_path / "ex" / "shift_diagnostics.tsv", sep="\t")
    assert {"TRUE_KS", "FALSE_FRACTION_TEST"} <= set(d.columns)


def test_learning_curve_and_importance(data, tmp_path):
    import yaml

    from capf.cli import main
    from capf.extras import feature_family
    from capf.table import write_table

    _, tables = data
    path = tmp_path / "bcftools.tsv.gz"
    write_table(tables["bcftools"], path)
    cfg = {"models": {"enabled": ["LR", "LGB"], "LGB": {"n_estimators": 20}},
           "evaluation": {"n_splits": 2}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["learning-curve", "--tables", str(path), "--config", str(cfg_path), "--models", "LR",
          "--feature-sets", "harmonized", "--fractions", "0.2", "1", "--repeats", "2",
          "--out", str(tmp_path / "lc")])
    lc = pd.read_csv(tmp_path / "lc" / "learning_curve.tsv", sep="\t")
    assert len(lc) == 3 and lc["FALSE_CALL_AP"].between(0, 1).all()
    assert lc.query("FRACTION == 1")["N_TRAIN_MEAN"].iloc[0] > lc.query("FRACTION == 0.2")["N_TRAIN_MEAN"].max()
    main(["importance", "--tables", str(path), "--config", str(cfg_path), "--model", "LGB",
          "--feature-sets", "agnostic_vcf_rank", "--repeats", "2", "--out", str(tmp_path / "im")])
    im = pd.read_csv(tmp_path / "im" / "importance.tsv", sep="\t")
    fam = set(im.query("KIND == 'family'")["NAME"])
    assert "caller_score" in fam and "vcf_evidence" in fam
    assert feature_family("QUAL_RANK") == "caller_score" and feature_family("BAM_VAF") == "read_evidence"


def test_annotate_score_and_external_baseline(data, tmp_path):
    """An external filter's score is imported from a VCF, never used as a
    feature, and evaluated as a baseline in evaluate and external."""
    import yaml

    from capf.cli import main
    from capf.models import feature_columns
    from capf.table import read_table, write_table

    _, tables = data
    t = tables["gatk"]
    path = tmp_path / "gatk.tsv.gz"
    write_table(t, path)
    vcf = tmp_path / "x.vcf"
    chrom = str(t["CHROM"].iloc[0])
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom},length=100000000>\n")
        fh.write('##INFO=<ID=VQSLOD,Number=1,Type=Float,Description="x">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        rows = t.sort_values("POS").head(len(t) // 2)
        for r in rows.itertuples():
            fh.write(f"{r.CHROM}\t{r.POS}\t.\t{r.REF}\t{r.ALT}\t.\t.\tVQSLOD={2.0 * r.LABEL - 1:.1f}\n")
    main(["annotate-score", "--vcf", str(vcf), "--tags", "VQSLOD", "--tables", str(path)])
    t2 = read_table(path)
    assert t2["XSCORE_VQSLOD"].notna().sum() == len(rows)
    assert not any(c.startswith("XSCORE_") for c in feature_columns(t2, "all"))
    cfg = {"models": {"enabled": ["LR"]},
           "evaluation": {"feature_sets": ["harmonized"], "n_splits": 2, "inner_splits": 2,
                          "sensitivities": [0.9], "audit_sensitivity": 0.9, "n_boot": 10}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["evaluate", "--tables", str(path), "--config", str(cfg_path), "--out", str(tmp_path / "ev")])
    m = pd.read_csv(tmp_path / "ev" / "metrics.tsv", sep="\t")
    assert "VQSLOD" in set(m["MODEL"])
    main(["external", "--train", str(path), "--test", str(path), "--config", str(cfg_path),
          "--feature-sets", "harmonized", "--thresholds", "inner_cv", "quantile", "--out", str(tmp_path / "ex")])
    e = pd.read_csv(tmp_path / "ex" / "external_metrics.tsv", sep="\t")
    assert {"VQSLOD", "QUAL"} <= set(e["MODEL"])


def test_transfer_quantile_and_sources(data):
    from capf.evaluation import run_transfer

    _, tables = data
    callers = sorted(tables)
    pred = run_transfer(tables, build_models({"enabled": ["LR"]}), ["chr20"], "harmonized", (0.99,),
                        inner_splits=2, sources=[f"ALL_BUT_{callers[0]}"])
    assert set(pred["TRAIN_ON"]) == {f"ALL_BUT_{callers[0]}"}
    assert set(pred["CALLER"]) == {callers[0]}
    assert set(pred["THRESHOLD"]) == {"inner_cv", "quantile"}
    m = summarize_transfer(pred)
    assert set(m["THRESHOLD"]) == {"inner_cv", "quantile"}


def test_transfer_group_source_to_unseen_caller(data):
    from capf.evaluation import run_transfer

    _, tables = data
    callers = sorted(tables)
    group = "+".join(callers[:-1])
    pred = run_transfer(tables, build_models({"enabled": ["LR"]}), ["chr20"], "harmonized", (0.99,),
                        inner_splits=2, sources=[group])
    assert set(pred["TRAIN_ON"]) == {group}
    assert set(pred["CALLER"]) == {callers[-1]}



def test_external_fp_ca_exclude(data, tmp_path):
    import yaml

    from capf.cli import main
    from capf.table import write_table

    _, tables = data
    t = tables["gatk"]
    path = tmp_path / "gatk.tsv.gz"
    write_table(t, path)
    cfg = {"models": {"enabled": ["LR"]}, "evaluation": {"inner_splits": 2, "sensitivities": [0.9]}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["external", "--train", str(path), "--test", str(path), "--config", str(cfg_path),
          "--feature-sets", "harmonized", "--fp-ca", "exclude", "--out", str(tmp_path / "ex")])
    m = pd.read_csv(tmp_path / "ex" / "external_metrics.tsv", sep="\t")
    n_ca = int((t["ENGINE_CALL"].astype(str) == "FP_CA").sum())
    assert m.query("VARTYPE == 'ALL'")["N"].iloc[0] == len(t) - n_ca


def test_external_two_training_samples_and_pass_rule(data, tmp_path):
    """Leave-one-individual-out: two training tables of the same caller are
    stacked; a binary external score is used as a fixed keep rule."""
    import yaml

    from capf.cli import main
    from capf.table import write_table

    _, tables = data
    t = tables["gatk"].copy()
    t["XSCORE_VQSR_PASS"] = (t["LABEL"] == 1).astype(float)
    a, b = t.copy(), t.copy()
    a["SAMPLE"], b["SAMPLE"] = "S1", "S2"
    pa, pb = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz"
    write_table(a, pa)
    write_table(b, pb)
    cfg = {"models": {"enabled": ["LR"]}, "evaluation": {"inner_splits": 2, "sensitivities": [0.9]}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["external", "--train", str(pa), str(pb), "--test", str(pa), "--config", str(cfg_path),
          "--feature-sets", "harmonized", "--thresholds", "inner_cv", "quantile", "--out", str(tmp_path / "ex")])
    m = pd.read_csv(tmp_path / "ex" / "external_metrics.tsv", sep="\t")
    assert m["TRAIN_ON"].str.startswith("S1+S2").all()
    p = m.query("MODEL == 'VQSR_PASS' and VARTYPE == 'ALL'")
    assert (p["FP_REMOVED"] == 1).all() and (p["FILTER_RECALL"] == 1).all()


def test_external_drops_missing_native_only(data, tmp_path):
    import yaml

    from capf.cli import main
    from capf.models import feature_columns
    from capf.table import write_table

    _, tables = data
    t = tables["gatk"]
    native = feature_columns(t, "native")
    tr, te = tmp_path / "tr.tsv.gz", tmp_path / "te.tsv.gz"
    write_table(t, tr)
    write_table(t.drop(columns=[native[0]]), te)
    cfg = {"models": {"enabled": ["LR"]}, "evaluation": {"inner_splits": 2, "sensitivities": [0.9]}}
    cfg_path = tmp_path / "c.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg))
    main(["external", "--train", str(tr), "--test", str(te), "--config", str(cfg_path),
          "--feature-sets", "native", "--out", str(tmp_path / "ex")])
    m = pd.read_csv(tmp_path / "ex" / "external_metrics.tsv", sep="\t")
    assert (m.query("FEATURE_SET == 'native'")["N_FEATURES"] == len(native) - 1).all()


def test_paper_table_latex_and_macros(tmp_path):
    from capf.paper import Results, Table

    df = pd.DataFrame({"GATK": [0.9271, np.nan], "Octopus": [0.5, 0.25]}, index=["agnostic", "native"])
    t = Table("chr20", df, "Caption.", "tab:x")
    tex = t.latex()
    assert "\\toprule" in tex and "0.927" in tex and "--" in tex
    macros = t.macros()
    assert any("capf@chr20@agnostic@GATK" in m and "{0.927}" in m for m in macros)
    assert not any("capf@chr20@native@GATK" in m for m in macros)
    p = tmp_path / "a" / "m.tsv"
    p.parent.mkdir()
    df.to_csv(p, sep="\t")
    r = Results(tmp_path)
    r.tsv("a/m.tsv")
    assert list(r.used) == ["a/m.tsv"]
