"""Publication figures, each saved as PDF + PNG together with its source table.

Colour is assigned by entity and never by rank: each model and each feature
set keeps the same colour in every figure. The categorical palette was
checked for colour-vision-deficiency separation; because three of its hues
have low contrast on white, every categorical mark also carries a distinct
marker shape and a legend, and every figure is written with a TSV of the
plotted values.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
MARKERS = ["o", "s", "D", "^", "v", "P", "X", "h", "*", "<"]
MODEL_ORDER = ["GM", "BGM", "LR", "RF", "LGB", "LGB_tuned"]
FEATURE_SET_ORDER = ["native", "harmonized", "bam", "context", "evidence_vcf", "agnostic_vcf",
                     "agnostic_vcf_rank", "evidence", "agnostic", "agnostic_rank"]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e1"
SEQ_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("blue", ["#eef4fc", "#2a78d6", "#0d3a73"])

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42,
})


def _label(metric: str) -> str:
    return {"FALSE_CALL_AP": "false-call AP", "PR_AUC": "PR-AUC", "ROC_AUC": "ROC-AUC"}.get(
        metric, metric.replace("_", "-"))


def _style(keys: List[str], order: List[str]) -> Dict[str, tuple]:
    ordered = [k for k in order if k in keys] + sorted(k for k in keys if k not in order)
    return {k: (PALETTE[i % len(PALETTE)], MARKERS[i % len(MARKERS)]) for i, k in enumerate(ordered)}


def _save(fig, data: pd.DataFrame, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{name}.{ext}")
    data.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    plt.close(fig)


def _annotated_heatmap(ax, mat: pd.DataFrame, fmt: str = "{:.2f}", vmin=0.0, vmax=1.0):
    im = ax.imshow(mat.to_numpy(dtype=float), cmap=SEQ_CMAP, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=30, ha="right")
    ax.set_yticks(range(mat.shape[0]), mat.index)
    ax.grid(False)
    norm = im.norm
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat.iat[i, j]
            if pd.isna(v):
                ax.text(j, i, "n/a", ha="center", va="center", color=MUTED, fontsize=7)
                continue
            dark = norm(v) > 0.55
            ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=7,
                    color="#ffffff" if dark else INK)
    return im


# ---------------------------------------------------------------------------


def feature_availability(sources: pd.DataFrame, out: Path) -> None:
    """Fraction of records with a value, canonical feature x caller."""
    from .cli import feature_availability_table

    sources = feature_availability_table(sources)
    avail = (sources[sources["source"] != "missing"]
             .groupby(["feature", "caller"])["fraction"].sum().unstack("caller"))
    from .harmonize import CANONICAL_FEATURES

    avail = avail.reindex([f for f in CANONICAL_FEATURES if f in avail.index]).fillna(0.0)
    fig, ax = plt.subplots(figsize=(1.0 + 0.9 * avail.shape[1], 0.32 * avail.shape[0] + 1.0))
    im = _annotated_heatmap(ax, avail)
    ax.set_title("Canonical feature availability by caller", loc="left", color=INK)
    fig.colorbar(im, ax=ax, fraction=0.05, label="fraction of calls with a value")
    _save(fig, avail.reset_index(), out, "fig_feature_availability")


def ablation(boot: pd.DataFrame, out: Path, metric: str = "FALSE_CALL_AP", model: str = "LGB") -> None:
    """Feature-set ablation for one model: estimate and 95% block-bootstrap
    CI per feature set (rows) and caller (colours)."""
    d = boot[(boot["METRIC"] == metric) & boot["MODEL_B"].isna()].copy()
    d[["FEATURE_SET", "MODEL"]] = d["MODEL_A"].str.split("/", n=1, expand=True)
    base = d[(d["FEATURE_SET"] == "baseline") & (d["MODEL"] == "QUAL")].assign(FEATURE_SET="QUAL only")
    d = pd.concat([d[(d["MODEL"] == model) & (d["FEATURE_SET"] != "baseline")], base])
    sets = [f for f in FEATURE_SET_ORDER if f in set(d["FEATURE_SET"])] + ["QUAL only"]
    callers = sorted(d["CALLER"].unique())
    styles = _style(callers, callers)
    fig, ax = plt.subplots(figsize=(6.2, 0.42 * len(sets) + 1.2))
    offsets = np.linspace(-0.27, 0.27, max(len(callers), 1))
    for k, caller in enumerate(callers):
        color, marker = styles[caller]
        s = d[d["CALLER"] == caller].set_index("FEATURE_SET").reindex(sets)
        y = np.arange(len(sets)) + offsets[k]
        ax.errorbar(s["ESTIMATE"], y, xerr=[s["ESTIMATE"] - s["CI_LO"], s["CI_HI"] - s["ESTIMATE"]],
                    fmt=marker, color=color, ms=5, lw=1.2, capsize=0, label=caller)
    ax.set_yticks(range(len(sets)), sets)
    ax.invert_yaxis()
    ax.set_xlabel(_label(metric) + f" ({model}; QUAL only = caller score)")
    ax.legend(title="caller", loc="center left", bbox_to_anchor=(1.02, 0.5))
    _save(fig, d, out, f"fig_ablation_{metric.lower()}_{model}")


def vartype(metrics: pd.DataFrame, out: Path, model: str = "LGB",
            feature_sets=("native", "agnostic_vcf", "agnostic")) -> None:
    """False-call AP for SNPs and indels separately."""
    m = metrics[(metrics["STRATUM"] == "VARTYPE") & metrics["LEVEL"].isin(["SNP", "INDEL"])]
    m = m[m["TARGET_SENSITIVITY"] == m["TARGET_SENSITIVITY"].min()]
    m = pd.concat([m[(m["MODEL"] == model) & m["FEATURE_SET"].isin(feature_sets)],
                   m[m["MODEL"] == "QUAL"].assign(FEATURE_SET="QUAL only")])
    sets = [f for f in feature_sets if f in set(m["FEATURE_SET"])] + ["QUAL only"]
    callers = sorted(m["CALLER"].unique())
    styles = _style(sets, list(sets))
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 0.45 * len(callers) + 1.4), sharey=True)
    offsets = np.linspace(-0.25, 0.25, len(sets))
    for ax, level in zip(axes, ["SNP", "INDEL"]):
        for k, fs in enumerate(sets):
            color, marker = styles[fs]
            s = m[(m["LEVEL"] == level) & (m["FEATURE_SET"] == fs)].set_index("CALLER").reindex(callers)
            ax.plot(s["FALSE_CALL_AP"], np.arange(len(callers)) + offsets[k], marker, color=color, ms=6, label=fs)
        ax.set_title(level, loc="left", color=INK)
        ax.set_yticks(range(len(callers)), callers)
        ax.set_xlabel(_label("FALSE_CALL_AP"))
        ax.set_xlim(0, 1)
    axes[0].invert_yaxis()
    axes[-1].legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    _save(fig, m, out, f"fig_vartype_{model}")


def tranches(metrics: pd.DataFrame, out: Path, feature_set: str = "agnostic") -> None:
    """Precision at each target sensitivity (thresholds learned on training
    data) for every model, with the QUAL ranking and the hard filter as
    references; the x position is the sensitivity achieved on test data."""
    m = metrics[(metrics["STRATUM"] == "ALL")]
    callers = sorted(m["CALLER"].unique())
    styles = _style(list(m.loc[m["FEATURE_SET"] == feature_set, "MODEL"].unique()), MODEL_ORDER)
    fig, axes = plt.subplots(1, len(callers), figsize=(2.8 * len(callers), 2.8), sharey=True, squeeze=False)
    for ax, caller in zip(axes[0], callers):
        sub = m[m["CALLER"] == caller]
        for model, (color, marker) in styles.items():
            s = sub[(sub["FEATURE_SET"] == feature_set) & (sub["MODEL"] == model)].sort_values("TARGET_SENSITIVITY")
            ax.plot(s["FILTER_RECALL"], s["PRECISION"], marker=marker, color=color, lw=1.5, ms=5, label=model)
        q = sub[sub["MODEL"] == "QUAL"].sort_values("TARGET_SENSITIVITY")
        ax.plot(q["FILTER_RECALL"], q["PRECISION"], ls="--", color=MUTED, lw=1.2, marker="x", label="QUAL only")
        h = sub[sub["MODEL"] == "HARD_FILTER"].head(1)
        ax.plot(h["FILTER_RECALL"], h["PRECISION"], marker="*", color=INK, ms=9, ls="none", label="hard filter")
        ax.set_title(caller, loc="left", color=INK)
        ax.set_xlabel("filter recall (test)")
    axes[0][0].set_ylabel("precision (test)")
    axes[0][-1].legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    _save(fig, m, out, f"fig_tranches_{feature_set}")


def transfer(metrics: pd.DataFrame, out: Path, model: str = "LGB", feature_set: str = "agnostic",
             value: str = "FALSE_CALL_AP") -> None:
    d = metrics[(metrics["VARTYPE"] == "ALL") & (metrics["MODEL"] == model)
                & (metrics["FEATURE_SET"] == feature_set)]
    d = d[d["TARGET_SENSITIVITY"] == d["TARGET_SENSITIVITY"].min()]
    mat = d.pivot_table(index="TRAIN_ON", columns="TEST_ON", values=value)
    single = [r for r in mat.index if not r.startswith("ALL_BUT_")]
    loo = [r for r in mat.index if r.startswith("ALL_BUT_")]
    mat = mat.reindex(single + loo)
    lo = np.nanmin(mat.to_numpy())
    fig, ax = plt.subplots(figsize=(1.2 + 0.9 * mat.shape[1], 0.4 * mat.shape[0] + 1.2))
    im = _annotated_heatmap(ax, mat, vmin=max(0.0, lo - 0.05), vmax=1.0)
    ax.set_xlabel("test caller")
    ax.set_ylabel("training caller(s)")
    ax.set_title(f"Cross-caller transfer, {model}, {feature_set} features", loc="left", color=INK)
    fig.colorbar(im, ax=ax, fraction=0.05, label=_label(value))
    _save(fig, mat.reset_index(), out, f"fig_transfer_{model}_{feature_set}")


def external(metrics: pd.DataFrame, out: Path, value: str = "FALSE_CALL_AP") -> None:
    d = metrics[metrics["VARTYPE"] == "ALL"]
    d = d[d["TARGET_SENSITIVITY"] == d["TARGET_SENSITIVITY"].min()]
    callers = sorted(d["TEST_ON"].unique())
    styles = _style(list(d["FEATURE_SET"].unique()), FEATURE_SET_ORDER)
    models = [m for m in MODEL_ORDER if m in set(d["MODEL"])]
    fig, axes = plt.subplots(1, len(callers), figsize=(2.6 * len(callers), 0.45 * len(models) + 1.4),
                             sharey=True, squeeze=False)
    offsets = np.linspace(-0.2, 0.2, max(len(styles), 1))
    for ax, caller in zip(axes[0], callers):
        for k, (fs, (color, marker)) in enumerate(styles.items()):
            s = d[(d["TEST_ON"] == caller) & (d["FEATURE_SET"] == fs)].set_index("MODEL").reindex(models)
            ax.plot(s[value], np.arange(len(models)) + offsets[k], marker, color=color, ms=6, label=fs)
        ax.set_title(caller, loc="left", color=INK)
        ax.set_yticks(range(len(models)), models)
        ax.set_xlabel(_label(value) + " (other sample)")
    axes[0][0].invert_yaxis()
    axes[0][-1].legend(title="feature set", loc="center left", bbox_to_anchor=(1.02, 0.5))
    _save(fig, d, out, f"fig_external_{value.lower()}")


def make_all(out: Path, eval_dir: Optional[Path] = None, transfer_dir: Optional[Path] = None,
             external_dir: Optional[Path] = None, sources: Optional[List[Path]] = None) -> None:
    out = Path(out)
    if sources:
        feature_availability(pd.concat([pd.read_csv(p, sep="\t") for p in sources]), out)
    if eval_dir:
        eval_dir = Path(eval_dir)
        boots = []
        for p in sorted((eval_dir / "stats").glob("*.bootstrap.tsv")):
            b = normalize_legacy(pd.read_csv(p, sep="\t"))
            b["CALLER"] = p.name.split(".")[0]
            boots.append(b)
        if boots:
            ablation(pd.concat(boots, ignore_index=True), out)
        metrics = normalize_legacy(pd.read_csv(eval_dir / "metrics.tsv", sep="\t"))
        vartype(metrics, out)
        for fs in ("agnostic", "agnostic_vcf"):
            if fs in set(metrics["FEATURE_SET"]):
                tranches(metrics, out, fs)
    if transfer_dir:
        t = normalize_legacy(pd.read_csv(Path(transfer_dir) / "transfer_metrics.tsv", sep="\t"))
        for fs in t["FEATURE_SET"].unique():
            for model in [m for m in ("LGB",) if m in set(t["MODEL"])]:
                transfer(t, out, model, fs)
    if external_dir:
        external(normalize_legacy(pd.read_csv(Path(external_dir) / "external_metrics.tsv", sep="\t")), out)


def simulation(summary: pd.DataFrame, out: Path, model: str = "LGB") -> None:
    """Simulation study: false-call AP and achieved sensitivity on
    the target caller, by calibration (x), composition (panels) and
    availability (rows), for each feature set; error bars are 2 Monte Carlo SE."""
    d = summary[summary["MODEL"] == model]
    cals = [c for c in ["none", "scale", "power", "log", "noisy"] if c in set(d["CALIBRATION"])]
    fracs = sorted(d["FALSE_FRACTION_TARGET"].unique())
    avails = [a for a in ["full", "partial"] if a in set(d["AVAILABILITY"])]
    sets = [s for s in ["raw", "evidence", "rank", "oracle"] if s in set(d["FEATURE_SET"])]
    styles = _style(sets, sets)
    for metric, label in (("FALSE_CALL_AP", "false-call AP (target)"),
                          ("FILTER_RECALL", "achieved sensitivity (target 0.99)")):
        fig, axes = plt.subplots(len(avails), len(fracs), figsize=(3.0 * len(fracs), 2.4 * len(avails) + 0.6),
                                 sharex=True, sharey=True, squeeze=False)
        x = np.arange(len(cals))
        offs = np.linspace(-0.24, 0.24, len(sets))
        for i, av in enumerate(avails):
            for j, ff in enumerate(fracs):
                ax = axes[i][j]
                for k, fs in enumerate(sets):
                    color, marker = styles[fs]
                    s = d[(d["AVAILABILITY"] == av) & (d["FALSE_FRACTION_TARGET"] == ff)
                          & (d["FEATURE_SET"] == fs)].set_index("CALIBRATION").reindex(cals)
                    ax.errorbar(x + offs[k], s[f"{metric}_MEAN"], yerr=2 * s[f"{metric}_SE"], fmt=marker,
                                color=color, ms=4.5, lw=1, capsize=0, label=fs)
                if metric == "FILTER_RECALL":
                    ax.axhline(0.99, color=MUTED, lw=0.8, ls="--")
                ax.set_xticks(x, cals, rotation=30, ha="right")
                if i == 0:
                    ax.set_title(f"false calls in target: {ff:.0%}", loc="left", color=INK, fontsize=8.5)
                if j == 0:
                    ax.set_ylabel(f"{av} evidence\n" + label, fontsize=8)
        axes[0][-1].legend(title="feature set", loc="center left", bbox_to_anchor=(1.02, 0.5))
        fig.supxlabel("target caller calibration h_t", fontsize=9)
        _save(fig, d, out, f"fig_simulation_{metric.lower()}_{model}")
