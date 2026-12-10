"""Tables, figures and in-text numbers of the manuscript, generated from the
summary result files only (no predictions, no feature tables).

``capf paper --results reproduce/results --out paper/generated`` writes

* ``tables/*.tex``   booktabs tables (``\\input`` them in the manuscript)
* ``tables/*.tsv``   the same tables as plain data
* ``figures/*.pdf``  vector figures (and ``.png`` previews)
* ``numbers.tex``    every table cell as a macro, ``\\capf{table}{row}{column}``,
                     so that numbers in the text are read from the results
                     rather than typed
* ``inputs.tsv``     md5 of every result file used

Each table/figure is produced by one small function listing the result files
it reads, so any number in the paper can be traced to a file and a command
(see docs/methods_traceability.md).
"""

from __future__ import annotations

import hashlib
import logging
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

CALLERS = ["bcftools", "freebayes", "gatk", "octopus"]
CALLER_LABEL = {"bcftools": "bcftools", "freebayes": "FreeBayes", "gatk": "GATK", "octopus": "Octopus",
                "clair3": "Clair3", "deepvariant": "DeepVariant"}
FS_LABEL = {
    "native": "Native annotations",
    "harmonized": "Harmonised VCF evidence + caller scores",
    "context": "Sequence context + GIAB strata",
    "evidence_vcf": "VCF evidence + context (no caller scores)",
    "agnostic_vcf": "VCF evidence + context + caller scores",
    "agnostic_vcf_rank": "VCF evidence + context + caller-score ranks",
    "bam": "Read evidence (BAM) only",
    "evidence": "VCF + read evidence + context (no caller scores)",
    "agnostic": "VCF + read evidence + context + caller scores",
    "agnostic_rank": "VCF + read evidence + context + caller-score ranks",
}
BASELINE_LABEL = {"QUAL": "QUAL", "HARD_FILTER": "GATK hard filter", "CALLER_FILTER": "Caller FILTER",
                  "VQSLOD": "VQSR (VQSLOD)", "VQSR_PASS": "VQSR (PASS)", "CNN_1D": "CNN 1D",
                  "CNN_2D": "CNN 2D"}
RULE_LABEL = {"inner_cv": "Transferred threshold", "conformal": "Split conformal",
              "quantile": "Quantile matching (label-free)"}
# Mauve/burgundy categorical palette, fixed order. Slots 1-4 pass the colour
# checks (lightness band, chroma floor, colour-vision-deficiency and
# normal-vision separation) on all pairs, so the four study callers can
# overlap in a dot plot; slots 5-6 (Clair3, DeepVariant) are only ever shown
# together and pass as a pair. Every series also has its own marker shape.
PALETTE = ["#8c2442",  # burgundy
           "#bd5d9c",  # mauve
           "#5f4b9e",  # plum
           "#ee9ab0",  # dusty rose
           "#a8405f",  # rosewood
           "#8e7fd0",  # lavender
           "#6b6b6b", "#b3b3b3"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
CALLER_STYLE = {c: (PALETTE[i], MARKERS[i]) for i, c in enumerate(CALLERS + ["clair3", "deepvariant"])}
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"


# --------------------------------------------------------------------------- io
class Results:
    """Read-only access to the results directory, recording every file used."""

    def __init__(self, root: Path):
        self.root = Path(root)
        self.used: Dict[str, str] = {}

    def tsv(self, rel: str, **kw) -> pd.DataFrame:
        path = self.root / rel
        if not path.exists():
            raise FileNotFoundError(path)
        self.used[rel] = hashlib.md5(path.read_bytes()).hexdigest()
        from .evaluation import normalize_legacy
        return normalize_legacy(pd.read_csv(path, sep="\t", **kw))

    def has(self, rel: str) -> bool:
        return (self.root / rel).exists()

    def vcfeval(self, sample: str, caller: str, mode: str = "genotype") -> Dict[str, float]:
        rel = f"{sample}/chr20/vcfeval/{caller}.{mode}/summary.txt"
        path = self.root / rel
        self.used[rel] = hashlib.md5(path.read_bytes()).hexdigest()
        # RTG vcfeval summary: Threshold, True-pos-baseline, True-pos-call,
        # False-pos, False-neg, Precision, Sensitivity, F-measure; the "None"
        # row is the whole call set (no score threshold)
        row = next(l.split() for l in path.read_text().splitlines() if l.strip().startswith("None"))
        keys = ["TP-baseline", "TP-call", "FP", "FN", "Precision", "Sensitivity", "F-measure"]
        return dict(zip(keys, map(float, row[1:8])))


def _metric(m: pd.DataFrame, target: float = 0.99, stratum: str = "ALL", level: Optional[str] = None):
    m = m[(m["TARGET_SENSITIVITY"] == target) & (m["STRATUM"] == stratum)]
    if level is not None:
        m = m[m["LEVEL"].astype(str) == level]
    return m


def _rowname(fs: str, model: str) -> str:
    if fs == "baseline":
        return BASELINE_LABEL.get(model, model)
    return FS_LABEL.get(fs, fs)


# ---------------------------------------------------------------------- tables
class Table:
    def __init__(self, key: str, df: pd.DataFrame, caption: str, label: str, digits: int = 3,
                 note: str = ""):
        self.key, self.df, self.caption, self.label, self.digits, self.note = key, df, caption, label, digits, note

    def latex(self) -> str:
        df = self.df
        cols = list(df.columns)
        align = "l" + "r" * len(cols)

        def fmt(v):
            if isinstance(v, (float, np.floating)):
                return "--" if np.isnan(v) else f"{v:.{self.digits}f}"
            if isinstance(v, (int, np.integer)):
                return f"{v:,}".replace(",", "\\,")
            return str(v).replace("_", "\\_").replace("%", "\\%")

        head = " & ".join([""] + [str(c).replace("_", "\\_") for c in cols]) + " \\\\"
        body = []
        for idx, row in df.iterrows():
            name = str(idx).replace("_", "\\_").replace("%", "\\%")
            body.append(" & ".join([name] + [fmt(v) for v in row.values]) + " \\\\")
        note = f"\\par\\smallskip\\footnotesize {self.note}\n" if self.note else ""
        return ("% generated by capf paper; do not edit by hand\n"
                "\\begin{table}[htbp]\n\\centering\n\\small\n"
                f"\\caption{{{self.caption}}}\n\\label{{{self.label}}}\n"
                f"\\begin{{tabular}}{{{align}}}\n\\toprule\n{head}\n\\midrule\n"
                + "\n".join(body) + "\n\\bottomrule\n\\end{tabular}\n" + note + "\\end{table}\n")

    def macros(self) -> List[str]:
        out = []
        for idx, row in self.df.iterrows():
            for c, v in row.items():
                if isinstance(v, (float, np.floating)):
                    if np.isnan(v):
                        continue
                    s = f"{v:.{self.digits}f}"
                elif isinstance(v, (int, np.integer)):
                    s = f"{v:,}".replace(",", "\\,")
                else:
                    s = str(v)
                name = f"capf@{self.key}@{idx}@{c}"
                out.append(f"\\expandafter\\def\\csname {name}\\endcsname{{{s}}}")
        return out


def _by_caller(d: pd.DataFrame, index: str, value: str, callers=CALLERS, colkey="CALLER") -> pd.DataFrame:
    t = d.pivot_table(index=index, columns=colkey, values=value, aggfunc="first")
    t = t[[c for c in callers if c in t.columns]]
    t.columns = [CALLER_LABEL.get(c, c) for c in t.columns]
    return t


def table_within(r: Results, rel: str, key: str, label: str, title: str,
                 feature_sets: Sequence[str], baselines: Sequence[str]) -> Table:
    m = _metric(r.tsv(rel))
    m = m[((m["MODEL"] == "LGB") & m["FEATURE_SET"].isin(feature_sets))
          | ((m["FEATURE_SET"] == "baseline") & m["MODEL"].isin(baselines))]
    m = m.assign(ROW=[_rowname(f, mo) for f, mo in zip(m["FEATURE_SET"], m["MODEL"])])
    order = [FS_LABEL[f] for f in feature_sets] + [BASELINE_LABEL[b] for b in baselines]
    t = _by_caller(m, "ROW", "FALSE_CALL_AP").reindex([o for o in order if o in set(m["ROW"])])
    ff = m.drop_duplicates("CALLER").set_index("CALLER")["FALSE_FRACTION"]
    t.loc["False-call fraction (chance level)"] = [ff.get(c, np.nan) for c in CALLERS if CALLER_LABEL[c] in t.columns]
    return Table(key, t, f"{title} Average precision for false calls (LightGBM unless stated).", label)


def table_contrasts(r: Results, rel: str, key: str, label: str, title: str) -> Table:
    c = r.tsv(rel)
    c = c[c["METRIC"] == "FALSE_CALL_AP"].copy()
    c["Contrast"] = c["A"] + " $-$ " + c["B"]
    c["cell"] = [f"{d:+.3f} [{lo:+.3f}, {hi:+.3f}]{'*' if p < 0.05 else ''}"
                 for d, lo, hi, p in zip(c["DIFF"], c["CI_LO"], c["CI_HI"], c["P_HOLM"])]
    t = c.pivot_table(index="Contrast", columns="CALLER", values="cell", aggfunc="first")
    t = t[[x for x in CALLERS if x in t.columns]]
    t.columns = [CALLER_LABEL[x] for x in t.columns]
    return Table(key, t, f"{title} Difference in average precision for false calls with 95\\% paired "
                 "block-bootstrap interval; * significant after Holm correction.", label,
                 note="Feature sets: " + "; ".join(f"{k} = {v}" for k, v in FS_LABEL.items()) + ".")


def table_external(r: Results) -> Table:
    rows = []
    for held, rel, train in [
        ("HG002", "extra/external_thresholds_HG002/external_metrics.tsv", "HG001"),
        ("HG005", "extra/external_thresholds_HG005/external_metrics.tsv", "HG001"),
        ("HG001", "extra/loio/heldout_HG001/external_metrics.tsv", "HG002+HG005"),
        ("HG002", "extra/loio/heldout_HG002/external_metrics.tsv", "HG001+HG005"),
        ("HG005", "extra/loio/heldout_HG005/external_metrics.tsv", "HG001+HG002"),
    ]:
        m = r.tsv(rel)
        m = m[(m["VARTYPE"] == "ALL") & (m["TARGET_SENSITIVITY"] == 0.99) & (m["THRESHOLD"] == "quantile")
              & (m["MODEL"] == "LGB") & m["FEATURE_SET"].isin(["agnostic", "agnostic_vcf", "native"])]
        for _, x in m.iterrows():
            rows.append({"ROW": f"{held} (train {train}): {x.FEATURE_SET}", "CALLER": x.TEST_ON,
                         "AP": x.FALSE_CALL_AP})
    t = _by_caller(pd.DataFrame(rows), "ROW", "AP")
    return Table("external", t, "External validation on individuals not used for training (chr20). "
                 "Average precision for false calls; operating thresholds by label-free quantile matching.",
                 "tab:external")


def table_thresholds(r: Results) -> Table:
    """Achieved sensitivity (mean over callers) at each target, by threshold rule."""
    rows = []

    def add(setting, m, rule_col="THRESHOLD", fs=("agnostic", "agnostic_vcf_rank"), callers_col="TEST_ON"):
        m = m[(m["VARTYPE"] == "ALL") & (m["MODEL"] == "LGB") & m["FEATURE_SET"].isin(fs)]
        for (rule, tgt), g in m.groupby([rule_col, "TARGET_SENSITIVITY"]):
            rows.append({"Setting": setting, "Rule": RULE_LABEL.get(rule, rule), "TARGET": tgt,
                         "min": g["FILTER_RECALL"].min(), "max": g["FILTER_RECALL"].max()})

    def add_within(setting, rel_inner, rel_conf, fs):
        for rule, rel in (("inner_cv", rel_inner), ("conformal", rel_conf)):
            m = r.tsv(rel)
            m = m[(m["STRATUM"] == "ALL") & (m["MODEL"] == "LGB") & (m["FEATURE_SET"] == fs)]
            for tgt, g in m.groupby("TARGET_SENSITIVITY"):
                rows.append({"Setting": setting, "Rule": RULE_LABEL[rule], "TARGET": tgt,
                             "min": g["FILTER_RECALL"].min(), "max": g["FILTER_RECALL"].max()})

    add_within("HG001 chr20 (within sample)", "analysis_HG001_chr20_r2/eval/metrics.tsv",
               "extra/conformal_chr20/metrics.tsv", "agnostic")
    add_within("HG001 genome (within sample)", "WGS/analysis/eval/metrics.tsv",
               "extra/conformal_wgs/metrics.tsv", "agnostic_vcf_rank")
    for s in ("HG002", "HG005"):
        add(f"{s} (new individual)", r.tsv(f"extra/external_thresholds_{s}/external_metrics.tsv"), fs=("agnostic",))
    for d in ("30x", "15x"):
        add(f"HG002 at {d} (new depth)", r.tsv(f"extra/depth/external_HG002_{d}/external_metrics.tsv"),
            fs=("agnostic",))
    t = pd.DataFrame(rows)
    t["cell"] = [f"{a:.3f}--{b:.3f}" for a, b in zip(t["min"], t["max"])]
    t = t[t["TARGET"].isin([0.9, 0.99])]
    order = list(dict.fromkeys(t["Setting"]))
    rules = [RULE_LABEL[k] for k in ("inner_cv", "conformal", "quantile")]
    t = t.pivot_table(index=["Setting", "Rule"], columns="TARGET", values="cell", aggfunc="first")
    t = t.reindex([(a, b) for a in order for b in rules if (a, b) in t.index])
    t.columns = [f"target {c:g}" for c in t.columns]
    t.index = [f"{a}: {b}" for a, b in t.index]
    return Table("thresholds", t, "Achieved sensitivity (range over the four callers) by threshold rule.",
                 "tab:thresholds")


def table_comparison(r: Results, fpca: str) -> Table:
    suf = "" if fpca == "negative" else "_fpca_exclude"
    cols = {}
    wgs_rel = ("extra/comparison/wgs_gatk_vqsr_pass_fpca_negative/metrics.tsv" if fpca == "negative"
               else "extra/comparison/wgs_gatk_vqsr_pass_fpca_exclude/metrics.tsv")
    for name, rel in (("Genome, HG001", wgs_rel), ("chr20, HG001", f"extra/comparison/chr20_gatk_cnn{suf}/metrics.tsv")):
        m = _metric(r.tsv(rel))
        m = m[m["MODEL"] != "CALLER_FILTER"]
        cols[name] = {_rowname(f, mo): ap for f, mo, ap in zip(m["FEATURE_SET"], m["MODEL"], m["FALSE_CALL_AP"])}
    for s in ("HG002", "HG005"):
        m = r.tsv(f"extra/comparison/external_gatk_cnn_{s}{suf}/external_metrics.tsv")
        m = m[(m["VARTYPE"] == "ALL") & (m["TARGET_SENSITIVITY"] == 0.99) & (m["THRESHOLD"] == "quantile")]
        cols[f"{s} (trained HG001)"] = {_rowname(f, mo): ap for f, mo, ap in
                                        zip(m["FEATURE_SET"], m["MODEL"], m["FALSE_CALL_AP"])}
    t = pd.DataFrame(cols)
    order = [FS_LABEL[k] for k in ("agnostic_rank", "agnostic", "agnostic_vcf_rank", "native")] + \
        [BASELINE_LABEL[k] for k in ("CNN_2D", "CNN_1D", "VQSR_PASS", "VQSLOD", "QUAL", "HARD_FILTER")]
    t = t.reindex([o for o in order if o in t.index])
    what = "genotype-only errors counted as false calls" if fpca == "negative" else "genotype-only errors excluded"
    return Table(f"comparison_{fpca}", t, f"Comparison with existing GATK filters ({what}). "
                 "Average precision for false calls; VQSR PASS is a fixed decision, reported in "
                 "Table~\\ref{tab:operating}.", f"tab:comparison_{fpca}")


def table_dl(r: Results) -> Table:
    m = _metric(r.tsv("extra/comparison/chr20_dl_within/metrics.tsv"))
    m = m[((m["MODEL"] == "LGB")) | ((m["FEATURE_SET"] == "baseline") & (m["MODEL"] == "QUAL"))]
    m = m.assign(ROW=["Within caller: " + _rowname(f, mo) for f, mo in zip(m["FEATURE_SET"], m["MODEL"])])
    t1 = _by_caller(m, "ROW", "FALSE_CALL_AP", callers=["clair3", "deepvariant"])
    tr = r.tsv("extra/comparison/transfer_unseen/transfer_metrics.tsv")
    tr = tr[(tr["VARTYPE"] == "ALL") & (tr["TARGET_SENSITIVITY"] == 0.99) & (tr["THRESHOLD"] == "inner_cv")]
    tr = tr.assign(ROW=["Unseen caller: " + FS_LABEL.get(f, f) for f in tr["FEATURE_SET"]])
    t2 = _by_caller(tr, "ROW", "FALSE_CALL_AP", callers=["clair3", "deepvariant"], colkey="TEST_ON")
    t3 = _by_caller(tr.assign(ROW=[x.replace("Unseen caller:", "Unseen caller, sensitivity at 0.99:")
                                   for x in tr["ROW"]]), "ROW", "FILTER_RECALL",
                    callers=["clair3", "deepvariant"], colkey="TEST_ON")
    return Table("dl", pd.concat([t1, t2, t3]), "Deep-learning callers (chr20, HG001). Average precision for "
                 "false calls within each caller and for a model trained on the four study callers and "
                 "applied to a caller never seen in training.", "tab:dl")


def table_e2e(r: Results) -> Table:
    rows = []
    sources = {"gatk": "extra/comparison/external_gatk_cnn_HG002/external_metrics.tsv",
               "clair3": "extra/comparison/external_clair3_HG002/external_metrics.tsv",
               "deepvariant": "extra/comparison/external_deepvariant_HG002/external_metrics.tsv"}
    for c in CALLERS + ["clair3", "deepvariant"]:
        v = r.vcfeval("HG002", c)
        rec0 = v["TP-baseline"] / (v["TP-baseline"] + v["FN"])
        prec0 = v["TP-call"] / (v["TP-call"] + v["FP"])
        rows.append({"Caller": CALLER_LABEL[c], "Filter": "none", "Precision": prec0, "Recall": rec0,
                     "False calls": int(v["FP"])})
        m = r.tsv(sources.get(c, "extra/external_thresholds_HG002/external_metrics.tsv"))
        m = m[(m["TEST_ON"] == c) & (m["VARTYPE"] == "ALL") & (m["TARGET_SENSITIVITY"] == 0.99)
              & (m["THRESHOLD"] == "quantile") & (m["FEATURE_SET"] == "agnostic") & (m["MODEL"] == "LGB")]
        x = m.iloc[0]
        rows.append({"Caller": CALLER_LABEL[c], "Filter": "agnostic model", "Precision": x.PRECISION,
                     "Recall": rec0 * x.FILTER_RECALL, "False calls": int(round(v["FP"] * (1 - x.FP_REMOVED)))})
    t = pd.DataFrame(rows)
    t["F1"] = 2 * t["Precision"] * t["Recall"] / (t["Precision"] + t["Recall"])
    t.index = t["Caller"] + ", " + t["Filter"]
    t = t.drop(columns=["Caller", "Filter"])
    return Table("e2e", t, "End-to-end accuracy on HG002 chr20 against GIAB v4.2.1 (model trained on HG001, "
                 "target sensitivity 0.99, quantile matching). Recall is the caller's recall times the "
                 "filter's sensitivity.", "tab:e2e", digits=4)


def table_coverage(r: Results) -> Table:
    rows = []
    for d, rel in (("46x", "extra/external_thresholds_HG002/external_metrics.tsv"),
                   ("30x", "extra/depth/external_HG002_30x/external_metrics.tsv"),
                   ("15x", "extra/depth/external_HG002_15x/external_metrics.tsv")):
        m = r.tsv(rel)
        m = m[(m["VARTYPE"] == "ALL") & (m["TARGET_SENSITIVITY"] == 0.99) & (m["THRESHOLD"] == "quantile")
              & (((m["MODEL"] == "LGB") & m["FEATURE_SET"].isin(["agnostic", "native"]))
                 | (m["MODEL"] == "QUAL"))]
        for _, x in m.drop_duplicates(["TEST_ON", "FEATURE_SET", "MODEL"]).iterrows():
            rows.append({"ROW": f"{d}: {_rowname(x.FEATURE_SET, x.MODEL)}", "CALLER": x.TEST_ON, "AP": x.FALSE_CALL_AP})
    t = _by_caller(pd.DataFrame(rows), "ROW", "AP")
    return Table("coverage", t, "Robustness to sequencing depth: HG002 chr20 downsampled, models trained on "
                 "HG001 at about 46x and not retrained. Average precision for false calls.", "tab:coverage")


# --------------------------------------------------------------------- figures
def _style():
    import matplotlib as mpl
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    mpl.rcParams.update({
        "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "legend.fontsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.spines.top": False,
        "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.axisbelow": True, "lines.linewidth": 1.6, "lines.markersize": 5, "pdf.fonttype": 42,
        "legend.frameon": False, "figure.dpi": 150})


def _save(fig, out: Path, name: str):
    fig.savefig(out / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(out / f"{name}.png", bbox_inches="tight", dpi=200)
    import matplotlib.pyplot as plt
    plt.close(fig)


def _legend_below(fig, ax, ncol: int):
    """Legend under the figure, outside the plotting area (never over data)."""
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=ncol)


def _dotplot(ax, t: pd.DataFrame, xlabel: str, callers: Sequence[str], jitter: float = 0.12):
    """Rows of t on the y axis, one marker per caller (column)."""
    y = np.arange(len(t))[::-1]
    offs = np.linspace(-jitter, jitter, len(callers)) if len(callers) > 1 else [0]
    for k, c in enumerate(callers):
        lab = CALLER_LABEL[c]
        if lab not in t.columns:
            continue
        col, mk = CALLER_STYLE[c]
        ax.scatter(t[lab].values, y + offs[k], color=col, marker=mk, s=22, label=lab, zorder=3,
                   edgecolors="white", linewidths=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels(t.index)
    ax.set_xlabel(xlabel)
    ax.grid(axis="y", visible=False)


def fig_ablation(r: Results, out: Path):
    import matplotlib.pyplot as plt
    panels = [("HG001 chr20 (genomic-block cross-validation)", "analysis_HG001_chr20_r2/eval/metrics.tsv",
               ["native", "harmonized", "agnostic_vcf", "agnostic_vcf_rank", "evidence", "agnostic", "agnostic_rank"]),
              ("HG001 genome (train chr1-19, test chr20-22; no BAM)", "WGS/analysis/eval/metrics.tsv",
               ["native", "harmonized", "evidence_vcf", "agnostic_vcf", "agnostic_vcf_rank"])]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0), sharex=True)
    for ax, (title, rel, fss) in zip(axes, panels):
        t = table_within(r, rel, "x", "x", "", fss, ["QUAL", "HARD_FILTER"]).df
        t = t.drop(index="False-call fraction (chance level)")
        short = {FS_LABEL[k]: k for k in fss}
        t.index = [short.get(i, i).replace("_", " ") for i in t.index]
        _dotplot(ax, t, "Average precision for false calls", CALLERS)
        ax.set_title(title, loc="left")
        ax.set_xlim(0, 1)
    fig.tight_layout()
    _legend_below(fig, axes[0], 4)
    _save(fig, out, "fig_ablation")


def fig_thresholds(r: Results, out: Path):
    import matplotlib.pyplot as plt
    t = []
    for s, rel in (("HG002", "extra/external_thresholds_HG002/external_metrics.tsv"),
                   ("HG005", "extra/external_thresholds_HG005/external_metrics.tsv"),
                   ("HG002 30x", "extra/depth/external_HG002_30x/external_metrics.tsv"),
                   ("HG002 15x", "extra/depth/external_HG002_15x/external_metrics.tsv")):
        m = r.tsv(rel)
        m = m[(m["VARTYPE"] == "ALL") & (m["MODEL"] == "LGB") & (m["FEATURE_SET"] == "agnostic")]
        t.append(m.assign(SETTING=s))
    t = pd.concat(t)
    rules = ["inner_cv", "conformal", "quantile"]
    rule_color = {"inner_cv": PALETTE[3], "conformal": PALETTE[2], "quantile": PALETTE[0]}
    settings = ["HG002", "HG005", "HG002 30x", "HG002 15x"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    for ax, tgt in zip(axes, (0.9, 0.99)):
        x0 = np.arange(len(settings))
        for k, rule in enumerate(rules):
            g = t[(t["THRESHOLD"] == rule) & (t["TARGET_SENSITIVITY"] == tgt)]
            for i, s in enumerate(settings):
                v = g[g["SETTING"] == s]["FILTER_RECALL"].values
                ax.scatter(np.full(len(v), x0[i] + (k - 1) * 0.22), v, color=rule_color[rule], s=16,
                           marker=MARKERS[k], label=RULE_LABEL[rule] if i == 0 else None, zorder=3,
                           edgecolors="white", linewidths=0.4)
        ax.axhline(tgt, color=INK2, linestyle="--", linewidth=1)
        ax.set_xticks(x0)
        ax.set_xticklabels(settings)
        ax.set_title(f"Target sensitivity {tgt:g}", loc="left")
        ax.set_ylabel("Achieved sensitivity")
        ax.grid(axis="x", visible=False)
    fig.tight_layout()
    _legend_below(fig, axes[0], 3)
    fig.text(0.01, -0.15, "Model trained on HG001 (~46x); one point per caller; dashed line: target.",
             color=INK2, fontsize=7)
    _save(fig, out, "fig_thresholds")


def fig_transfer(r: Results, out: Path):
    import matplotlib.pyplot as plt
    tr = r.tsv("extra/comparison/transfer_unseen/transfer_metrics.tsv")
    tr = tr[(tr["VARTYPE"] == "ALL") & (tr["TARGET_SENSITIVITY"] == 0.99) & (tr["THRESHOLD"] == "inner_cv")]
    fss = ["agnostic", "agnostic_rank", "evidence"]
    names = {"agnostic": "raw caller scores", "agnostic_rank": "caller-score ranks", "evidence": "no caller scores"}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6))
    for ax, (val, lab) in zip(axes, (("FALSE_CALL_AP", "Average precision for false calls"),
                                     ("FILTER_RECALL", "Achieved sensitivity (target 0.99)"))):
        for k, c in enumerate(["clair3", "deepvariant"]):
            col, mk = CALLER_STYLE[c]
            v = [tr[(tr["FEATURE_SET"] == f) & (tr["TEST_ON"] == c)][val].mean() for f in fss]
            ax.scatter(np.arange(3) + (k - 0.5) * 0.15, v, color=col, marker=mk, s=28, label=CALLER_LABEL[c],
                       zorder=3, edgecolors="white", linewidths=0.5)
        ax.set_xticks(range(3))
        ax.set_xticklabels([names[f] for f in fss])
        ax.set_ylabel(lab)
        ax.set_ylim(0, 1.02)
        ax.grid(axis="x", visible=False)
        if val == "FILTER_RECALL":
            ax.axhline(0.99, color=INK2, linestyle="--", linewidth=1)
    axes[0].legend(loc="upper left")
    fig.suptitle("Trained on bcftools, FreeBayes, GATK and Octopus; applied to callers never seen in training",
                 x=0.01, ha="left", fontsize=9)
    fig.tight_layout()
    _save(fig, out, "fig_transfer_unseen")


def fig_comparison(r: Results, out: Path):
    import matplotlib.pyplot as plt
    t = table_comparison(r, "exclude").df
    keep = [FS_LABEL["agnostic"], FS_LABEL["agnostic_vcf_rank"], FS_LABEL["native"], BASELINE_LABEL["CNN_2D"],
            BASELINE_LABEL["CNN_1D"], BASELINE_LABEL["VQSLOD"], BASELINE_LABEL["QUAL"]]
    t = t.reindex([k for k in keep if k in t.index])
    short = {FS_LABEL["agnostic"]: "This work (with BAM)", FS_LABEL["agnostic_vcf_rank"]: "This work (VCF only)",
             FS_LABEL["native"]: "Native annotations (LightGBM)"}
    t.index = [short.get(i, i) for i in t.index]
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    y = np.arange(len(t))[::-1]
    for k, col in enumerate(t.columns):
        ax.scatter(t[col].values, y + (k - 1.5) * 0.12, color=PALETTE[k], marker=MARKERS[k], s=20, label=col,
                   zorder=3, edgecolors="white", linewidths=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels(t.index)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Average precision for false calls (GATK calls)")
    ax.grid(axis="y", visible=False)
    ax.set_title("Comparison with existing GATK filters (genotype-only errors excluded)", loc="left")
    fig.tight_layout()
    _legend_below(fig, ax, 2)
    _save(fig, out, "fig_comparison")


def fig_simulation(r: Results, out: Path):
    import matplotlib.pyplot as plt
    s = r.tsv("simulation/simulation_summary.tsv")
    s = s[(s["MODEL"] == "LGB") & (s["AVAILABILITY"] == "full") & (s["FALSE_FRACTION_TARGET"] == 0.02)]
    cal = ["none", "scale", "power", "log", "noisy"]
    fss = ["oracle", "rank", "raw", "evidence"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6))
    for ax, (val, lab) in zip(axes, (("FALSE_CALL_AP", "Average precision for false calls"),
                                     ("FP_REMOVED", "False calls removed (target 0.99)"))):
        for k, f in enumerate(fss):
            g = s[s["FEATURE_SET"] == f].set_index("CALIBRATION").reindex(cal)
            x = np.arange(len(cal)) + (k - 1.5) * 0.12
            ax.errorbar(x, g[f"{val}_MEAN"], yerr=1.96 * g[f"{val}_SE"], fmt=MARKERS[k], color=PALETTE[k],
                        markersize=4, elinewidth=0.8, capsize=0, label=f, zorder=3)
        ax.set_xticks(range(len(cal)))
        ax.set_xticklabels(["none", "linear", "power", "log", "noisy"])
        ax.set_xlabel("Recalibration of the target caller's score")
        ax.set_ylabel(lab)
        ax.grid(axis="x", visible=False)
    fig.tight_layout()
    _legend_below(fig, axes[0], 4)
    fig.text(0.01, -0.15, "Simulation: 100 replicates per scenario, 2% false calls, mean and 95% interval.",
             color=INK2, fontsize=7)
    _save(fig, out, "fig_simulation")


def fig_learning(r: Results, out: Path):
    import matplotlib.pyplot as plt
    lc = r.tsv("extra/learning_chr20/learning_curve.tsv")
    g = lc.groupby(["CALLER", "FEATURE_SET", "FRACTION"]).agg(AP=("FALSE_CALL_AP", "mean"),
                                                             NF=("N_FALSE_TRAIN_MEAN", "mean")).reset_index()
    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    for c in CALLERS:
        col, mk = CALLER_STYLE[c]
        for fs, ls in (("agnostic", "-"), ("native", ":")):
            d = g[(g["CALLER"] == c) & (g["FEATURE_SET"] == fs)].sort_values("NF")
            ax.plot(d["NF"], d["AP"], ls, color=col, marker=mk, markersize=3.5,
                    label=CALLER_LABEL[c] if fs == "agnostic" else None)
    ax.set_xscale("log")
    ax.set_xlabel("False calls in the training data (log scale)")
    ax.set_ylabel("Average precision for false calls")
    ax.set_ylim(0, 1)
    ax.legend(loc="lower right", ncol=2)
    ax.set_title("Learning curves, HG001 chr20 (solid: this work; dotted: native)", loc="left", fontsize=8)
    fig.tight_layout()
    _save(fig, out, "fig_learning_curve")


def fig_importance(r: Results, out: Path):
    import matplotlib.pyplot as plt
    im = r.tsv("extra/importance_chr20/importance.tsv")
    im = im[(im["KIND"] == "family") & (im["FEATURE_SET"] == "agnostic_rank")]
    fam = ["caller_score", "read_evidence", "vcf_evidence", "sequence_context", "giab_strata"]
    names = {"caller_score": "Caller-score ranks", "read_evidence": "Read evidence (BAM)",
             "vcf_evidence": "Harmonised VCF evidence", "sequence_context": "Sequence context",
             "giab_strata": "GIAB strata"}
    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    y = np.arange(len(fam))[::-1]
    for k, c in enumerate(CALLERS):
        col, mk = CALLER_STYLE[c]
        d = im[im["CALLER"] == c].set_index("NAME").reindex(fam)
        ax.scatter(d["AP_DROP_MEAN"], y + (k - 1.5) * 0.12, color=col, marker=mk, s=22, label=CALLER_LABEL[c],
                   zorder=3, edgecolors="white", linewidths=0.4)
    ax.set_yticks(y)
    ax.set_yticklabels([names[f] for f in fam])
    ax.set_xlabel("Drop in average precision when the family is permuted")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    _legend_below(fig, ax, 4)
    _save(fig, out, "fig_importance")


def fig_coverage(r: Results, out: Path):
    import matplotlib.pyplot as plt
    t = table_coverage(r).df
    depths = [46, 30, 15]
    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    for c in CALLERS:
        col, mk = CALLER_STYLE[c]
        lab = CALLER_LABEL[c]
        for fs, ls in ((FS_LABEL["agnostic"], "-"), (FS_LABEL["native"], ":")):
            v = [t.loc[f"{d}x: {fs}", lab] for d in depths]
            ax.plot(depths, v, ls, color=col, marker=mk, markersize=3.5, label=lab if ls == "-" else None)
    ax.set_xticks(depths)
    ax.set_xticklabels([f"{d}x" for d in depths])
    ax.invert_xaxis()
    ax.set_xlabel("Mean depth of HG002 chr20 (model trained at ~46x)")
    ax.set_ylabel("Average precision for false calls")
    ax.set_ylim(0, 1)
    ax.legend(loc="lower left", ncol=2)
    ax.set_title("Solid: this work; dotted: native annotations", loc="left", fontsize=8)
    fig.tight_layout()
    _save(fig, out, "fig_coverage")


# ------------------------------------------------------------------------ main
def build(results: Path, out: Path) -> Dict[str, List[str]]:
    _style()
    r = Results(results)
    out = Path(out)
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    tables: List[Callable[[], Table]] = [
        lambda: table_within(r, "analysis_HG001_chr20_r2/eval/metrics.tsv", "chr20", "tab:chr20",
                             "HG001 chr20, genomic-block cross-validation.",
                             ["native", "harmonized", "evidence_vcf", "agnostic_vcf", "agnostic_vcf_rank", "bam",
                              "evidence", "agnostic", "agnostic_rank"], ["QUAL", "HARD_FILTER"]),
        lambda: table_within(r, "WGS/analysis/eval/metrics.tsv", "wgs", "tab:wgs",
                             "HG001 genome (training chr1--19, test chr20--22).",
                             ["native", "harmonized", "context", "evidence_vcf", "agnostic_vcf", "agnostic_vcf_rank"],
                             ["QUAL", "HARD_FILTER"]),
        lambda: table_contrasts(r, "analysis_HG001_chr20_r2/eval/stats/contrasts.tsv", "contrasts_chr20",
                                "tab:contrasts_chr20", "Pre-specified contrasts, HG001 chr20."),
        lambda: table_contrasts(r, "WGS/analysis/eval/stats/contrasts.tsv", "contrasts_wgs",
                                "tab:contrasts_wgs", "Pre-specified contrasts, HG001 genome."),
        lambda: table_external(r),
        lambda: table_thresholds(r),
        lambda: table_comparison(r, "negative"),
        lambda: table_comparison(r, "exclude"),
        lambda: table_dl(r),
        lambda: table_e2e(r),
        lambda: table_coverage(r),
    ]
    figures = [fig_ablation, fig_thresholds, fig_transfer, fig_comparison, fig_simulation, fig_learning,
               fig_importance, fig_coverage]
    done: Dict[str, List[str]] = {"tables": [], "figures": [], "failed": []}
    macros = ["% generated by capf paper; do not edit by hand",
              "% usage: \\capf{table}{row}{column}, e.g. \\capf{chr20}{Native annotations}{GATK}",
              "\\makeatletter", "\\newcommand{\\capf}[3]{\\@ifundefined{capf@#1@#2@#3}"
              "{\\textbf{??}}{\\csname capf@#1@#2@#3\\endcsname}}"]
    for make in tables:
        try:
            t = make()
        except Exception as e:  # report and continue: one missing file must not stop the rest
            log.error("table failed: %s", e)
            done["failed"].append(str(e))
            continue
        (out / "tables" / f"{t.key}.tex").write_text(t.latex())
        t.df.to_csv(out / "tables" / f"{t.key}.tsv", sep="\t")
        macros += t.macros()
        done["tables"].append(t.key)
    for f in figures:
        try:
            f(r, out / "figures")
            done["figures"].append(f.__name__)
        except Exception as e:
            log.error("figure %s failed: %s", f.__name__, e)
            done["failed"].append(f"{f.__name__}: {e}")
    macros.append("\\makeatother")
    (out / "numbers.tex").write_text("\n".join(macros) + "\n")
    pd.Series(r.used, name="md5").rename_axis("file").to_csv(out / "inputs.tsv", sep="\t")
    return done
