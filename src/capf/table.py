"""Build one labelled feature table per caller.

Labels come from a haplotype-aware benchmarking engine, never from position
matching. The recommended route is RTG ``vcfeval`` in annotate mode run on
the *unfiltered* call set against the GIAB benchmark VCF and BED::

    rtg vcfeval -b HG001_GRCh38_benchmark.vcf.gz \
        -e HG001_GRCh38_benchmark.bed -c calls.norm.vcf.gz -t GRCh38.sdf \
        --all-records --output-mode=annotate -o vcfeval_<caller>

which writes ``calls.vcf.gz`` (each call annotated with ``INFO/CALL`` =
TP, FP, IGN or OUT) and ``baseline.vcf.gz`` (each truth variant annotated
with ``INFO/BASE`` = TP, FN, IGN or OUT). Calls outside the benchmark
regions (OUT) or ignored by the engine (IGN) have no reliable label and are
excluded. ``hap.py`` output, or any engine, can be used instead through a
tab-separated label file with columns CHROM, POS, REF, ALT, LABEL.

Each output row is one (record, alternate allele) pair and contains:

* identifiers and the label;
* ``N_<tag>`` columns: every numeric scalar INFO/FORMAT tag the caller emits
  (the caller's *native* annotation space, used only for caller-specific
  models and for the ablation);
* canonical harmonised features (``harmonize.CANONICAL_FEATURES``);
* caller-independent context features (``context.ContextAnnotator``);
* optionally, read-level features recomputed from the BAM
  (``bamfeatures.BamAnnotator``).
"""

from __future__ import annotations

import gzip
import json
import logging
from collections import Counter
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

import numpy as np
import pandas as pd

from .context import ContextAnnotator, IntervalSet, normalize_chrom
from .harmonize import CANONICAL_FEATURES, RecordView, harmonize

log = logging.getLogger(__name__)

LABEL_TAGS = {"CALL", "CALL_WEIGHT", "BASE", "BASE_WEIGHT", "SYNC", "BS"}
POSITIVE = {"TP"}
NEGATIVE = {"FP"}
# vcfeval FP_CA: the allele is right but the genotype is wrong. Under
# genotype-level matching this is an error, so it is labelled negative by
# default (``fp_ca="negative"``); ``fp_ca="skip"`` drops these calls.
GENOTYPE_ERROR = {"FP_CA"}


def variant_type(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) != len(alt):
        return "INDEL"
    return "MNP"


def _number(header_entry) -> object:
    number = header_entry.number
    return number if number in ("A", "R", "G", ".") else int(number)


CHUNK_ROWS = 200_000


def compact(df: pd.DataFrame) -> pd.DataFrame:
    """Reduce memory: float32 features, small integers, categorical labels."""
    for col in df.columns:
        dt = df[col].dtype
        if col in ("CHROM", "VARTYPE", "CALLER", "SAMPLE", "ENGINE_CALL"):
            df[col] = df[col].astype("category")
        elif col in ("LABEL", "FILTER_PASS"):
            df[col] = df[col].astype("int8")
        elif col == "POS":
            df[col] = df[col].astype("int64")
        elif pd.api.types.is_float_dtype(dt) or pd.api.types.is_bool_dtype(dt):
            df[col] = df[col].astype("float32")
        elif pd.api.types.is_integer_dtype(dt):
            df[col] = df[col].astype("float32")
    return df


def add_rank_features(table: pd.DataFrame) -> pd.DataFrame:
    """Within-caller, within-variant-type percentile ranks of the caller's
    own confidence scores (QUAL, QD, GQ).

    Ranks are computed per caller (and sample) without labels, which puts
    differently calibrated scores on a common scale. They use the whole call
    set of the caller, including test records, but never their labels.
    """
    from .harmonize import CALLER_SCORES

    keys = [c for c in ("CALLER", "SAMPLE", "VARTYPE") if c in table.columns]
    for col in CALLER_SCORES:
        if col in table.columns:
            table[f"{col}_RANK"] = (
                table.groupby(keys, observed=True)[col].rank(pct=True).astype("float32")
                if keys else table[col].rank(pct=True).astype("float32")
            )
    return table


def _iter_records(vcf, chromosomes: Optional[List[str]]):
    """All records, or only the requested chromosomes (indexed access when
    the VCF is indexed, otherwise a filtered scan)."""
    if not chromosomes:
        yield from vcf
        return
    wanted = {normalize_chrom(c) for c in chromosomes}
    contigs = [c for c in vcf.header.contigs if normalize_chrom(c) in wanted]
    try:
        for contig in contigs:
            yield from vcf.fetch(contig)
    except ValueError:  # no index
        for rec in vcf:
            if normalize_chrom(rec.chrom) in wanted:
                yield rec


def _record_views(vcf, sample: Optional[str], chromosomes: Optional[List[str]] = None
                  ) -> Iterator[Tuple[object, RecordView, int]]:
    info_number = {k: _number(v) for k, v in vcf.header.info.items()}
    fmt_number = {k: _number(v) for k, v in vcf.header.formats.items()}
    sample = sample or (list(vcf.header.samples)[0] if vcf.header.samples else None)
    for rec in _iter_records(vcf, chromosomes):
        if not rec.alts:
            continue
        info = {k: rec.info[k] for k in rec.info.keys()}
        fmt: Dict[str, object] = {}
        gt = None
        if sample is not None:
            call = rec.samples[sample]
            for key in call.keys():
                try:
                    fmt[key] = call[key]
                except (KeyError, ValueError):
                    continue
            gt = fmt.pop("GT", None)
        for alt_index, alt in enumerate(rec.alts):
            if alt in ("*", "<*>", "<NON_REF>") or alt.startswith("<"):
                continue
            yield rec, RecordView(
                qual=rec.qual,
                info=info,
                fmt=fmt,
                info_number=info_number,
                fmt_number=fmt_number,
                alt_index=alt_index,
                gt=gt,
            ), alt_index


def _native_numeric(rv: RecordView) -> Dict[str, float]:
    out: Dict[str, float] = {}
    for source, store, numbers in (("I", rv.info, rv.info_number), ("F", rv.fmt, rv.fmt_number)):
        for key, value in store.items():
            if key in LABEL_TAGS or isinstance(value, str):
                continue
            number = numbers.get(key)
            vals = list(value) if isinstance(value, (list, tuple)) else [value]
            if number == "A":
                vals = [vals[rv.alt_index]] if rv.alt_index < len(vals) else []
            elif number == "R":
                vals = [vals[rv.alt_index + 1]] if rv.alt_index + 1 < len(vals) else []
            elif len(vals) != 1:
                continue
            if not vals or isinstance(vals[0], (str, bytes)) or vals[0] is None:
                continue
            if isinstance(vals[0], bool):
                vals = [float(vals[0])]
            try:
                out[f"N_{source}_{key}"] = float(vals[0])
            except (TypeError, ValueError):
                continue
    return out


def _label_from_engine(rec) -> Optional[str]:
    if "CALL" in rec.info:
        value = rec.info["CALL"]
        return value[0] if isinstance(value, (list, tuple)) else value
    return None


def read_label_file(path: str | Path) -> Dict[Tuple[str, int, str, str], int]:
    df = pd.read_csv(path, sep="\t", dtype={"CHROM": str})
    df.columns = [c.upper() for c in df.columns]
    return {
        (normalize_chrom(c), int(p), str(r), str(a)): int(l)
        for c, p, r, a, l in zip(df["CHROM"], df["POS"], df["REF"], df["ALT"], df["LABEL"])
    }


def build_table(
    calls_vcf: str | Path,
    caller: str,
    *,
    label_file: Optional[str | Path] = None,
    regions_bed: Optional[str | Path] = None,
    sample: Optional[str] = None,
    context: Optional[ContextAnnotator] = None,
    bam=None,
    chromosomes: Optional[List[str]] = None,
    fp_ca: str = "negative",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Return ``(table, source_audit)`` for one caller.

    ``calls_vcf`` is either a vcfeval-annotated call set (labels read from
    ``INFO/CALL``) or a raw call set together with ``label_file``.
    ``regions_bed`` optionally restricts the table further (for example to
    chr20 only, or to the benchmark regions when a label file is used).
    """
    import pysam

    labels = read_label_file(label_file) if label_file else None
    regions = IntervalSet.from_bed(regions_bed) if regions_bed else None
    keep_chroms = {normalize_chrom(c) for c in chromosomes} if chromosomes else None

    rows: List[Dict[str, object]] = []
    frames: List[pd.DataFrame] = []
    source_counts: Dict[str, Counter] = {f: Counter() for f in CANONICAL_FEATURES}
    skipped = Counter()

    vcf = pysam.VariantFile(str(calls_vcf))
    for rec, rv, alt_index in _record_views(vcf, sample, chromosomes):
        chrom = normalize_chrom(rec.chrom)
        if keep_chroms is not None and chrom not in keep_chroms:
            continue
        alt = rec.alts[alt_index]
        if regions is not None and not regions.contains(chrom, rec.pos - 1, rec.pos - 1 + len(rec.ref)):
            skipped["outside_regions"] += 1
            continue
        if labels is not None:
            label = labels.get((chrom, rec.pos, rec.ref, alt))
            if label is None:
                skipped["no_label"] += 1
                continue
        else:
            engine_label = _label_from_engine(rec)
            if engine_label in POSITIVE:
                label = 1
            elif engine_label in NEGATIVE or (engine_label in GENOTYPE_ERROR and fp_ca == "negative"):
                label = 0
            else:
                skipped[f"engine_{engine_label}"] += 1
                continue

        values, sources = harmonize(rv)
        for name, source in sources.items():
            source_counts[name][source or "missing"] += 1
        row: Dict[str, object] = {
            "CHROM": chrom,
            "POS": rec.pos,
            "REF": rec.ref,
            "ALT": alt,
            "VARTYPE": variant_type(rec.ref, alt),
            "FILTER_PASS": int(list(rec.filter.keys()) in ([], ["PASS"])),
            "CALLER": caller,
            "LABEL": label,
            "ENGINE_CALL": engine_label if labels is None else ("TP" if label else "FP"),
        }
        row.update(values)
        row.update(_native_numeric(rv))
        rows.append(row)
        if len(rows) >= CHUNK_ROWS:  # bound memory on genome-wide call sets
            frames.append(compact(pd.DataFrame(rows)))
            rows = []

    if rows:
        frames.append(compact(pd.DataFrame(rows)))
    table = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    del frames, rows
    if table.empty:
        raise ValueError(f"No labelled records for caller {caller}; skipped: {dict(skipped)}")
    if context is not None:
        ctx = context.annotate(table["CHROM"], table["POS"], table["REF"], table["ALT"])
        for name, values in ctx.items():
            table[name] = values
    if bam is not None:
        feats = bam.annotate(table["CHROM"], table["POS"], table["REF"], table["ALT"])
        for name, values in feats.items():
            table[name] = values
    table["VARIANT_ID"] = (
        table["CHROM"].astype(str) + ":" + table["POS"].astype(str) + ":"
        + table["REF"].astype(str) + ">" + table["ALT"].astype(str)
    )
    table = add_rank_features(compact(table))

    audit_rows = []
    n = len(table)
    for feature, counts in source_counts.items():
        for source, count in counts.most_common():
            audit_rows.append(
                {"caller": caller, "feature": feature, "source": source,
                 "n": count, "fraction": count / n}
            )
    audit = pd.DataFrame(audit_rows)
    log.info("%s: %d labelled records (%d TP, %d FP of which %d FP_CA); skipped %s", caller, n,
             int(table["LABEL"].sum()), int((table["LABEL"] == 0).sum()),
             int((table["ENGINE_CALL"].astype(str) == "FP_CA").sum()), dict(skipped))
    return table, audit


def count_baseline(baseline_vcf: str | Path, chromosomes: Optional[List[str]] = None) -> Dict:
    """Count benchmark variants by outcome (TP/FN), chromosome and type.

    The FN counts are the benchmark variants the caller never emitted; they
    are needed for end-to-end recall, which a post-filter can only lower.
    Counts are kept per chromosome (``BY_CHROM``) so that end-to-end recall
    can be restricted to the chromosomes actually evaluated (for example a
    chr20-22 hold-out).
    """
    import pysam

    keep = {normalize_chrom(c) for c in chromosomes} if chromosomes else None
    by_chrom: Dict[str, Dict[str, Counter]] = {}
    for rec in pysam.VariantFile(str(baseline_vcf)):
        chrom = normalize_chrom(rec.chrom)
        if keep is not None and chrom not in keep:
            continue
        outcome = rec.info.get("BASE")
        outcome = outcome[0] if isinstance(outcome, (list, tuple)) else outcome
        if outcome not in ("TP", "FN"):
            continue
        vt = variant_type(rec.ref, rec.alts[0]) if rec.alts else "SNP"
        c = by_chrom.setdefault(chrom, {"ALL": Counter(), "SNP": Counter(), "INDEL": Counter(), "MNP": Counter()})
        c["ALL"][outcome] += 1
        c[vt][outcome] += 1
    return {"BY_CHROM": {ch: {vt: dict(cnt) for vt, cnt in v.items()} for ch, v in by_chrom.items()}}


def missed_count(missed: Dict, chroms, vartype: str = "ALL") -> int:
    """Benchmark variants not emitted by the caller (FN) in ``chroms``."""
    if "BY_CHROM" not in missed:  # format written by capf before per-chromosome counts
        return int(missed.get(vartype, {}).get("FN", 0))
    by_chrom = missed.get("BY_CHROM", {})
    return int(sum(by_chrom.get(normalize_chrom(c), {}).get(vartype, {}).get("FN", 0) for c in set(chroms)))


def merge_missed(dicts: List[Dict]) -> Dict:
    if len(dicts) == 1 and "BY_CHROM" not in dicts[0]:
        return dicts[0]  # older single-table format
    out: Dict = {"BY_CHROM": {}}
    for d in dicts:
        out["BY_CHROM"].update(d.get("BY_CHROM", {}))
    return out


def write_table(table: pd.DataFrame, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False, compression="gzip" if path.suffix == ".gz" else None)


def read_table(paths) -> pd.DataFrame:
    """Read one table, or several (e.g. one per chromosome) as one, compacted."""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    frames = [compact(pd.read_csv(p, sep="\t", dtype={"CHROM": str}, low_memory=False)) for p in paths]
    if len(frames) == 1:
        return add_rank_features(frames[0])
    out = pd.concat(frames, ignore_index=True)
    for col in ("CHROM", "VARTYPE", "CALLER", "SAMPLE", "ENGINE_CALL"):
        if col in out:
            out[col] = out[col].astype(str).astype("category")
    return add_rank_features(out)  # ranks over the whole call set, not per chromosome


def save_json(obj, path: str | Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2)
