"""Caller-independent feature harmonisation.

Each variant caller encodes the same underlying read evidence under different
tag names, scales and statistics. GATK reports strand bias as FS/SOR,
FreeBayes reports the four strand-specific allele counts (SRF, SRR, SAF, SAR),
and BCFtools reports DP4. Requesting a fixed list of GATK tag names therefore
gives GATK the full feature set and leaves other callers almost empty, which
is the failure mode identified in the previous version of this work.

This module defines a set of *canonical* features with one fixed definition
each, and an ordered chain of extractors per feature. The first extractor
whose source tags are present for a record supplies the value; the same
formula (for example the GATK FisherStrand and StrandOddsRatio definitions) is
then applied to every caller. The extractor that supplied each value is
recorded, so the availability of every canonical feature can be audited per
caller (``capf audit-tags``).

Canonical features
------------------
QUAL          Phred-scaled site quality (as reported by the caller).
DP            Site read depth.
VAF           Alternate-allele fraction, alt / (ref + alt) supporting reads.
QD            QUAL / DP, recomputed uniformly for every caller.
GQ            Genotype quality; recomputed from PL or GL when GQ is absent.
FS            Phred-scaled Fisher exact strand-bias p-value (GATK definition).
SOR           Symmetric strand odds ratio (GATK definition).
MQ            Site root-mean-square (or mean) mapping quality.
MQ_BIAS       Evidence that alt-supporting reads have different mapping
              quality from ref-supporting reads, as a Phred-scaled p-value.
POS_BIAS      Evidence of read-position (placement) bias, Phred-scaled.
BQ_BIAS       Evidence of base-quality bias between alleles, Phred-scaled.
GT_HOM_ALT    1 if the called genotype is homozygous alternate, else 0.

All bias features are direction-free Phred-scaled quantities (0 = no evidence
of bias) so that rank-sum z-scores (GATK, BCFtools) and Phred-scaled
placement probabilities (FreeBayes) are on the same scale.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import fisher_exact, norm

NAN = float("nan")

CANONICAL_FEATURES: Tuple[str, ...] = (
    "QUAL",
    "DP",
    "VAF",
    "QD",
    "GQ",
    "FS",
    "SOR",
    "MQ",
    "MQ_BIAS",
    "POS_BIAS",
    "BQ_BIAS",
    "GT_HOM_ALT",
)

# Canonical features that are outputs of the caller's own statistical model
# (site and genotype confidence). Their scales and calibration differ between
# callers by construction, unlike the read-evidence features, so they are
# kept separate: "evidence" feature sets exclude them, and "rank" feature sets
# replace them by within-caller percentile ranks.
CALLER_SCORES: Tuple[str, ...] = ("QUAL", "QD", "GQ")
EVIDENCE_FEATURES: Tuple[str, ...] = tuple(f for f in CANONICAL_FEATURES if f not in CALLER_SCORES)

# GATK FisherStrand rescales large tables to this total before testing so
# that FS does not grow without bound with depth.
_FS_TARGET_TABLE_SIZE = 200.0
_MIN_P = 1e-300


# ---------------------------------------------------------------------------
# Generic statistics shared by all callers
# ---------------------------------------------------------------------------


def fisher_strand(ref_fwd: float, ref_rev: float, alt_fwd: float, alt_rev: float) -> float:
    """Phred-scaled two-sided Fisher exact p-value for strand bias (GATK FS).

    Tables with more than 400 reads are scaled down to a total of 200,
    following the GATK FisherStrand implementation.
    """
    table = np.array([[ref_fwd, ref_rev], [alt_fwd, alt_rev]], dtype=float)
    if np.any(~np.isfinite(table)) or np.any(table < 0):
        return NAN
    total = table.sum()
    if total == 0:
        return NAN
    if total > 2 * _FS_TARGET_TABLE_SIZE:
        table = table / (total / _FS_TARGET_TABLE_SIZE)
    table = np.round(table).astype(int)
    _, p = fisher_exact(table, alternative="two-sided")
    p = min(max(float(p), _MIN_P), 1.0)
    return max(0.0, -10.0 * math.log10(p))


def strand_odds_ratio(ref_fwd: float, ref_rev: float, alt_fwd: float, alt_rev: float) -> float:
    """Symmetric strand odds ratio (GATK SOR) with a pseudocount of 1."""
    vals = [ref_fwd, ref_rev, alt_fwd, alt_rev]
    if any((v is None) or (not np.isfinite(v)) or v < 0 for v in vals):
        return NAN
    rf, rr, af, ar = (float(v) + 1.0 for v in vals)
    ratio = (rf * ar) / (rr * af)
    symmetrical = ratio + 1.0 / ratio
    ref_ratio = min(rf, rr) / max(rf, rr)
    alt_ratio = min(af, ar) / max(af, ar)
    return math.log(symmetrical) + math.log(ref_ratio) - math.log(alt_ratio)


def phred_from_z(z: float) -> float:
    """Direction-free Phred-scaled two-sided p-value of a z-score."""
    if z is None or not np.isfinite(z):
        return NAN
    p = 2.0 * norm.sf(abs(float(z)))
    p = min(max(p, _MIN_P), 1.0)
    return -10.0 * math.log10(p)


def gq_from_pl(pl: Sequence[float]) -> float:
    """Genotype quality as the gap between the two smallest PL values."""
    vals = sorted(float(v) for v in pl if v is not None and np.isfinite(v))
    if len(vals) < 2:
        return NAN
    return min(vals[1] - vals[0], 99.0)


# ---------------------------------------------------------------------------
# Record access helpers
# ---------------------------------------------------------------------------


@dataclass
class RecordView:
    """Lightweight, testable view of one VCF record and one alternate allele.

    ``info`` and ``fmt`` hold already-decoded values; ``info_number`` and
    ``fmt_number`` hold the VCF ``Number`` attribute of each tag (``"A"``,
    ``"R"``, ``"G"``, ``"."`` or an integer) so that per-allele tags can be
    indexed correctly.
    """

    qual: Optional[float]
    info: Dict[str, Any]
    fmt: Dict[str, Any]
    info_number: Dict[str, Any]
    fmt_number: Dict[str, Any]
    alt_index: int = 0  # 0-based index of the alternate allele
    gt: Optional[Tuple[Optional[int], ...]] = None


def _as_list(value: Any) -> List[Any]:
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def _num(value: Any) -> float:
    try:
        if value is None:
            return NAN
        out = float(value)
        return out if np.isfinite(out) else NAN
    except (TypeError, ValueError):
        return NAN


def _allele_value(values: Any, number: Any, alt_index: int, allele: str) -> float:
    """Pick the value for ``allele`` ('ref' or 'alt') from a per-allele tag."""
    vals = _as_list(values)
    if not vals:
        return NAN
    if number == "R":
        idx = 0 if allele == "ref" else alt_index + 1
    elif number == "A":
        if allele == "ref":
            return NAN
        idx = alt_index
    else:
        idx = 0 if len(vals) == 1 else (0 if allele == "ref" else alt_index + 1)
    return _num(vals[idx]) if idx < len(vals) else NAN


def _info(rv: RecordView, tag: str, allele: Optional[str] = None) -> float:
    if tag not in rv.info:
        return NAN
    if allele is None:
        vals = _as_list(rv.info[tag])
        if rv.info_number.get(tag) == "A":
            return _num(vals[rv.alt_index]) if rv.alt_index < len(vals) else NAN
        return _num(vals[0]) if vals else NAN
    return _allele_value(rv.info[tag], rv.info_number.get(tag), rv.alt_index, allele)


def _fmt(rv: RecordView, tag: str, allele: Optional[str] = None) -> float:
    if tag not in rv.fmt:
        return NAN
    if allele is None:
        vals = _as_list(rv.fmt[tag])
        if rv.fmt_number.get(tag) == "A":
            return _num(vals[rv.alt_index]) if rv.alt_index < len(vals) else NAN
        return _num(vals[0]) if vals else NAN
    return _allele_value(rv.fmt[tag], rv.fmt_number.get(tag), rv.alt_index, allele)


# ---------------------------------------------------------------------------
# Strand counts: (ref_fwd, ref_rev, alt_fwd, alt_rev) from any known encoding
# ---------------------------------------------------------------------------


def _strand_from_format_sb(rv: RecordView) -> Optional[Tuple[float, ...]]:
    # GATK StrandBiasBySample: SB = refF, refR, altF, altR (first alt only).
    vals = [_num(v) for v in _as_list(rv.fmt.get("SB"))]
    if len(vals) >= 4 and all(np.isfinite(vals[:4])):
        if rv.alt_index == 0 or len(vals) < 4 + 2 * rv.alt_index:
            return tuple(vals[:4])
        j = 2 + 2 * rv.alt_index
        return (vals[0], vals[1], vals[j], vals[j + 1])
    return None


def _strand_from_adf_adr(rv: RecordView) -> Optional[Tuple[float, ...]]:
    if "ADF" in rv.fmt and "ADR" in rv.fmt:
        out = (
            _fmt(rv, "ADF", "ref"),
            _fmt(rv, "ADR", "ref"),
            _fmt(rv, "ADF", "alt"),
            _fmt(rv, "ADR", "alt"),
        )
        if all(np.isfinite(out)):
            return out
    return None


def _strand_from_freebayes(rv: RecordView) -> Optional[Tuple[float, ...]]:
    tags = ("SRF", "SRR", "SAF", "SAR")
    if all(t in rv.info for t in tags):
        out = (_info(rv, "SRF"), _info(rv, "SRR"), _info(rv, "SAF"), _info(rv, "SAR"))
        if all(np.isfinite(out)):
            return out
    return None


def _strand_from_dp4(rv: RecordView) -> Optional[Tuple[float, ...]]:
    vals = [_num(v) for v in _as_list(rv.info.get("DP4"))]
    if len(vals) == 4 and all(np.isfinite(vals)):
        return tuple(vals)
    return None


STRAND_SOURCES: List[Tuple[str, Callable[[RecordView], Optional[Tuple[float, ...]]]]] = [
    ("FORMAT/SB", _strand_from_format_sb),
    ("FORMAT/ADF+ADR", _strand_from_adf_adr),
    ("INFO/SRF+SRR+SAF+SAR", _strand_from_freebayes),
    ("INFO/DP4", _strand_from_dp4),
]


def strand_counts(rv: RecordView) -> Tuple[Optional[Tuple[float, ...]], Optional[str]]:
    for name, fn in STRAND_SOURCES:
        counts = fn(rv)
        if counts is not None:
            return counts, name
    return None, None


# ---------------------------------------------------------------------------
# Allele depths: (ref, alt)
# ---------------------------------------------------------------------------


def allele_depths(rv: RecordView) -> Tuple[Optional[Tuple[float, float]], Optional[str]]:
    if "AD" in rv.fmt:
        ref, alt = _fmt(rv, "AD", "ref"), _fmt(rv, "AD", "alt")
        if np.isfinite(ref) and np.isfinite(alt):
            return (ref, alt), "FORMAT/AD"
    if "RO" in rv.fmt and "AO" in rv.fmt:
        ref, alt = _fmt(rv, "RO"), _fmt(rv, "AO")
        if np.isfinite(ref) and np.isfinite(alt):
            return (ref, alt), "FORMAT/RO+AO"
    if "RO" in rv.info and "AO" in rv.info:
        ref, alt = _info(rv, "RO"), _info(rv, "AO")
        if np.isfinite(ref) and np.isfinite(alt):
            return (ref, alt), "INFO/RO+AO"
    counts, source = strand_counts(rv)
    if counts is not None:
        return (counts[0] + counts[1], counts[2] + counts[3]), f"{source} (summed)"
    return None, None


# ---------------------------------------------------------------------------
# Canonical feature extractors
# ---------------------------------------------------------------------------

Extracted = Tuple[float, Optional[str]]


def _first(*candidates: Tuple[float, str]) -> Extracted:
    for value, source in candidates:
        if np.isfinite(value):
            return value, source
    return NAN, None


def x_qual(rv: RecordView) -> Extracted:
    q = _num(rv.qual)
    return (q, "QUAL") if np.isfinite(q) else (NAN, None)


def x_dp(rv: RecordView) -> Extracted:
    value, source = _first(
        (_info(rv, "DP"), "INFO/DP"),
        (_fmt(rv, "DP"), "FORMAT/DP"),
    )
    if np.isfinite(value):
        return value, source
    ad, ad_source = allele_depths(rv)
    if ad is not None:
        return ad[0] + ad[1], f"{ad_source} (ref+alt)"
    return NAN, None


def x_vaf(rv: RecordView) -> Extracted:
    ad, source = allele_depths(rv)
    if ad is None or (ad[0] + ad[1]) <= 0:
        return NAN, None
    return ad[1] / (ad[0] + ad[1]), source


def x_qd(rv: RecordView) -> Extracted:
    qual, _ = x_qual(rv)
    dp, dp_source = x_dp(rv)
    if np.isfinite(qual) and np.isfinite(dp) and dp > 0:
        return qual / dp, f"QUAL/{dp_source}"
    return NAN, None


def x_gq(rv: RecordView) -> Extracted:
    gq = _fmt(rv, "GQ")
    if np.isfinite(gq):
        return gq, "FORMAT/GQ"
    if "PL" in rv.fmt:
        value = gq_from_pl([_num(v) for v in _as_list(rv.fmt["PL"])])
        if np.isfinite(value):
            return value, "FORMAT/PL"
    if "GL" in rv.fmt:
        pl = [-10.0 * _num(v) for v in _as_list(rv.fmt["GL"])]
        value = gq_from_pl(pl)
        if np.isfinite(value):
            return value, "FORMAT/GL"
    return NAN, None


def x_fs(rv: RecordView) -> Extracted:
    counts, source = strand_counts(rv)
    if counts is not None:
        return fisher_strand(*counts), source
    value = _info(rv, "FS")
    return (value, "INFO/FS") if np.isfinite(value) else (NAN, None)


def x_sor(rv: RecordView) -> Extracted:
    counts, source = strand_counts(rv)
    if counts is not None:
        return strand_odds_ratio(*counts), source
    value = _info(rv, "SOR")
    return (value, "INFO/SOR") if np.isfinite(value) else (NAN, None)


def x_mq(rv: RecordView) -> Extracted:
    value, source = _first(
        (_info(rv, "MQ"), "INFO/MQ"),
        (_fmt(rv, "MQ"), "FORMAT/MQ"),
    )
    if np.isfinite(value):
        return value, source
    # FreeBayes: depth-weighted mean of alt (MQM) and ref (MQMR) mapping quality.
    mqm, mqmr = _info(rv, "MQM"), _info(rv, "MQMR")
    ad, _ = allele_depths(rv)
    if np.isfinite(mqm) and np.isfinite(mqmr) and ad is not None and sum(ad) > 0:
        return (mqmr * ad[0] + mqm * ad[1]) / (ad[0] + ad[1]), "INFO/MQM+MQMR"
    if np.isfinite(mqm):
        return mqm, "INFO/MQM"
    return NAN, None


def _phred_z(rv: RecordView, tag: str) -> Extracted:
    z = _info(rv, tag)
    return (phred_from_z(z), f"INFO/{tag}") if np.isfinite(z) else (NAN, None)


def x_mq_bias(rv: RecordView) -> Extracted:
    for tag in ("MQRankSum", "MQBZ"):
        value, source = _phred_z(rv, tag)
        if np.isfinite(value):
            return value, source
    return NAN, None


def x_pos_bias(rv: RecordView) -> Extracted:
    for tag in ("ReadPosRankSum", "RPBZ"):
        value, source = _phred_z(rv, tag)
        if np.isfinite(value):
            return value, source
    # FreeBayes EPP: Phred-scaled probability of read-end placement imbalance.
    value = _info(rv, "EPP")
    if np.isfinite(value):
        return value, "INFO/EPP"
    return NAN, None


def x_bq_bias(rv: RecordView) -> Extracted:
    for tag in ("BaseQRankSum", "BQBZ"):
        value, source = _phred_z(rv, tag)
        if np.isfinite(value):
            return value, source
    return NAN, None


def x_gt_hom_alt(rv: RecordView) -> Extracted:
    if not rv.gt:
        return NAN, None
    alleles = [a for a in rv.gt if a is not None]
    if not alleles:
        return NAN, None
    target = rv.alt_index + 1
    return float(all(a == target for a in alleles)), "FORMAT/GT"


EXTRACTORS: Dict[str, Callable[[RecordView], Extracted]] = {
    "QUAL": x_qual,
    "DP": x_dp,
    "VAF": x_vaf,
    "QD": x_qd,
    "GQ": x_gq,
    "FS": x_fs,
    "SOR": x_sor,
    "MQ": x_mq,
    "MQ_BIAS": x_mq_bias,
    "POS_BIAS": x_pos_bias,
    "BQ_BIAS": x_bq_bias,
    "GT_HOM_ALT": x_gt_hom_alt,
}
assert tuple(EXTRACTORS) == CANONICAL_FEATURES


def harmonize(rv: RecordView) -> Tuple[Dict[str, float], Dict[str, Optional[str]]]:
    """Return canonical feature values and the source used for each."""
    values: Dict[str, float] = {}
    sources: Dict[str, Optional[str]] = {}
    for name, fn in EXTRACTORS.items():
        values[name], sources[name] = fn(rv)
    return values, sources
