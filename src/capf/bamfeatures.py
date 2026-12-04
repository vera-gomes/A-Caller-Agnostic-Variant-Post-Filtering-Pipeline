"""Read-level features recomputed from the alignments (optional).

When the BAM/CRAM is available, every candidate site of every caller is
re-examined in the same alignments with the same code, so the feature value
for a given variant does not depend on which caller emitted it or on which
annotations that caller chose to report. This is the strongest form of the
caller-independent feature layer; the harmonised VCF features
(``harmonize.py``) are the fallback when only VCFs are available.

Alleles are assigned per read from the pileup at the variant position:
SNVs by the read base, insertions by length and inserted sequence at the
anchor base, deletions by length at the anchor base. Reads supporting
neither the reference nor the alternate allele are counted as "other".
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import mannwhitneyu

from .context import normalize_chrom
from .harmonize import fisher_strand, phred_from_z, strand_odds_ratio

BAM_FEATURES: Tuple[str, ...] = (
    "BAM_DP",
    "BAM_VAF",
    "BAM_OTHER_FRAC",
    "BAM_MQ_ALT",
    "BAM_MQ_REF",
    "BAM_MQ0_FRAC",
    "BAM_BQ_ALT",
    "BAM_FS",
    "BAM_SOR",
    "BAM_POS_BIAS",
    "BAM_MQ_BIAS",
    "BAM_CLIP_FRAC_ALT",
    "BAM_NM_ALT",
)

NAN = float("nan")


def _mw_phred(a: Sequence[float], b: Sequence[float]) -> float:
    """Direction-free Phred-scaled Mann-Whitney U test p-value."""
    if len(a) < 2 or len(b) < 2:
        return NAN
    try:
        res = mannwhitneyu(a, b, alternative="two-sided")
    except ValueError:
        return NAN
    p = min(max(float(res.pvalue), 1e-300), 1.0)
    return -10.0 * math.log10(p)


def _read_allele(pr, ref: str, alt: str) -> str:
    """'ref', 'alt' or 'other' for one pileup read at the anchor position."""
    if pr.is_refskip:
        return "other"
    if len(ref) == len(alt) == 1:
        if pr.is_del or pr.query_position is None:
            return "other"
        base = pr.alignment.query_sequence[pr.query_position].upper()
        if base == alt.upper():
            return "alt"
        if base == ref.upper():
            return "ref"
        return "other"
    diff = len(alt) - len(ref)
    if pr.is_del or pr.query_position is None:
        return "other"
    if pr.indel == 0:
        return "ref"
    if pr.indel == diff:
        if diff > 0:
            q = pr.query_position
            inserted = pr.alignment.query_sequence[q + 1 : q + 1 + diff].upper()
            return "alt" if inserted == alt[1:].upper() else "other"
        return "alt"
    return "other"


class BamAnnotator:
    def __init__(self, bam_path: str, reference: Optional[str] = None,
                 min_mapq: int = 0, min_baseq: int = 0, max_depth: int = 1000):
        import pysam

        self.bam = pysam.AlignmentFile(bam_path, reference_filename=reference)
        self._contigs = {normalize_chrom(c): c for c in self.bam.references}
        self.min_mapq = min_mapq
        self.min_baseq = min_baseq
        self.max_depth = max_depth

    def site(self, chrom: str, pos: int, ref: str, alt: str) -> Dict[str, float]:
        out = {k: NAN for k in BAM_FEATURES}
        contig = self._contigs.get(normalize_chrom(chrom))
        if contig is None:
            return out
        pos0 = int(pos) - 1
        mq = {"ref": [], "alt": []}
        rpos = {"ref": [], "alt": []}
        bq_alt: List[float] = []
        clip_alt: List[float] = []
        nm_alt: List[float] = []
        strand = {"ref": [0, 0], "alt": [0, 0]}
        n_total = n_other = n_mq0 = 0
        for col in self.bam.pileup(contig, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                   min_base_quality=self.min_baseq, max_depth=self.max_depth,
                                   ignore_orphans=False, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if aln.mapping_quality < self.min_mapq:
                    continue
                n_total += 1
                n_mq0 += int(aln.mapping_quality == 0)
                allele = _read_allele(pr, ref, alt)
                if allele == "other":
                    n_other += 1
                    continue
                mq[allele].append(aln.mapping_quality)
                strand[allele][int(aln.is_reverse)] += 1
                if pr.query_position is not None:
                    qlen = aln.query_length or 1
                    rpos[allele].append(min(pr.query_position, qlen - 1 - pr.query_position))
                if allele == "alt":
                    if pr.query_position is not None and aln.query_qualities is not None:
                        bq_alt.append(aln.query_qualities[pr.query_position])
                    cig = aln.cigartuples or []
                    clipped = sum(l for op, l in cig if op == 4)
                    clip_alt.append(clipped / max(aln.query_length or 1, 1))
                    if aln.has_tag("NM"):
                        nm_alt.append(aln.get_tag("NM"))
        n_ref, n_alt = len(mq["ref"]), len(mq["alt"])
        if n_total == 0:
            return out
        out["BAM_DP"] = n_total
        out["BAM_VAF"] = n_alt / (n_ref + n_alt) if n_ref + n_alt else NAN
        out["BAM_OTHER_FRAC"] = n_other / n_total
        out["BAM_MQ_ALT"] = float(np.mean(mq["alt"])) if n_alt else NAN
        out["BAM_MQ_REF"] = float(np.mean(mq["ref"])) if n_ref else NAN
        out["BAM_MQ0_FRAC"] = n_mq0 / n_total
        out["BAM_BQ_ALT"] = float(np.mean(bq_alt)) if bq_alt else NAN
        counts = (strand["ref"][0], strand["ref"][1], strand["alt"][0], strand["alt"][1])
        out["BAM_FS"] = fisher_strand(*counts)
        out["BAM_SOR"] = strand_odds_ratio(*counts)
        out["BAM_POS_BIAS"] = _mw_phred(rpos["ref"], rpos["alt"])
        out["BAM_MQ_BIAS"] = _mw_phred(mq["ref"], mq["alt"])
        out["BAM_CLIP_FRAC_ALT"] = float(np.mean(clip_alt)) if clip_alt else NAN
        out["BAM_NM_ALT"] = float(np.mean(nm_alt)) if nm_alt else NAN
        return out

    def annotate(self, chroms, positions, refs, alts) -> Dict[str, np.ndarray]:
        n = len(positions)
        out = {k: np.full(n, np.nan) for k in BAM_FEATURES}
        for i, (c, p, r, a) in enumerate(zip(chroms, positions, refs, alts)):
            vals = self.site(c, p, str(r), str(a))
            for k, v in vals.items():
                out[k][i] = v
        return out
