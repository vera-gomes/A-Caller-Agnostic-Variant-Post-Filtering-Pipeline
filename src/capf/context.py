"""Caller-independent genomic-context features.

These features depend only on the reference sequence, the variant alleles
and externally defined region annotations (for example the GIAB genome
stratifications). They take the same value for a given variant whichever
caller produced it, and they describe the sequence contexts where short-read
callers are known to fail (homopolymers, tandem repeats, low mappability,
segmental duplications, extreme GC).
"""

from __future__ import annotations

import bisect
import gzip
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

CONTEXT_FEATURES: Tuple[str, ...] = (
    "IS_INDEL",
    "INDEL_LEN",
    "HOMOPOLYMER_LEN",
    "STR_PERIOD",
    "STR_TRACT_LEN",
    "GC_100",
    "NEIGHBOURS_100",
)


def normalize_chrom(chrom: str) -> str:
    chrom = str(chrom)
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


# ---------------------------------------------------------------------------
# Sequence-context statistics
# ---------------------------------------------------------------------------


def homopolymer_length(seq: str, pos: int) -> int:
    """Length of the longest homopolymer that touches 0-based ``pos``.

    Both the base at ``pos`` and the base immediately after it are tried, so
    that an insertion or deletion anchored just before a run is assigned the
    length of that run.
    """
    best = 0
    for anchor in (pos, pos + 1):
        if not 0 <= anchor < len(seq):
            continue
        base = seq[anchor].upper()
        if base == "N":
            continue
        left = anchor
        while left > 0 and seq[left - 1].upper() == base:
            left -= 1
        right = anchor
        while right + 1 < len(seq) and seq[right + 1].upper() == base:
            right += 1
        best = max(best, right - left + 1)
    return best


def tandem_repeat(seq: str, pos: int, max_period: int = 6, min_copies: int = 2) -> Tuple[int, int]:
    """Shortest-period exact tandem repeat overlapping 0-based ``pos``.

    Returns ``(period, tract_length)``; ``(0, 0)`` when no repeat of at least
    ``min_copies`` copies and period 2..``max_period`` covers the position.
    Homopolymers (period 1) are reported separately.
    """
    seq = seq.upper()
    best = (0, 0)
    n = len(seq)
    for period in range(2, max_period + 1):
        for offset in range(period):
            start = pos - offset
            if start < 0 or start + period > n:
                continue
            unit = seq[start : start + period]
            if "N" in unit or len(set(unit)) == 1:
                continue
            left = start
            while left - period >= 0 and seq[left - period : left] == unit:
                left -= period
            right = start + period
            while right + period <= n and seq[right : right + period] == unit:
                right += period
            # Allow a partial trailing copy, as repeat finders usually do.
            k = 0
            while right + k < n and k < period and seq[right + k] == unit[k]:
                k += 1
            tract = right + k - left
            if tract >= min_copies * period and left <= pos < right + k and tract > best[1]:
                best = (period, tract)
    return best


def gc_fraction(seq: str) -> float:
    seq = seq.upper()
    acgt = sum(seq.count(b) for b in "ACGT")
    if acgt == 0:
        return float("nan")
    return (seq.count("G") + seq.count("C")) / acgt


# ---------------------------------------------------------------------------
# Region annotations (BED)
# ---------------------------------------------------------------------------


class IntervalSet:
    """Sorted, merged half-open intervals per chromosome with O(log n) lookup."""

    def __init__(self) -> None:
        self._starts: Dict[str, List[int]] = {}
        self._ends: Dict[str, List[int]] = {}

    @classmethod
    def from_bed(cls, path: str | Path) -> "IntervalSet":
        raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.split("\t")
                raw[normalize_chrom(fields[0])].append((int(fields[1]), int(fields[2])))
        return cls.from_intervals(raw)

    @classmethod
    def from_intervals(cls, raw: Dict[str, Iterable[Tuple[int, int]]]) -> "IntervalSet":
        obj = cls()
        for chrom, intervals in raw.items():
            merged: List[List[int]] = []
            for start, end in sorted(intervals):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            obj._starts[chrom] = [m[0] for m in merged]
            obj._ends[chrom] = [m[1] for m in merged]
        return obj

    def overlaps(self, chrom: str, start: int, end: int) -> bool:
        """True if the half-open interval [start, end) overlaps any region."""
        chrom = normalize_chrom(chrom)
        starts = self._starts.get(chrom)
        if not starts:
            return False
        i = bisect.bisect_right(starts, end - 1) - 1
        return i >= 0 and self._ends[chrom][i] > start

    def contains(self, chrom: str, start: int, end: int) -> bool:
        """True if [start, end) lies entirely inside one region."""
        chrom = normalize_chrom(chrom)
        starts = self._starts.get(chrom)
        if not starts:
            return False
        i = bisect.bisect_right(starts, start) - 1
        return i >= 0 and self._ends[chrom][i] >= end


# ---------------------------------------------------------------------------
# Feature computation for a table of variants
# ---------------------------------------------------------------------------


class ContextAnnotator:
    """Compute context features from a reference FASTA and optional BEDs.

    Parameters
    ----------
    fasta_path
        Indexed reference FASTA (the same build the calls are on).
    stratifications
        Mapping from a short feature name (for example ``"LOWMAP"``) to a BED
        file; each becomes a binary feature ``STRAT_<name>``.
    flank
        Half-width of the window used for sequence-context statistics.
    """

    def __init__(
        self,
        fasta_path: Optional[str] = None,
        stratifications: Optional[Dict[str, str]] = None,
        flank: int = 50,
    ) -> None:
        self.fasta = None
        if fasta_path:
            import pysam

            self.fasta = pysam.FastaFile(fasta_path)
            self._contig_map = {normalize_chrom(c): c for c in self.fasta.references}
        self.flank = flank
        self.strat = {
            name: IntervalSet.from_bed(path) for name, path in (stratifications or {}).items()
        }

    @property
    def feature_names(self) -> List[str]:
        names = list(CONTEXT_FEATURES)
        names += [f"STRAT_{name}" for name in self.strat]
        return names

    def _window(self, chrom: str, pos0: int) -> Tuple[str, int]:
        contig = self._contig_map.get(normalize_chrom(chrom))
        if contig is None:
            return "", 0
        start = max(0, pos0 - self.flank)
        end = min(self.fasta.get_reference_length(contig), pos0 + self.flank + 1)
        return self.fasta.fetch(contig, start, end), pos0 - start

    def annotate(self, chroms, positions, refs, alts) -> Dict[str, np.ndarray]:
        n = len(positions)
        out = {name: np.full(n, np.nan) for name in self.feature_names}
        chroms = list(chroms)
        positions = np.asarray(positions, dtype=np.int64)

        # Local density of candidate calls (any caller-specific call set is
        # treated identically; dense clusters flag misalignment).
        order = np.lexsort((positions, [normalize_chrom(c) for c in chroms]))
        sorted_chroms = [normalize_chrom(chroms[i]) for i in order]
        sorted_pos = positions[order]
        density = np.zeros(n)
        start = 0
        while start < n:
            end = start
            while end < n and sorted_chroms[end] == sorted_chroms[start]:
                end += 1
            block = sorted_pos[start:end]
            lo = np.searchsorted(block, block - 100, side="left")
            hi = np.searchsorted(block, block + 100, side="right")
            density[order[start:end]] = hi - lo - 1
            start = end
        out["NEIGHBOURS_100"] = density

        for i, (chrom, pos, ref, alt) in enumerate(zip(chroms, positions, refs, alts)):
            ref, alt = str(ref), str(alt)
            out["IS_INDEL"][i] = float(len(ref) != len(alt))
            out["INDEL_LEN"][i] = float(len(alt) - len(ref))
            pos0 = int(pos) - 1
            if self.fasta is not None:
                window, centre = self._window(chrom, pos0)
                if window:
                    out["HOMOPOLYMER_LEN"][i] = homopolymer_length(window, centre)
                    period, tract = tandem_repeat(window, centre)
                    out["STR_PERIOD"][i] = period
                    out["STR_TRACT_LEN"][i] = tract
                    out["GC_100"][i] = gc_fraction(window)
            span_end = pos0 + max(len(ref), 1)
            for name, intervals in self.strat.items():
                out[f"STRAT_{name}"][i] = float(intervals.overlaps(chrom, pos0, span_end))
        return out
