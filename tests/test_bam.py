import numpy as np
import pysam
import pytest

from capf.bamfeatures import BamAnnotator


@pytest.fixture()
def bam(tmp_path):
    rng = np.random.default_rng(3)
    ref = "".join(rng.choice(list("ACGT"), 2000))
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr20\n" + ref + "\n")
    pysam.faidx(str(fa))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr20", "LN": 2000}]}
    path = tmp_path / "reads.bam"
    snv_pos0 = 1000
    alt = "A" if ref[snv_pos0] != "A" else "C"
    reads = []
    # 10 ref reads (5 per strand), 6 alt reads all on the forward strand,
    # plus 4 reads carrying a 2-bp insertion after position 1500.
    for i in range(20):
        start = 950 + i
        seq = list(ref[start : start + 100])
        rev = False
        if 10 <= i < 16:
            seq[snv_pos0 - start] = alt
        else:
            rev = i % 2 == 1
        a = pysam.AlignedSegment()
        a.query_name, a.reference_id, a.reference_start = f"r{i}", 0, start
        a.query_sequence, a.cigarstring = "".join(seq), "100M"
        a.mapping_quality = 60 if i < 10 else 30
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.flag = 16 if rev else 0
        a.set_tag("NM", 1 if 10 <= i < 16 else 0)
        reads.append(a)
    for i in range(4):
        start = 1450
        left, right = ref[start:1501], ref[1501:1549]
        a = pysam.AlignedSegment()
        a.query_name, a.reference_id, a.reference_start = f"ins{i}", 0, start
        a.query_sequence = left + "GG" + right
        a.cigarstring = f"{len(left)}M2I{len(right)}M"
        a.mapping_quality = 60
        a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
        reads.append(a)
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))
    return str(path), str(fa), ref, alt


def test_snv_read_level_features(bam):
    path, fa, ref, alt = bam
    f = BamAnnotator(path, reference=fa).site("chr20", 1001, ref[1000], alt)
    assert f["BAM_DP"] == 20
    assert f["BAM_VAF"] == pytest.approx(6 / 20)
    assert f["BAM_MQ_ALT"] == pytest.approx(30)
    assert f["BAM_MQ_REF"] > 30
    assert f["BAM_FS"] > 5  # all alt reads on one strand
    assert f["BAM_NM_ALT"] == pytest.approx(1)


def test_insertion_allele_assignment(bam):
    path, fa, ref, _ = bam
    anchor = ref[1500]
    f = BamAnnotator(path, reference=fa).site("chr20", 1501, anchor, anchor + "GG")
    assert f["BAM_VAF"] == pytest.approx(4 / 4)
    wrong = BamAnnotator(path, reference=fa).site("chr20", 1501, anchor, anchor + "TT")
    assert wrong["BAM_OTHER_FRAC"] == pytest.approx(1.0)
