from capf.context import IntervalSet, gc_fraction, homopolymer_length, tandem_repeat


def test_homopolymer_length_includes_following_run():
    seq = "ACGTAAAAAAGC"
    assert homopolymer_length(seq, 4) == 6
    assert homopolymer_length(seq, 3) == 6  # indel anchored before the run
    assert homopolymer_length(seq, 0) == 1


def test_tandem_repeat_detects_dinucleotide():
    seq = "GGGACACACACACTTT"
    period, tract = tandem_repeat(seq, 6)
    assert period == 2 and tract >= 10


def test_no_repeat_in_random_sequence():
    assert tandem_repeat("ACGTTGCA", 3) == (0, 0)


def test_gc_fraction_ignores_n():
    assert gc_fraction("GCNNAT") == 0.5


def test_interval_overlap_and_containment_are_half_open():
    iv = IntervalSet.from_intervals({"20": [(100, 200), (150, 300), (500, 600)]})
    assert iv.overlaps("chr20", 299, 300)
    assert not iv.overlaps("20", 300, 301)
    assert iv.contains("20", 100, 300)
    assert not iv.contains("20", 290, 310)
    assert not iv.overlaps("21", 0, 1000)
