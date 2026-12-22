from stablecall.context import gc_fraction, homopolymer, tandem_repeat
from stablecall.features import call_features, neighbour_distances
from stablecall.vcf import parse_line, site_key


def test_homopolymer_at_boundary():
    #        0123456789
    ref = "ACGTTTTTGA"
    assert homopolymer(ref, 2) == ("T", 5)  # position 2 is G, next base starts the T run
    assert homopolymer(ref, 5) == ("T", 5)
    assert homopolymer(ref, 0)[1] == 1
    assert homopolymer("NNNNNN", 2)[1] == 0


def test_tandem_repeat_dinucleotide():
    ref = "GGCACACACACATT"
    period, span = tandem_repeat(ref, 5)
    assert period == 2 and span == 10
    assert tandem_repeat("ACGTACGA", 1) == (0, 0)


def test_gc():
    assert gc_fraction("GGCC", 1, flank=5) == 1.0
    assert gc_fraction("NNNN", 1) is None


LINE = "chr20\t11\t.\tT\tTA\t17.5\tPASS\t.\tGT:GQ:DP:AF\t0/1:15:30:0.4"


def test_parse_and_kind():
    c = parse_line(LINE)
    assert c.is_variant and c.kind == "INS" and c.indel_length == 1 and c.zygosity == "het"
    assert site_key(c) == ("chr20", 11, "T", "T/TA")
    assert not parse_line(LINE.replace("PASS", "RefCall")).is_variant


def test_site_key_ignores_allele_order():
    a = parse_line("chr1\t5\t.\tA\tC,G\t9\tPASS\t.\tGT\t1/2")
    b = parse_line("chr1\t5\t.\tA\tG,C\t9\tPASS\t.\tGT\t2/1")
    assert site_key(a) == site_key(b)


def test_call_features_context():
    ref = "ACGTTTTTGA" * 20
    c = parse_line(LINE.replace("\t11\t", "\t3\t"))
    f = call_features(c, ref)
    assert f["hp_length"] == 5 and f["is_ins"] == 1.0 and f["gq"] == 15 and f["af"] == 0.4


def test_neighbour_distances():
    assert neighbour_distances([10, 15, 40]) == [(None, 5.0), (5.0, 25.0), (25.0, None)]
