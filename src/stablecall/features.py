"""Per-call features from one basecall run: what the user has, before any re-basecalling.

``call_features`` is pure (VCF record + reference). ``pileup_features`` reads the BAM
with pysam and is kept separate so the pure part can be tested without data files.
"""

from __future__ import annotations

from .context import gc_fraction, homopolymer, tandem_repeat
from .vcf import Call

FEATURES = [
    "qual",
    "gq",
    "dp",
    "af",
    "is_snv",
    "is_ins",
    "is_del",
    "indel_length",
    "is_het",
    "hp_length",
    "str_period",
    "str_span",
    "gc",
    "mapq_mean",
    "mapq0_frac",
    "alt_strand_balance",
    "baseq_mean",
    "indel_reads_frac",
    "softclip_frac",
    "dist_prev",
    "dist_next",
]


def _num(x: str | None) -> float | None:
    try:
        return float(x) if x not in (None, "", ".") else None
    except ValueError:
        return None


def call_features(c: Call, ref_seq: str, offset: int = 0) -> dict[str, float | None]:
    """Features from the VCF record and the reference. ``ref_seq[0]`` is 1-based position ``offset + 1``."""
    i = c.pos - 1 - offset
    _, hp = homopolymer(ref_seq, i)
    period, span = tandem_repeat(ref_seq, i)
    af = c.sample.get("AF")
    return {
        "qual": c.qual,
        "gq": _num(c.sample.get("GQ")),
        "dp": _num(c.sample.get("DP")),
        "af": _num(af.split(",")[0]) if af else None,
        "is_snv": float(c.kind == "SNV"),
        "is_ins": float(c.kind == "INS"),
        "is_del": float(c.kind == "DEL"),
        "indel_length": float(c.indel_length),
        "is_het": float(c.zygosity == "het"),
        "hp_length": float(hp),
        "str_period": float(period),
        "str_span": float(span),
        "gc": gc_fraction(ref_seq, i),
    }


def neighbour_distances(positions: list[int]) -> list[tuple[float | None, float | None]]:
    """Distance to the previous and next call (sorted positions in one contig)."""
    out = []
    for k, p in enumerate(positions):
        prev = float(p - positions[k - 1]) if k > 0 else None
        nxt = float(positions[k + 1] - p) if k + 1 < len(positions) else None
        out.append((prev, nxt))
    return out


def pileup_features(bam, c: Call, flank: int = 5) -> dict[str, float | None]:  # pragma: no cover - needs data
    """Read-level evidence at the call from a pysam AlignmentFile, via htslib's pileup engine.

    Only the 2 * flank + 1 columns around the call are visited, so the cost does not
    grow with read length (nanopore reads are often tens of kilobases).
    """
    p0 = c.pos - 1
    alt_base = next((c.alts[a - 1] for a in c.gt if a not in (None, 0)), None)
    snv = c.kind == "SNV"
    indel_reads: set[str] = set()
    at_site: dict[str, tuple[int, bool, bool, int | None, str | None, bool]] = {}
    for col in bam.pileup(
        c.chrom,
        max(0, p0 - flank),
        p0 + flank + 1,
        truncate=True,
        stepper="nofilter",
        min_base_quality=0,
        ignore_overlaps=False,
        max_depth=100000,
    ):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            if pr.is_del or pr.indel != 0:
                indel_reads.add(aln.query_name)
            if col.reference_pos == p0:
                qp = pr.query_position
                base = aln.query_sequence[qp] if qp is not None and aln.query_sequence else None
                q = aln.query_qualities[qp] if qp is not None and aln.query_qualities is not None else None
                cig = aln.cigartuples or []
                clipped = bool(cig) and (cig[0][0] == 4 or cig[-1][0] == 4)
                at_site[aln.query_name] = (aln.mapping_quality, aln.is_reverse, clipped, q, base, pr.is_del)
    n = len(at_site)
    if n == 0:
        return dict.fromkeys(
            ("mapq_mean", "mapq0_frac", "alt_strand_balance", "baseq_mean", "indel_reads_frac", "softclip_frac")
        )
    mapqs = [v[0] for v in at_site.values()]
    quals = [v[3] for v in at_site.values() if v[3] is not None]
    fwd = rev = 0
    for name, (_, is_rev, _, _, base, _) in at_site.items():
        supports = (base == alt_base) if snv else (name in indel_reads)
        if supports:
            rev += is_rev
            fwd += not is_rev
    alt = fwd + rev
    return {
        "mapq_mean": sum(mapqs) / n,
        "mapq0_frac": sum(m == 0 for m in mapqs) / n,
        "alt_strand_balance": (min(fwd, rev) / alt) if alt else None,
        "baseq_mean": (sum(quals) / len(quals)) if quals else None,
        "indel_reads_frac": len(indel_reads & set(at_site)) / n,
        "softclip_frac": sum(v[2] for v in at_site.values()) / n,
    }
