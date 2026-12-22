"""Minimal VCF reading (single-sample), enough for Clair3 output and GIAB truth sets."""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Call:
    chrom: str
    pos: int  # 1-based, as in VCF
    ref: str
    alts: tuple[str, ...]
    qual: float | None
    filt: str
    gt: tuple[int | None, ...]
    sample: dict[str, str]

    @property
    def is_variant(self) -> bool:
        """A PASS call with at least one non-reference allele."""
        return self.filt in {"PASS", "."} and any(a not in (None, 0) for a in self.gt)

    @property
    def kind(self) -> str:
        alt = next((self.alts[a - 1] for a in self.gt if a not in (None, 0)), self.alts[0] if self.alts else self.ref)
        if len(self.ref) == len(alt) == 1:
            return "SNV"
        return "INS" if len(alt) > len(self.ref) else "DEL" if len(alt) < len(self.ref) else "MNV"

    @property
    def indel_length(self) -> int:
        alt = next((self.alts[a - 1] for a in self.gt if a not in (None, 0)), self.ref)
        return abs(len(alt) - len(self.ref))

    @property
    def zygosity(self) -> str:
        called = [a for a in self.gt if a is not None]
        return "hom" if len(set(called)) == 1 else "het"


def _gt(text: str) -> tuple[int | None, ...]:
    return tuple(None if a == "." else int(a) for a in text.replace("|", "/").split("/"))


def parse_line(line: str) -> Call:
    f = line.rstrip("\n").split("\t")
    keys = f[8].split(":") if len(f) > 9 else []
    vals = f[9].split(":") if len(f) > 9 else []
    sample = dict(zip(keys, vals, strict=False))  # VCF may drop trailing FORMAT fields
    return Call(
        chrom=f[0],
        pos=int(f[1]),
        ref=f[3],
        alts=tuple(a for a in f[4].split(",") if a != "."),
        qual=None if f[5] == "." else float(f[5]),
        filt=f[6],
        gt=_gt(sample.get("GT", "./.")),
        sample=sample,
    )


def read_calls(path: Path | str) -> Iterator[Call]:
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt") as fh:
        for line in fh:
            if line and not line.startswith("#"):
                yield parse_line(line)


def site_key(c: Call) -> tuple[str, int, str, str]:
    """Allele-level key: genotype alleles as sequences, so index order does not matter."""
    alleles = (c.ref, *c.alts)
    gt = "/".join(sorted(alleles[a] if a is not None else "." for a in c.gt))
    return (c.chrom, c.pos, c.ref, gt)
