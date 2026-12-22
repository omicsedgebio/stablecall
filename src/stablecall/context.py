"""Reference-sequence context around a variant: homopolymers, short tandem repeats, GC.

Pure functions on a reference string and a 0-based position. These are the
"genome context" features that difficulty models such as StratoMod also use;
StableCall's model must beat a context-only baseline to be worth anything.
"""

from __future__ import annotations


def homopolymer(ref: str, i: int) -> tuple[str, int]:
    """Longest homopolymer that contains position i or i+1 (indels sit at run boundaries)."""
    best = ("N", 0)
    for p in (i, i + 1):
        if not 0 <= p < len(ref):
            continue
        b = ref[p].upper()
        if b not in "ACGT":
            continue  # assembly gaps (N) are not homopolymers
        lo = p
        while lo > 0 and ref[lo - 1].upper() == b:
            lo -= 1
        hi = p
        while hi + 1 < len(ref) and ref[hi + 1].upper() == b:
            hi += 1
        if hi - lo + 1 > best[1]:
            best = (b, hi - lo + 1)
    return best


def tandem_repeat(ref: str, i: int, max_period: int = 6) -> tuple[int, int]:
    """(period, span) of the longest exact tandem repeat (>= 2 copies) covering position i.

    Period 1 is a homopolymer and is excluded here (see ``homopolymer``). Returns (0, 0) if none.
    """
    s = ref.upper()
    best = (0, 0)
    for k in range(2, max_period + 1):
        for start in range(max(0, i - k + 1), i + 1):
            unit = s[start : start + k]
            if len(unit) < k or "N" in unit:
                continue
            lo = start
            while lo - k >= 0 and s[lo - k : lo] == unit:
                lo -= k
            hi = start + k
            while s[hi : hi + k] == unit:
                hi += k
            span = hi - lo
            if span >= 2 * k and lo <= i < hi and span > best[1]:
                best = (k, span)
    return best


def gc_fraction(ref: str, i: int, flank: int = 50) -> float | None:
    window = ref[max(0, i - flank) : i + flank + 1].upper()
    acgt = sum(window.count(b) for b in "ACGT")
    return None if acgt == 0 else round((window.count("G") + window.count("C")) / acgt, 4)
