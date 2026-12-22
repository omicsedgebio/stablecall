"""Merge sorted single-base BED intervals from stdin into runs."""

import sys

cur = None
for line in sys.stdin:
    c, s, e = line.split("\t")
    s, e = int(s), int(e)
    if cur and cur[0] == c and s <= cur[2]:
        cur[2] = max(cur[2], e)
    else:
        if cur:
            print(f"{cur[0]}\t{cur[1]}\t{cur[2]}")
        cur = [c, s, e]
if cur:
    print(f"{cur[0]}\t{cur[1]}\t{cur[2]}")
