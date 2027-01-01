# PC-91549 · Compact interval certificate

[Compressed integer table](boxes.csv.gz) · [Original calculation](../compact.md)

Run `python check.py` to verify the grid partition, integer bounds, reported positive signs and the totals in [verification.txt](../verification.txt). This structural check takes the recorded enclosures as input. Run `python check.py --replay` with Python 3.12 and python-flint 0.9.0 to recalculate them with the original [interval kernel](../middle.py). The generator and replay share that kernel. Run `python build.py` in a separate working copy to regenerate the table.

The partition has 140 strips, 13,199 cells, 93,260 rate intervals and 166,177 leaf intervals. The term count summed over cells is 73,680.

* The time center is (2i+1)·2ʲ/32 and the rate center is cell+1/2. The chosen orders are n and m. Exponents e0 through e4 give strict upper bounds 2^e on the five error radii.
* The b endpoints are tick/1024 − 1/2. The x endpoints are tick/4096 − 1/32.
* Each determinant enclosure lies between (mid − rad)·2^unit and (mid + 1 + rad)·2^unit. The checker requires mid > rad ≥ 0.

The compact range is one part of the proof. See the original arguments for the endpoint ranges and remainder estimates.
