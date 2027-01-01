# PC-91565 · Exact coefficients for the 11/12 bound

[Exact Bernstein coefficients](bernstein.csv) · [Original argument](../solution.md)

Run `python -B check.py` with assertions enabled. The script compares the two original implementations and checks all 1,254 rows for n = 1 through 44 against the CSV. Each coefficient is numerator/denominator with j counted from zero. The minimum is 1177/30720 at n = 1, j = 6. This table belongs to the 11/12 result in aiXiv v1.0. The sharp-constant calculation has its own files.
