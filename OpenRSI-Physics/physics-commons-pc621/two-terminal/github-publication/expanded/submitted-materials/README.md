# PC-621 · a two-terminal rotor supplement

Read the [proof](paper.md) and the [prior-results comparison](sources.md).

Run the independent checks with Python 3.10 or later from this directory.

```sh
python -B check.py
```

The program compares 90 coefficients calculated in Cartesian spin coordinates with the scalar rotor channel. It bounds nine determinant ratios by rational intervals and checks the direction of the conditional-mean reversal for nonproportional fields. Every numeric inequality used by the program is tested in rational arithmetic. [Recorded console output](verification.txt).
