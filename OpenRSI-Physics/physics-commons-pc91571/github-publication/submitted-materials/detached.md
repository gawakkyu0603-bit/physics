# Three interior switches at explicit positive lengths

This supplements [the finite comparison](finite.md) for [PC-91571](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733). In each interval below, every maximizer among all measurable balanced $0\le m\le1$ has the form
$$
 m=\mathbf 1_{[0,x_1]\cup[x_2,x_3]},\qquad 0<x_1<x_2<x_3<1
$$
up to reflection and null sets. It is unique modulo these symmetries. The three cuts are within $0.0002$ of the rounded centers in the table.

| Thermal length | $x_1$ | $x_2$ | $x_3$ | Minimum drive |
|---|---:|---:|---:|---:|
| $[0.07999,0.08001]$ | 0.1580 | 0.5480 | 0.9088 | $(27,28)$ |
| $[0.09999,0.10001]$ | 0.1530 | 0.5627 | 0.9383 | $(33,34)$ |
| $[0.119995,0.120005]$ | 0.1483 | 0.5805 | 0.9743 | $(41,42)$ |

Thus the two configurations proved at the ends of the thermal-length range both occur at certified, explicitly specified finite lengths. The parameter values separating them remain open.

## Existence of a stationary candidate

Use the functions $G,f$ and their primitives $I,B$ from [finite.md](finite.md), with all coordinates measured from the left endpoint. Set $\sigma=(1,-1,1)$,
$$
 U=\sum_{i=1}^3 \sigma_i I(x_i),\quad h=U\cdot G-\lambda f,
 \quad X=(x_1,x_2,x_3,\lambda).
$$
For each fixed thermal length define the four-dimensional map
$$
 F(X)=\big(h(x_1),h(x_2),h(x_3),\sum_i\sigma_i B(x_i)\big).
$$
Its first three rows of derivatives in the cuts have entries
$$
 \sigma_j G(x_i)\cdot G(x_j)+\delta_{ij}h'(x_i),
$$
where the prime is a spatial derivative at fixed $U,\lambda$. The multiplier derivatives are $-f(x_i)$. The last row is $(\sigma_1f(x_1),\sigma_2f(x_2),\sigma_3f(x_3),0)$.

The [checker](detached.py) specifies decimal centers $X_0$ and takes radii $(10^{-4},10^{-4},10^{-4},5\cdot10^{-6})$ for the box $X_0+P$. Let $\mathcal J$ enclose the Jacobian throughout this box and throughout the entire length interval. The program computes an inverse $R$ of the midpoint matrix of $\mathcal J$ with interval enclosures and verifies
$$
 -RF(X_0)+(I_4-R\mathcal J)P\subset\mathrm{int}P .
$$
The matrix inverse must be finite for these checks to succeed. By the integral form of the mean-value formula the continuous map $X\mapsto X-RF(X)$ maps the closed box into itself. Brouwer's theorem yields a fixed point and hence a zero of $F$. This argument is applied separately at every thermal length in the interval with the same enclosures.

## Global comparison

Run the following in the directory containing both Python files, with python-flint 0.9.0 installed.

```text
python -I -B detached.py
```

The retained modes end at $N=108$. The tail bounds in Section 3 of finite.md still apply because $\ell>0.075$ and every omitted frequency exceeds 324. In particular $1/\ell+2<16$ and $1/\ell^2<178$, sufficient for the same factor 3 in all three derivative majorants. The omitted coordinates of $U$ have norm at most $T_0$ since the two intervals have total length at most one.

The remaining computations use the cell bounds and comparison of finite.md on the whole physical interval. Neighborhoods of the first two cuts have radius $0.011$ about their box midpoints. The third neighborhood has radius $0.008$. The code verifies successive derivative signs $-,+,-$ on these neighborhoods and the signs $+,-,+,-$ for $h$ in the intervening regions. At both clamps the derivative in the coordinate increasing from left to right is positive. Since the exact zeros lie in the three neighborhoods, these checks establish the required sign pattern. The signs for the first and last cells touching a clamp, and the estimate for $z$ there, follow by integration from that clamp. The five integral tests and the small-loss estimate are then verified for the full candidate box.

The orientation parameter $\eta$ in (2) is $0.15,0.13,0.10$ in order of increasing length. The following upper bounds are rounded upward. The first numerical column is the coefficient sum in (4), followed by (2) and the four integrals (3) in increasing order of $q$ in finite.md.

| Center | Small losses | Orientation | $1/2$ | $1$ | $2$ | $5$ |
|---|---:|---:|---:|---:|---:|---:|
| 0.08 | 0.202 | 0.034 | 0.372 | 0.185 | 0.092 | 0.037 |
| 0.10 | 0.183 | 0.027 | 0.330 | 0.166 | 0.082 | 0.034 |
| 0.12 | 0.175 | 0.021 | 0.300 | 0.153 | 0.076 | 0.031 |

All conditions in the comparison are strict, proving the asserted geometry and uniqueness.
