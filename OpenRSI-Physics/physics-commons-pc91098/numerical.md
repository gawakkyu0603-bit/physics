# Numerical supplement for PC-91098

The obstacle characterization of the [main proof](solution.md) gives
$$
 \boxed{3.24805<\Xi<3.252472}.
$$
This supplement uses a rational harmonic trial in each quadrant for the lower bound and a modified strip for the upper bound. The arbitrary-precision procedure in the main proof is independent of this example. Run `python check.py` with Python 3.10+ and python-flint (tested with version 0.9.0). The calculation uses integer arithmetic and Arb/Acb enclosures at 128 bits.

## 1. Lower certificate

Put $X=|\operatorname{Re}t|$, $Y=|\operatorname{Im}t|$, $z=X+iY$, $h(z)=(z-2)/(z+2)$ and
$$
 P(u)=\frac{99992}{10^{12}}\sum_{j=1}^{32} n_j u^j ,
 \qquad F=P\circ h.
$$
In increasing order the integers $n_j$ are

```
    52781095, 14336439, 9148922, 8609414, 6378938, 4925387, 4476532, 3879427,
    3251545, 2941206, 2672706, 2332126, 2099971, 1940114, 1735181, 1554132,
    1436305, 1304819, 1158239, 1052517, 974808, 900005, 814722, 669096,
    485734, 427456, 559326, 684660, 594066, 338892, 116842, 19043,
```

Define
$$
 a=\operatorname{Im}F(i),\qquad
 V(X,Y)=\operatorname{Im}F(z)-a,\qquad v(t)=2XY+V(X,Y).
$$
The checker gives $a=3.248050469909323941499\ldots$ to the indicated rounding and $P'(1)<75$. We have $v(\pm i)=0$ and $v=-a$ on the real line. We verify subharmonicity and $v\le H$ below. By (1)–(2) of the main proof, this certifies $\Xi\ge a$.

### Axes

The function $v$ is continuous and harmonic inside each quadrant. It suffices that the inward normal derivative from each axis into the first quadrant be nonnegative. Indeed integration by parts on the quadrants gives twice these derivatives as the distributional Laplacian on the corresponding axes, with no point contribution at zero since the pieces are smooth up to the corner.

At $Y=0$ the derivative is $2X+4P'(h(X))/(X+2)^2$, so we check $P'(2u-1)>0$ on $[0,1]$. At $X=0$ and $Y>0$, put $u=Y^2/(4+Y^2)$. Then $|h|=1$, $\operatorname{Re}h=2u-1$, $\operatorname{Im}h=Y(1-u)$, and $h'=(1-h)^2/4=-(1-u)h$. Thus the inward derivative divided by $Y$ is
$$
 2-\frac{99992}{10^{12}}(1-u)^2\sum_{j=1}^{32}j n_j U_{j-1}(2u-1),
$$
where $U_0=1$, $U_1(s)=2s$, $U_{j+1}(s)=2sU_j(s)-U_{j-1}(s)$. This uses the sine multiple-angle identity. We check positivity on $[0,1]$.

After clearing a positive factor, for a degree-$n$ polynomial $\sum c_j u^j$ the code uses the Bernstein control values multiplied by $n!$,
$$
 b_k=\sum_{j=0}^k c_j\binom{k}{j}j!(n-j)!.
$$
Positive values imply positivity throughout the interval since the Bernstein basis is nonnegative and sums to one. Otherwise split in halves. Repeatedly replacing neighboring values by their averages gives the two sets of control values along the left and right edges of the resulting triangle, by the binomial identity. The code uses sums and applies a common positive scale $2^n$ per split. The two polynomials of degrees 31 and 33 pass on 1 and 11 intervals, respectively, with maximum depth 7.

### Quadrant

Write
$$
 Z=1+X^2+Y^2,\qquad m=|1+z^2|=|z-i||z+i|,\qquad
 D=\frac{2mY^2}{Z+m}.
$$
By (3) of the main proof $H^2=4X^2Y^2+D$. Wherever $V\le0$ the desired inequality is automatic. For $V>0$ it suffices that
$$
 g=V(4XY+V)-D\le0.
$$

Two regions are handled without subdivision.

* For $|z|\ge128$, $|\operatorname{Im}P(h)|\le P'(1)|\operatorname{Im}h|$ by comparing $h$ with its conjugate in the unit disk. Also $|\operatorname{Im}h|=4Y/|z+2|^2\le4/|z|$. Hence $V<0$.
* Put $d=\max(X,|Y-1|)$. For $d\le2^{-16}$, $|F'|\le75$ since $|h|\le1$ and $|h'|\le1$. Thus $|V|\le150d$. Here $m\ge d$, $4XY\le8d$, $Y^2>0.99$ and $Z+m<3$ by direct substitution. Hence $D\ge d/2$ while $V(4XY+V)\le150\cdot158d^2\le d/2$.

The checker starts from $[0,128]^2$ and quarters each square not yet certified. Let $(x,y)$ be the center of a square of half-side $r$. With $B=(x+2-r)^2+(y-r)^2$ and
$$
 R=\sqrt{1-\frac{8(x-r)}{(x+2+r)^2+(y+r)^2}},
$$
we have $|z+2|^2\ge B$, $|h|\le R$, and throughout the square
$$
 |F'|\le L_1=4P'(R)/B,\qquad
 |F''|\le L_2=16P''(R)/B^2+2L_1/\sqrt B
$$
by positivity of the coefficients. Thus $V$ is enclosed by its center value plus or minus $2rL_1$. Each derivative $V_X=\operatorname{Im}F'$ and $V_Y=\operatorname{Re}F'$ is enclosed using $2rL_2$. The code first tests the sign of $V$, then a direct upper bound on $g$ using monotonicity of $m/(Z+m)$ in $m$ and separate lower and upper bounds on the two distances defining $m$.

If needed and $m$ is bounded away from zero, it also bounds $g$ by its center value plus $r$ times the sum of enclosures of $|g_X|$ and $|g_Y|$. The derivatives used are
$$
 \begin{aligned}
 D_X&=\frac{16XY^4}{m(Z+m)^2},\\
 D_Y&=\frac{4Ym}{Z+m}+\frac{8Y^3(2Y^2-Z)}{m(Z+m)^2},\\
 g_X&=4YV+(4XY+2V)V_X-D_X,\\
 g_Y&=4XV+(4XY+2V)V_Y-D_Y.
 \end{aligned}
$$
The distance bounds, the small neighborhood and the square coordinates use dyadic comparisons. The checker terminates with 50,140 accepted squares and maximum depth 23.

## 2. Upper certificate

Modify the strip used in the [proposal, §§3–4](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex). On $0<\operatorname{Re}\zeta<\pi/2$ take
$$
 t(\zeta)=i\frac{\sin(\rho\zeta)}{\sin(\rho u)},\qquad
 \rho=\frac{17}{20},\quad u=\frac{13}{16}.
$$
The left side maps into the real axis and $t(u)=i$. For any feasible $v$ of the main proof with exponent $\xi$, $v\circ t$ is subharmonic, bounded above on the left by $-\xi$ and on the right by $H(t(\pi/2+is))$. Its upper growth is $O(e^{2\rho |s|})$ from $H\le 1+|t|^2$. The strip Poisson comparison at $u$ gives
$$
 \xi\le \frac{2\sin(2u)}{\pi-2u}
 \int_0^\infty\frac{H(t(\pi/2+is))}{\cosh(2s)+\cos(2u)}\,ds .
$$
Indeed $\exp(2i\zeta)$ maps the strip to the upper half-plane, giving right-side density $\sin(2u)/[\pi(\cosh(2s)+\cos(2u))]$ and left mass $1-2u/\pi$. The Poisson integral is bounded below by $-\xi$. To apply the maximum principle on long rectangles add to it a positive multiple of $\cos(\beta(\operatorname{Re}\zeta-\pi/4))\cosh(\beta\operatorname{Im}\zeta)$ with $2\rho<\beta<2$, then let that multiple decrease to zero.

For $s\ge64$ the denominator exceeds $e^{2s}/4$ and $H\le(1+\sin^{-2}(\rho u))e^{2\rho s}$. The integral tail is thus below
$$
 \frac{4(1+\sin^{-2}(\rho u))}{2(1-\rho)}e^{-128(1-\rho)} .
$$
The finite integral uses Acb validated integration with analytic checks on both square roots. The formula uses $X^2=\cos^2(\rho\pi/2)\sinh^2(\rho s)/\sin^2(\rho u)$ and $Y=\sin(\rho\pi/2)\cosh(\rho s)/\sin(\rho u)$ in $H=\sqrt{4X^2Y^2+D}$. Both radicands are positive on the real segment. The computed integral on $[0,64]$ is $2.469964738625577$ within $10^{-14}$. Combining with the tail gives an upper bound less than $3.252472$.
