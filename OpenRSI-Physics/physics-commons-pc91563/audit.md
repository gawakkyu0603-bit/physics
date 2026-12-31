# Independent audit of nonlinear Love-wave stability

I reviewed the manuscript with SHA-256 `F149F7AFFAD0B963240EA0C709D168B664AD67BEDF65736F7D8E24C5CF97ED35` against [PC-91563](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) and the [fixed Zhang–Cui proof](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md). I found no gap in the claims. The full two-variable, two-model estimate improves to $O_\eta(D^{-1/2})$. The sharp $\Theta_\eta((\log D)/D)$ is proved for comparison to a free reference. The question for two arbitrary models remains open.

## Continuation and weighted norm

The Volterra kernel follows by integrating $Y''-2\kappa Y'=(Q-p^2W)Y$ backwards. On the right half-plane the exponential in that kernel is bounded by one. The resulting $Y-1=O(\eta/|\kappa|)$ and $Y'=O(\eta)$ estimates are uniform at bounded $p$. A disk around each of the two free poles contains exactly one simple root for sufficiently large $\Re\kappa$ by Rouché. The finite chains joining the measured branch to these disks need only local inverses along paths. Avoiding the isolated poles and critical points of $p\tan p$ suffices. At self-intersections the order of the local inverses along a path specifies the sheet. The fundamental branch is separated on the measured compact interval by the smallness assumption.

For the common value $p=p_{j,A}$ the derivative of $y'_Ay_B-y_Ay'_B$ is $(q-p^2w)y_Ay_B$. The Wronskian is zero at 1 and equals $-y_A(0)F_B/\cos p$ at zero. This confirms the sign and uses no continuation of the second model beyond what is needed for the small disk. On that disk $\cos p$ stays away from zero because $c$ is fixed before the smallness radius is chosen.

With the stated Fourier convention the norm of the transform is $\sqrt\pi\|e^{-2cx}u\|_2$. The error in (2) is controlled by the weighted norm $X_c$ on the entire $c$-line, so its squared integral is bounded by a constant times $X_c^2\pi/c$. The two constant rows have nonzero determinant. Choosing $c$ before removing the weight permits absorption uniformly, including the case $X=0$. The zero-extended profiles are in $H^1$ with vanishing endpoint traces. The differentiated weights cost only a fixed factor depending on $c$. The order in which the fixed constants are chosen avoids dependence on $\delta$ and on the unknown profiles.

## Half-plane estimate and free reference

On the left boundary of the right half-plane, division by $B^m$ preserves the boundary $L^2$ norm exactly. The only pole introduced inside the domain lies in the disk removed from the contour. On both fixed circles the positive lower bound for $|B|$ allows one common $\theta$ small enough that $\max|B|^{-m}\le e^{\gamma D/2}$. For every fixed $m$, the integral at infinity vanishes by the $O(1/|\kappa|)$ bound. The vertical-line Cauchy convolution has Fourier multiplier supported on one half-line, of modulus at most one. Its $L^2$ bound is uniform in $m$. The smaller circle keeps the evaluation distance positive near the first circle. Away from both circles the remainder is bounded by $C\delta^{\gamma/2}/|\tau|$, square integrable uniformly in $N$. The disk itself contributes $O(\delta^\gamma)$ before division. The maximum of $|B(c+i\tau)|^m$ on $|\tau|\le N$ therefore gives (5) with the factor $X$ and no growing factor in $N$. Taking $N=\epsilon\sqrt D$ makes the coefficient of $X$ arbitrarily small after the fixed constants are set.

For the free reference the implicit equation is regular in $1/\kappa$ at zero since $\sin(a_j)\ne0$. Thus the same branch exists on a whole exterior annulus. The integral defining $G_j$ uses the reference root for both solutions and requires no unknown-model continuation of roots into the left half-plane. The scaled two-component ODE bound grows at most exponentially in $|\kappa|$. The harmonic weight on the inner boundary of the annulus is at least $\log 2/\log(4N/c)$ throughout $c\le|\kappa|\le2N$. This yields exponential smallness on the required vertical segment for $N=\epsilon D/\log D$. Its square root of length in the norm is negligible.

## Single-model obstruction

For $Q=v'+v^2$ direct differentiation gives $y'=vy-\kappa z$, $z'=-\kappa y-vz$. This yields the stated first-order system and $y'(0)+\kappa y(0)=2\kappa b(0)$. Each odd term in the backward expansion has negative sign and alternating exponent starting at the smallest integration variable. The pushforward coordinate lies between the two extreme variables, so the map preserves the closed supporting interval. Its simultaneous translation identity handles differentiation without differentiating a boundary of the ordered simplex. The resulting multilinear bounds are summable near zero. The inverse maps real inputs to real profiles by local uniqueness. Using a larger interval for the translation argument gives smoothness of the inverse image while preserving its original compact support. The hyperbolic-sine identity enforces exactly zero integral for $v$, hence $s$ returns to one beyond the insertion.

A concrete choice of moment coefficients before normalization is $c_j=(-1)^j\binom nj$, $0\le j\le n$. On substituting the scaled bump coordinate, each moment of order $r<n$ involves a polynomial of degree at most $r$ in $j$, so the finite difference cancels it identically. After Euclidean normalization of the coefficients, disjoint supports give derivative norms of orders $\lambda/m$ and $\lambda$ for the first and second derivatives respectively. Poincaré and the cubic $H^1$ estimate keep the stated lower bound for $Q$. Stirling's estimate yields $4^n/n!\le\exp(-(2-o(1))D)$ for the chosen $n$. Uniform root simplicity gives the data bound. For any strict interior reference, the insertion lies beyond its supports. The coefficient of the growing solution reaches the common substrate across the free gap unchanged in the global exponential basis, and the decaying coefficient multiplies the determinant that vanishes at the reference root. The same bound follows.

I reran `python -I -B check.py`, obtaining 84 exact coefficient matches and PASS. I also verified the moment vectors independently by the following integer calculation.

```python
from math import comb, factorial
for n in range(1,41):
    c = [(-1)**j*comb(n,j) for j in range(n+1)]
    sums = [sum(c[j]*j**r for j in range(n+1)) for r in range(n+1)]
    assert sums == [0]*n + [(-1)**n*factorial(n)]
print("40 moment vectors verified.")
```
