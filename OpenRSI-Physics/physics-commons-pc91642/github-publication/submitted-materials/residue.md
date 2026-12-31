# A residue test at ends over the origin

This supplements the exterior-lift test for [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). We use its notation and its equation (E). The underlying boundary identity and the signed crossing rule come from [#16181, §§2–3](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md).

Let $M=|D|/\pi>0$ and let $E$ be the component over the exterior of the $z$-oval adjacent to the distinguished lift $L$. For each $q$ above $w=0$ write
$$
 e_q=\operatorname{ord}_q w,\qquad
 a_q=\frac1{e_q}\operatorname{Res}_q(z\,dw).
$$
The number $a_q$ is exactly the coefficient of $w^{-1}$ in each of the $e_q$ inverse Puiseux branches at $q$. Indeed one can take a local parameter $t$ with $w=t^{e_q}$. It vanishes if $z$ is finite there.

**Necessary condition.** Suppose $p\in E$ is a pole of $z$ of order $h_p$ with $w(p)=0$. List the inverse sheets over a punctured sector at $w=0$, writing $q_j$ for their limiting points and $i$ for the endpoint of a chosen distinguished path approaching $p$. Thus $q_i=p$. There are integers $n_j$ such that
$$
        n_i=0,\qquad
        \frac{h_p}{e_p}M
                =a_p-\sum_{j\ne i} n_j a_{q_j}.
 \tag{1}
$$
In particular, if all residues above zero vanish, no such pole can belong to $E$, regardless of the number of divergent inverse sheets. The other sheets at the same point as $p$ must be counted when $e_p>1$.

**Proof.** Start in the exterior $z$-collar. The $w$-value is then inside the reflected oval because reflection interchanges the two local sides of $L$. Thus the initial germ of $f^*$ is the uncorrected inner Cauchy integral. Continue along a path in $E$ to the given sector, with transverse crossings as in the exterior-lift proof. The result on that sector is a bounded holomorphic term plus $\sum_j n_j z_j(w)$ with signed integer crossing counts. No added branch can end at label $i$. By uniqueness of lifts that would require the actual path in $E$ to pass through $L$, which is disjoint from $E$.

Equation (E) multiplied by $dw$ reads
$$
            f^*(w)\,dw=\lambda\,d(zw)+C(z)\,dz-w\,dz .
$$
Take residues in a common power parameter resolving all the branches, dividing by the order of $w$ in that parameter. The exact differential contributes zero. The term $C(z)\,dz$ has normalized residue $-M h_p/e_p$ since $C(z)=M/z+O(z^{-2})$ near infinity. Finally $-w\,dz$ and $z\,dw$ differ by an exact differential. This gives (1), including its sign.

The same integers satisfy further conditions at every exponent $\nu>1$. If $c_{j,\nu}$ denotes the coefficient of $w^{-\nu}$ in the consistently chosen branch on the sector, then
$$
       \sum_{j\ne i} n_j c_{j,\nu}
       =\big(\lambda+(1-\lambda)\nu\big)c_{i,\nu}.
 \tag{2}
$$
Indeed $C(z)\,dz/dw=O(w^{-1})$ on the distinguished branch, and the remaining two terms of (E) act diagonally on these powers. No analogous omission of the Cauchy term at exponent one is valid.

## A family with many divergent sheets

Fix integers $m\ge2$ and $s>m$ with $\gcd(m,s)=1$, write $N=s+1$ and take $0<c<1/N$. Define the boundary by
$$
       z=\xi(1-c\xi^m)^{s/m},\qquad |\xi|=1 ,
 \tag{3}
$$
using the logarithm of $1-c\xi^m$ normalized to zero at $\xi=0$. The derivative of the polar angle with respect to $\arg\xi$ is
$$
       \operatorname{Re}\frac{1-Nc\xi^m}{1-c\xi^m}
                   \ \ge\ 1-\frac{sc}{1-c}>0 .
$$
The total winding is one. Thus this is a regular analytic Jordan curve, centered by its rotational symmetry of order $m$.

With $t=\xi^m$ the two coordinates satisfy
$$
 z^m=A(t)=t(1-ct)^s,\qquad w^m=A(1/t).
 \tag{4}
$$
They define a connected $m^2$-sheeted cover of the $t$-sphere after normalization. Indeed on the complement of $0,\infty,c,1/c$ the sheets are choices of two independent roots. The local winding vectors at $1/c$ and $c$ are $(s,0)$ and $(0,s)$ modulo $m$, generating every shift of the roots. Each of the four exceptional values has inertia order $m$, the vectors at zero and infinity being $(1,-N)$ and $(-N,1)$. Hence each has $m$ preimages of degree $m$. Riemann–Hurwitz gives $2g-2=2m^2-4m$, or $g=(m-1)^2$.

This is the normalization of the plane correspondence. In fact $A(t)$ and $A(1/t)$ generate $\mathbb C(t)$. If their map from the sphere to its normalized image had degree $l>1$, the image normalization would be a sphere by Riemann–Hurwitz. The two coordinate functions have unique poles upstairs at $\infty$ and $0$, respectively. Their poles on the image are distinct points with singleton fibers. In a coordinate taking these points to $\infty,0$, the map is a constant times $t^l$. This contradicts the simple zero of $A(t)$ at $0$. Thus $t$ belongs to $\mathbb C(z,w)$ by (4). In particular the boundary lies in the irreducible plane image of this cover. A real polynomial vanishing on the boundary follows by restricting the real and imaginary parts of its complex equation to $w=\bar z$ and taking a nonzero part.

Every pole of $z$ lies over $t=\infty$, and there are $m$ such poles, each of order $N$ with $w$ vanishing simply. With $v=1/t$ small, $w^m=A(v)$ and $A'(0)=1$, so $v$ is a holomorphic function of $w^m$ with a simple zero in that argument. The other equation gives
$$
                  z=w^{-N} H(w^m),\qquad H(0)\ne0
$$
with $H$ holomorphic for each choice of branch. Indeed $z^m=v^{-N}(v-c)^s$. A term of exponent $-1$ would require $m\mid (N-1)=s$, impossible. Thus every residue in (1) vanishes, while all the poles have $\mu=N>1$. The component $E$ must contain a pole of $z$ by properness over the exterior including infinity. This contradicts (1), so (3) cannot rotate.

## Scope of the example

The preimages of the two open sides of $|t|=1$ are each connected. The two local winding vectors on either side generate both shifts. The circle lifts to $m$ components, since its winding vector $(1,-1)$ has order $m$. Formula (3) with $w=\bar z$ traverses one of them. Thus this component does not separate the normalization, as the others still join the two sides. The generic $z$ fiber has $N$ blocks of size $m$ given by the values of $t$ in (4). Consequently neither the nonseparating double transitivity criterion of #16181 nor a rational parametrization applies.

All poles are eligible for the initial exterior order test. The two divisors of the tangent pole test are $B_z=N z^*[0]$ and $B_w=N w^*[0]$. For $G=dw/dz$ the table gives local orders and the coefficient of $B_w\wedge(B_z+\operatorname{div}G)$. Use $A'(t)=(1-ct)^{s-1}(1-Nct)$. Outside the table all three orders vanish.

| $t$ | number | $\operatorname{ord}dz$ | $\operatorname{ord}dw$ | minimum |
|---|---:|---:|---:|---:|
| $0$ | $m$ | $0$ | $-N-1$ | $-1$ |
| $\infty$ | $m$ | $-N-1$ | $0$ | $N$ |
| $c$ | $m$ | $m-1$ | $s-1$ | $s-m$ |
| $1/c$ | $m$ | $s-1$ | $m-1$ | $0$ |
| $1/(Nc)$ | $m^2$ | $1$ | $0$ | $-1$ |
| $Nc$ | $m^2$ | $0$ | $1$ | $0$ |

Thus $\deg G=2mN$, while $\deg(B_z\vee B_w)=2mN^2$ and the refined minimum has degree $2m(s-m)>0$. Both necessary inequalities hold. The obstruction here comes from retaining the coefficient at exponent one.
