The main manuscript was renamed from proof.md to solution.md. For digest checks of the reviewed supplements, reverse this link change by replacing the parenthesized target (solution.md) by (proof.md) in contacts.md and conditional.md while retaining all final line breaks. The second review identifies the final revisions.

# Independent review of compact saturation in PC-91043

Reviewed 2026-12-27 UTC. The reviewed proof has SHA-256

    238181129153506F91EE9434DC409C924C40671E3ACA0E4718F705EB048DAA3E

I compared the proof with [the actual question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) and [the fixed manuscript of Zhang and Cui](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.tex), particularly §§2–8. The latter supplies the leading constant, the limiting dual, vague compactness, a common rim atom and a common adjacent gap. I found no fatal issue with the further conclusions of this proof. Its characterization still allows the possibility of more than one limit. A further reduction to masses on isolated rings is given at the end.

## Complementarity and the nonlocal equation

The plane measure corresponding to $\rho$ is $3\,dX/(2\pi)$, so the lower bound on $Lw$ is $-3\,dX$. The reference term has the opposite sign to the actual load in $D_\ell$. The minus sign from $L|X|=-2\pi\delta_0$ therefore gives the stated sign for $LV_\ell$. The locally bounded variation estimate follows by testing with a translated bump and adding back the positive reference density. For the convolution formula, the high-frequency symbol times $|\xi|^3$ is exactly $1-\eta$ even near zero. There is no polynomial ambiguity. The kernel is locally a smooth function minus $|X|/(2\pi)$, and its rapid decay controls the measure tails with the stated growth. This proves equicontinuity before taking limits.

The fixed dual works for all subsequences. Each localized test in §7 of the fixed manuscript has finite first absolute moment on the inverse side, so its identity with $D$ follows with that test held fixed. Its variation off zero is at most one, and its central atom makes no contribution. The total nonnegative deficit tends to zero since the pairing tends to $K$. Local weak convergence of the signed measures off zero then implies that positive dual mass is confined to $w=2K$ and negative dual mass to $w=0$. This argument does not require convergence in total variation of the approximants.

The off-diagonal kernel of $L$ is positive with coefficient $9/(2\pi)$, since $\Delta |Z|^{-3}=9|Z|^{-5}$. With Fourier sign $e^{-iX\cdot\xi}$ the coordinate commutator is $-3\partial_j\Lambda$. These signs give (5) and the direction of (7). Subtracting the local odd cubic leaves an integrable majorant of radial order $s^{-1+\alpha}\,ds$. For (6), $-(s v')'\ge-C_0s$ for $v=\Lambda W$. The left average bounds $rv'(r)$ from above and the right average from below up to $O(C_0rt)$. The corresponding test has $L^1$ norm $O(r/t)$ after one divergence and second derivatives of norm $O(r/t^3)$, giving (6) after dividing by $r$.

The displayed regularity estimates use $r\ge2$, whereas the general statement of (7) allows support outside the unit disk. The same proof works for $r\ge r_0>0$ upon taking $t<\min(1/4,r_0/4)$ and letting the constants depend on $r_0$. One can also restrict (7) to cutoffs supported outside radius two throughout the saturation argument. I suggested this minor clarification. The compact-cutoff passage by smoothing uses the continuity of the measure test functions and local $L^1$ convergence of the differentiated half-Laplacian. For the extension at infinity one can subtract an outer rising cutoff, since the original cutoff is exactly one by then. Its commutator tends pointwise to zero and has a uniform bound.

## Exact saturation

The negative central integral used in (8) is $-2\pi K/3$. For $|Y|\ge R$ and $|X|\le R/2$ the normalized kernel ratio is bounded by 32, so integrability of the fixed dual suffices for uniform convergence on that range. Outside the transition the commutator where $\chi=1$ is nonpositive. These two facts give the weighted $w$ integral on the left of (8), alongside the $u$ integral. Iteration across radii in ratio four yields all polynomial decay rates.

For (10), the closest previous shell ends at $r_n$ and is separated from the new cutoff by $d_n/3=d_{n-1}/6$. All earlier separations are at least the asserted $d_j/6$. The segment ending at $R$ has fixed separation even at $n=0$. Thus $\sum d_j^{-5}T_j=O(R^{-100})$ uniformly. To estimate $LW$ on the transition, subtract the nonnegative exterior contribution of $w-W$ from $Lw$. The portion at radii below $R/2$ and above $2R$ is $O(R^{-3})$ by boundedness of $w$, and shell masses cost at most $O(R^5\sum d_j^{-5}T_j)$. The collar with width $d_n/40$ stays inside the plateau of $\zeta$.

The small-ball estimate gives $\delta\le C R^{-95/3}2^{-100n/3}$. Thus the scale $\delta^{1/3}$ fits the collar, and the largest derivative loss $d_n^{-5}\delta^{1/6}$ still has the decaying factor $2^{-5n/9}$ up to a fixed constant. Interpolating the gradient difference bounds gives $C\delta^{1/6}d_n^{-5/3}$, which suffices for the weaker displayed $d_n^{-2}$ estimate. The error multiplier can consequently be chosen below $2^{-100}$ after all fixed factors, uniformly in $n$. Both terms in the tail are nonnegative there, so the limit of the shrinking-shell estimate gives actual vanishing. Rapid decay alone would have been insufficient.

## Recovery and moment checks

The radial factor in (12) is $rLw(r)$, giving the $r^{-4}$ tail. The resulting second absolute moment is finite, and the Fourier multiplier and all its derivatives through order two vanish at zero. This gives the zeroth and quadratic moments only. The first radial moment uses (13) at the origin and equals $-K$. The convolution argument is valid after smoothing because the first absolute moment controls the unbounded kernel. It also gives uniqueness of the companion $w$ once $\mu$ is fixed.

For the converse, $\ell^3\int y\,dQ_\ell=1-K\ell^3+o(\ell^3)$ supplies a nonnegative unused probability at the center. The residual $w-K$ has absolute value at most $K$. The remaining integral is bounded by $C\ell^2x$ using the second absolute moment, so the normalized supremum is at most $\sqrt{K^2+C^2\ell^2}$. The lower test uses the ordinary potential of the compact dual and the same finite second moment estimate for its inverse. It only charges variation off zero. This gives the claimed two-sided $O(R^{-5})$ correction and recovers every indicated pair. Finally, the exterior expansion has nonzero coefficients at every even moment, so equality of the analytic tails on any interval implies equality of the compact radial functions.

## Additional consequence from the review

**Distinct limits would have to differ in the mass of at least one isolated ring at an inverted radius strictly between $1$ and $T$.** The possible radii form a fixed at most countable set depending on the dual. This criterion concerns the limiting measures. It does not prove their equality.

Indeed, let $F=w_1-w_2$ for two limiting pairs with the same fixed dual. The function $F$ is continuous and compactly supported, $LF=2\pi(\mu_1-\mu_2)$ is a finite signed measure, and $F=0$ on $\operatorname{supp}\beta$ away from zero by complementarity. If $F$ is nonzero, then
$$
             2\pi\int F\,d(\mu_1-\mu_2)>0 .
$$
To check this, convolve $F$ with a real smooth compactly supported approximation to the identity and pair the smoothed function with its image under $L$. The left side converges to the displayed expression by uniform continuity and finite variation. On the Fourier side each pairing is $(2\pi)^{-2}\int|\xi|^3|\widehat F(\xi)|^2|\widehat\zeta_\epsilon(\xi)|^2\,d\xi$. Fatou's lemma gives strict positivity unless $F=0$.

It remains to describe the zeros of $\phi$ outside $\operatorname{supp}\beta$. In any open component $(a,b)$ of its radial complement at positive radii the ordinary distance representation has a Laurent expansion
$$
 \phi(r)=\sum_{m\ge0}\binom{1/2}{m}^{\!2}
 \left(
      r^{1-2m}\int_{[0,a]}t^{2m}\,d\beta(t)
     +r^{2m}\int_{[b,\infty)}t^{1-2m}\,d\beta(t)
 \right).
$$
If $b=\infty$ the second term is absent. The series converges on compact subannuli $a<|r|<b$ by the angular expansion and the finite first absolute moment. The two sets of exponents are disjoint. If $\phi$ vanished identically there, the inner measure would have every polynomial moment in $t^2$ zero. The outer measure $t\,d\beta(t)$ would have every polynomial moment in $t^{-2}$ zero. Both measures would vanish by compact moment determinacy after the respective changes of variable, contradicting $\int\phi\,d\rho=K>0$. Thus the zeros are isolated in each such interval.

Both loads are supported on $\{\phi=0\}$, have no mass below one and agree at the rim. Also $F$ vanishes at and beyond $T$. The strictly positive pairing therefore requires differing mass at a zero in $(1,T)\setminus\operatorname{supp}\beta$. Such a zero is isolated in the common allowed support and can be tested by a continuous function on a sufficiently short interval of radius fractions. Only countably many disjoint complementary intervals occur, each with at most countably many isolated zeros.


# Independent review of the contact and conditional uniqueness arguments

27 December 2026 UTC. Scope and SHA-256 digests follow.

| File | Digest |
|---|---|
| proof.md | DCB5E4E0E72DB85A178668E0575BDDD96C57BA35CFC34D2B19D6A1A172866EF9 |
| contacts.md | 44BB23D033FF0BACAE10B5CC5E663D19C345A0C94AD83AF25CA3F41F18E74E9A |
| conditional.md, initial | 7587EC290D240A6F529530E81185D170CEDDB741B7776FFEB8A5FF4FD188CDEA |
| conditional.md, revised | 684F9FDE48B2D177FF02D1CE08A8A93239DB4A1D47B771DAB1A1F6B99FF571A0 |
| check.py | DE0CA80962ED8A73A2B4914968B68DC9F5297B668986E0C465FF9FF1160EC0EB |

The two supplements pass this review. The conclusion for [PC-91043](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) remains conditional on a dual finiteness assumption. I used the compact saturation result of the main proof and the inputs it attributes to [Zhang and Cui, fixed text](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf), especially the common atom and gap at the rim, the strict derivative there and the stated lower bound for $K$. This audit concerns the deductions in the supplements.

## Interior sign

The trial masses in $D_0$ have sum $3Y^2/2$ and first moment $Y^3$. The signs of the discarded exterior integral and both trial subtractions agree with $\int D_0\,d\beta\ge K$. Zero mass of $\beta$ and $\phi(1)=0$ yield the integrated secant formula, including any central atom since the integrand vanishes at zero. In the large-radius estimate the ratio bound on the series after its quadratic term gives coefficient $(1/64)/(1-9/64)=1/55$. The bound on $\partial_2 A$ follows from $2/\pi<1$.

I reran the integer certificate with 2,048 cells, 1,025 coefficients and 80 fractional bits. Its two minimum certified lower bounds display as $0.024916686177838876$ and $0.027264454159091282$. The Horner estimate accommodates negative coefficients by ordinary absolute error bounds. Each of the three evaluations used in a curvature bound bears its own uncertainty, with multiplicity two in the middle. On the inside the dropped derivative terms are positive. On the outside their upper sum is bounded by $\int_M^\infty (2t-1)^{-2}dt$. These signs agree with the script.

I also recomputed all cells with complete elliptic integrals in python-flint 0.9.0. With $m=4x/(1+x)^2$, use the parameter convention for the complete integrals $\mathcal K,\mathcal E$. The angular distance means of orders one and three are
$$
F=\frac{2(1+x)\mathcal E}{\pi},\qquad
J=\frac{2(1+x)^3}{3\pi}\big(2(2-m)\mathcal E-(1-m)\mathcal K\big).
$$
The second identity follows by integrating the derivative of $\sin t\cos t\sqrt{1-m\sin^2 t}$ over a quadrant. The divergence theorem on the disk, using $\Delta |X-Y|^3=9|X-Y|$, gives $6B=(1-x^2)F+J$. Differentiating the first mean by the source radius gives $1-t=((1+x)\mathcal E+(1-x)\mathcal K)/\pi$. Limits at $x=1$ avoid multiplying infinity by zero. The resulting bounds exceed $0.025337$ and $0.028106$ respectively. The following reproduces the independent interval check.

```python
from flint import arb as A, acb, ctx
ctx.prec=176
a,k,h,q=map(A,['1.935','.1122','1.192733','.345718'])
Y=1/q
p=(Y-A('1.5'))/(Y-h)
def at(x):
    if x==1:
        return 4/A.pi(),32/(18*A.pi()),1-2/A.pi()
    m=4*x/(1+x)**2
    assert m<1
    K=acb(m).elliptic_k().real
    E=acb(m).elliptic_e().real
    F=2*(1+x)*E/A.pi()
    J=2*(1+x)**3*(2*(2-m)*E-(1-m)*K)/(3*A.pi())
    return F,((1-x*x)*F+J)/6,1-((1+x)*E+(1-x)*K)/A.pi()
def row(i):
    x=A(abs(i))/256
    F,_,t=at(x)
    P=27*Y**3*at(x/Y)[1]+a*F
    Q=9*Y**3*(p*at(h*x/Y)[0]+(1-p)*F)+2*a*at(x/2)[0]-a
    return P,Q,t,1+x-F
rows=[row(i) for i in range(-1,2049)]
L=[]
for i in range(2048):
    b,c,d=rows[i:i+3]
    for endpoint in (c,d):
        H=endpoint[0]-endpoint[1]
        g1=9*k+c[2]-H-(b[1]-2*c[1]+d[1])
        g2=9*k+H-d[3]-(b[0]-2*c[0]+d[0])
        assert g1>A('.025337') and g2>A('.028106')
        L.append((g1,g2))
print(min(float(s[0]) for s in L),min(float(s[1]) for s in L))
```

## Negative contacts

On a primal gap the identity for $\Delta^2 w$ has a strictly negative right side. Applying radial differentiation in the coordinate $\log r$ to $\Delta w$ multiplies that right side by $r^2$. This excludes two interior minima at value zero even if the gap ends at an atom. Thus a negative cluster forces primal contacts to accumulate there as well. Near such a radius $b$, the signed Coulomb trace $\Delta u$ is a continuous function plus a nonnegative logarithmic potential. Its weighted means between $b$ and accumulating primal zeros vanish. Lower semicontinuity first bounds the value at $b$ from above by zero. Finiteness there makes the angular logarithm at $b$ an integrable majorant for the interval means, so the value is zero. This order avoids assuming continuity at a possible accumulation of atoms.

Differentiating $J$ gives $J'/z=P_z\Delta u$ and $(J'/z)'=P_zLu$. A bound by $Cz$ from above for the last derivative suffices, since the first quotient tends to zero and $J(0)=0$. Division of $J\le Cz^4$ by $z^3$ followed by Fatou on the positive part proves (C). The negative part is separated from the observation point. For $r>b$ the ratio of the two angular kernels decreases strictly with the source radius, so comparison at radius one is strict because $u<0$ on the open disk.

The sharp restrictions in §3 retain $H^{3/2}$ regularity. At the cut the functions and gradients vanish and the gradients are Hölder with exponent above $1/2$. At other points one uses the original regularity from the compact functions with finite measures as images under $L$. The only difficult cross integral is bounded locally by a constant times
$$
\int_0^\epsilon\int_0^\epsilon \frac{x^{1+\alpha}y^{1+\alpha}}{(x+y)^4}\,dx\,dy<\infty.
$$
Consequently the exterior pairings cancel in the symmetric form and the sign of the remaining integral forces both exterior functions to vanish. On the other end of the support, the positive rim atom forces $\Delta w<0$ on both sides sufficiently near the rim. The revised conditional text explicitly uses this to exclude accumulation of positive contacts from the right as well.

## Conditional theorem

I checked the arguments for a signed difference of two limits, allowing an arbitrary central atom of the supporting measure. Under the stated finiteness assumption the sets of source radii are locally finite up to each radius below $b$. The distance and Coulomb series on an annular gap have disjoint inner and outer powers. The exterior moments can be tested on the compactified reciprocal interval since the required first or inverse moments are finite there. The isolated logarithmic poles have fixed sign on punctured neighborhoods. These observations justify the finite prefix construction and exclude silent open gaps in both trace counts.

The absolute Coulomb majorant at $b$ for the difference follows from the zero trace of $\Delta\bar w$ from the right, the separated remainder and Fatou applied to the local positive measure. The analogous assertion for the supporting measure follows from (C)'s preliminary argument. On lifting a domain with no source of its sign, the zero extension is subharmonic even along the plane beyond $b$ by continuity and zero trace. A ball of radius $d/2$ at distance $d$ from the terminal circle fits in a ball of radius $2d$ centered at the nearest circle point. The mean bound costs a factor $64$ and is uniform by rotational symmetry. A ring potential diverges uniformly on shrinking tubes about the circle. This makes the small-multiple barrier argument valid with a constant tending to zero at the outer boundary.

In the meridian strip, strict signs persist at each marked pole. Connections between two baseline points can be routed with interior in $r>0,z>0$, except that a baseline endpoint can be the origin. One may perturb a finite chain of overlapping open neighborhoods to achieve this, then erase loops. Interlacing arcs of different domains would meet by the Jordan curve theorem. For the prefix argument, the leftmost interval lacking an earlier source handles all points preceding its start. Between the start of the chosen arc and its ending source, an intervening distinct domain cannot reach a source outside that range, since the baseline and the arc enclose it. Points in the same domain use the ending source. This also explains why the prefix includes the endpoint.

For a finite alternating list in $k$ classes the cyclic transition count is at most $2k-2$ by removal of an interval class. Applied to $H_F$, the two zero moments yield at least $2A(t)+1$ marks and hence at least $A(t)+1$ domains. The common rim removes one source, giving (D). For $H_G$ the negative initial mark and a positive then negative mark on each successive interval yield $2B(t)-1$ marks. A positive central atom adds one initial mark, and an absent central atom gives no extra source. In both cases $B(t)\le A(t)$ on a complete prefix reaching the rim. With a negative central atom the general bound is $B(t)\le A(t)+1$. At a newly required negative endpoint $p$ the first and last domains differ since the first has the central source. For $B(p)>1$ replace the last negative mark by $p$ and the transition count forces $B(p)+1$ domains, giving (E). For $B(p)=1$ the new point itself belongs to $A$. Finally, beyond the last positive source every two successive negative contacts must enclose a primal contact strictly between them. The difference $B-A$ can therefore fall by at most one over the interval between the two prefixes. This contradicts (D) and (E), as claimed.
