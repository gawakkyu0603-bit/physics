# Independent audit of the global reduction for PC-091084

**Verdict.** I found no gap that changes the affirmative answer to [the quantum-walk question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438). I checked the reduction against [Zhang and Cui (ZC), §§2–7](https://github.com/DelicateNorman/quantum-walk-front-phase/blob/64738310e236064035885241de001e4d04db4173/proof.pdf), reviewed the analytic bounds and both checker sources, and reran the certificate. The finite comparison depends on the stated floating-point assumptions. The local peak computations and diameter cutoff of ZC are unnecessary.

## Why the search covers every candidate

The trial gives a positive lower bound on the scaled optimal probability. After division by $N=\max(n,|z_1|,|z_2|)$ the limiting derivative is nonzero by independence of its Fourier modes. Without a quadruple zero the amplitude is $O(N^{-1/4})=o(\epsilon)$, where $\epsilon=(6/n)^{1/5}$. A quadruple zero fixes the normalized limiting phase after translation because the derivative has degree two and its mean fixes the multiplier. The fifth derivative at the translated origin, after division by $n$, tends to four. The further small translation therefore exists. Its fourth-derivative constraint is $u_1+16u_2=0$, exactly the cosine direction in (7).

If the controls escape, $\epsilon\rho\to0$ makes the rescaled quintic limit valid. The interior and exterior amplitudes divided by $\epsilon$ are respectively $O_L(\rho^{-1/4})$ and $O_L(\rho^{-4})$, contradicting the trial. Comparing any extracted limit to each fixed trial suffices even for a supremum. The second cosine coefficient after canceling the first is $-b/(4\epsilon^2)+O(1)$, and the second magnitude is $\epsilon^{-5}(1+O(\epsilon^2))$. This verifies the factor $6^{3/5}/4$ in the conclusion.

The root criterion applies at every nonzero global maximum. On the shifted contour, integration by parts gives $H(P'v)=0$ through $\deg v=5$, enough for reduction up to degree nine. For at most two atoms the quartic perturbation coefficient has linear term $+\lambda$ because $\operatorname{Im}M(xP')=1$. For three atoms $M(q^2)$ could be purely imaginary. It cannot affect the cubic intensity term because $M(q)=0$. If the fourth root repeats an atom, $R'(d)=q'(d)^2>0$ there and the other contributions are nonnegative. Thus the four roots are real and distinct. This argument uses moments only on the upper contour.

## Bounds and implementation

On the exterior rays the left displacement is the negative conjugate of the right displacement. The connecting arcs contribute $O(R^{-4})$ by integrating $R\exp(-cR^5\theta)$, so the same positive envelope works on both sides. For the interior intervals I checked (2) and the derivative of (4) in exact rational arithmetic on 125 gap triples with coordinates from $\{0,1/8,1/3,8,94/3\}$, including coincident lower endpoints. All 375 interval identities agreed.

The long-phase estimate works because a superlevel set of the inverse speed consists of end intervals or the whole interval. Each end contributes at most the length of its intersection with its own two-radian strip, and the strips are disjoint up to endpoints. At fixed spatial displacement the speed is nondecreasing in each gap. This justifies using the lower corner on unbounded boxes. In `width` the right endpoint remains a certified upper bound even if an inconclusive comparison moves the left endpoint too far. This invariant and the cubic-term observation above would be useful explicit clarifications.

The shifted moments satisfy $\partial_b J=iJ_2/2$ and $\partial_b^2 J=-J_4/4$, giving (6) with the stated sign. The strip and omitted-sample estimates fit within the component padding. Strict concavity along the full symmetric $b$ segment excludes an asymmetric maximum without requiring four real roots along that segment.

Running `python3 -B check.py --both` under WSL with g++ 13.3.0 gave two passes. Both builds certified a trial lower bound above $3.90523136$, a minimum lower bound for $D$ above $0.00890346$, and an excluded upper bound below $3.905022<15995/4096$. Both used 5,664 curvature leaves and 41,328 amplitude exclusions. The builds share the analytic estimates and subdivision logic. This is a computer-assisted check without proof-assistant verification.

# Interval audit of the proposed solution to PC-091084

**Verdict.** I found no substantive defect in the reviewed proof or its two verification programs. The result supported by this review is the requested affirmative statement about every asymptotically optimal sequence. The proof does not require uniqueness of the canonical maximizer. The computations assume the floating-point semantics specified by the authors. This is a mathematical and computational review, without formal verification of the compiler, libraries, or proof.

## Scope and reproducibility

I compared the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438), its supplied snapshot and the supplied source of the [Zhang–Cui note](https://github.com/DelicateNorman/quantum-walk-front-phase/tree/64738310e236064035885241de001e4d04db4173) with the proposed manuscript and source. The following SHA-256 digests identify the files reviewed on 27 December 2026.

| File | SHA-256 |
|---|---|
| Problem snapshot, 91084.json | c57b36024e99c19c51c3b294814358b9605017394b6d783056759fb99868ad70 |
| Prior note, prior.tex | b60c85fe9821aa0d860f67c7105e4a21bb486a76a446d20aad21b9643b88b7e1 |
| proof.md | 16301db6639e9ebe4cc48097a58a04c1c499287f8ae4eda166c578c07bcf37a7 |
| check.cpp | 234aec32482f747e1c7f0e7586225a53b048e3b56ab1ac692bc17a3e98c65686 |
| check.py | 7cdabcbdb4b0a0e3259aecf401b47458bebb24d9d699ae0c3a6e69b9b7f5c0fb |

I ran **python3 -B check.py --both** under WSL with g++ 13.3.0, including the exact preliminary checks. Both builds passed. The tolerance in the following comparison is the exact threshold $\tau=15995/4096=3.905029296875$. All figures concern the unnormalized integral $J=2\pi F$.

| Diagnostic | Padded binary64 | Adjacent representable number |
|---|---:|---:|
| Lower endpoint of trial real part | 3.9052313640266 | 3.9052313640372 |
| Minimum lower endpoint of $D=-2I_{bb}$ | 0.0089034666672045 | 0.008903467384541 |
| Largest upper endpoint among exclusions | 3.9050219822118 | 3.9050219820988 |
| Curvature leaves | 5664 | 5664 |
| Gap leaves by reflection, inclusion, exclusion | 1505, 5160, 41328 | 1505, 5160, 41328 |

The smallest displayed margin against an exclusion crossing the threshold is about $7.31\cdot10^{-6}$. This margin is measured *after* interval enlargement and quadrature errors. The arithmetic choices share an algorithm. I also varied the proof computation and made an independent check of the trial and the full curvature box below.

## Analysis of the continuous bounds

**Reduction to distinct stationary points.** The shift to a positive imaginary height justifies the differentiated moments including degrees above four. Integration by parts gives $M(P'v)=iM(v')$ with the stated sign. The first variation supplies vanishing imaginary moments through degree three, and $M(P')=0$ supplies degree four. Hence division by $P'$ preserves the real functional through degree nine. The semidefinite form descends through its nullspace because multiplication by $x$ is symmetric. In the case of one or two atoms, $M(qx)=0$ and $\operatorname{Im}M(q^2x)=1$ fix the sign of the order-four improvement. For three atoms the repeated-root case $d=r_j$ contributes $q'(d)^2>0$. Thus the reduction covers potential maxima at root collisions. The localization and root exclusion are already in the prior note.

**Gap coordinates and orientation.** Expanding $((x+t)^2-p^2)((x-t)^2-q^2)$ verifies the sign of $b$ and all of (2). Exchanging the exterior gaps changes precisely the sign of $b$. On reversing a spatial interval the order of the three primitive coefficients reverses. I verified that the swap in **coeff** only affects the right outer interval. The middle interval has two factors varying in opposite directions, as required. With nonnegative gaps the three phase coefficients are monotone in all gaps.

**Exterior estimates.** For $d=1+2i/3$ the relevant imaginary coefficients of $d^j/j$, $j=2,3,4,5$, are $2/3,46/81,10/27,122/1215$. The angle is strictly below $\pi/5$ so a growing arc has a vanishing integral even near its real endpoint by linear growth of $\sin(5\theta)$ there. The left and right bounds use conjugate rotations. The polynomial $Q$ has no linear or constant term, so both boundary derivatives of $e^{-Q}$ at zero and infinity vanish. The integration by parts estimate follows from equality of the integrals of $(Q')^2e^{-Q}$ and $Q''e^{-Q}$. On $[\lambda,\infty)$ the factor $4/\lambda$ works, and $Q'(\lambda)\le5/\lambda$. These estimates justify $18/s$ in the trapezoid error, including coincident lower-corner gaps. The omitted tail is at most $s e^{-16}/4$. The code checks both scale inequalities, adds the correct dimensionless error before multiplying by $s$, and overweights the final endpoint. A lower bound on $Q$ is used in the *upper* exponential estimate. The inner roundings toward smaller values before reciprocation in **upper_exp_neg** have the correct direction.

**Interior estimates.** On a short interval the two-point cosine comparison uses the monotonicity of each phase difference, with $T\le3<\pi$. For the intermediate case removing half the total phase gives the factor $1/4$ in (5), even though the componentwise midpoint need not arise from a single gap triple. The code correctly encloses the total spread by subtracting the entire lower interval from the upper one. Simpson's fourth derivative bound follows from the first three differences of a unit Bernstein coefficient vector, bounded by $1,2,3$, and the dimension-four falling factorials. In the degree-four Bernstein basis, the middle polynomial attains $3/8$ and the outer two attain $27/64$. The derivative and Simpson constants are conservative. Projecting onto the direction of the complex quadrature error justifies a scalar error constant without a factor of $\sqrt2$.

**Long intervals.** The possible failure here would be a superlevel set with an isolated central component. Strict concavity of $\log|P'|$ makes its sublevel sets unions of endpoint intervals. Monotone signed phase distance preserves their order, giving exactly the required superlevel property of $1/|P'|$. Its integrability follows from the spatial change of variables even though it diverges at the endpoints. When $T\ge4$, the two length-two windows in phase do not overlap in positive measure. Each endpoint component meets its own window for at least the minimum of its length and two. When the entire interval is a superlevel set the available window measure is four and the oscillatory integral has modulus at most two. At fixed physical distance from an endpoint the four distance factors are nondecreasing as the gaps grow, including for the middle interval. This is why the lower-corner *physical* gap is multiplied by the normalized width. In **width**, an inconclusive comparison can move the lower search endpoint beyond the actual root. This causes no unsoundness because only the last *certified upper endpoint* is used and the initial endpoint one is valid. The sum of the two returned normalized widths is dyadic and exactly representable before the final product is padded.

## Coverage and arithmetic

The sentinel 8 appears only at a lower endpoint of a ray. Finite children starting below 8 have upper endpoints at most 8. The child bit mask leaves the unbounded axes unchanged. In any interior gap of length at least eight the total phase change is at least $h^5/30$ for the middle gap and $h^5/20$ for an outer gap, using the other gaps equal to zero. Consequently such a gap always admits the long-interval estimate. With any other ray present, each bounded gap retains the trivial finite bound. The code never needs to evaluate the upper corner of a ray for a short or intermediate estimate.

A strictly smaller first lower endpoint than third lower endpoint implies ordered outer gaps throughout the box because bounded axes have the same dyadic grid and width. For ties on faces, choose the same dyadic convention on both outer coordinates. For either strict order, at least one of the point and its reflection survives to an inclusion or exclusion. The check of $K$ uses both signs of $b$ through its magnitude. The curvature computation covers all three control coordinates on the nonnegative half box with including faces. The independent stress test below removes both symmetry reductions.

The trial and curvature proof uses the frequency convention in cycles per unit length. On the strip $1/8\le u\le3/8$, the polynomial envelope $u(-r^4+5r^2+1)$ has maximum at most $(3/8)(29/4)<3$. For $r\ge4$, $5/r^2+1/r^4\le81/256<1/3$, giving the stated tail exponents. The bound $200000$ on the absolute line integral allows ample slack. Fourier aliasing at mesh $1/64$ yields the factor $e^{16\pi}$ in the denominator. The omitted samples are bounded by the integral from 4 since the endpoint 4 is included. The program adds the errors after the mesh factor and before evaluating $D=\operatorname{Re}(\bar J_0J_4)-|J_2|^2$. Direct differentiation gives $I_{bb}=-D/2$.

I checked the arithmetic in the Taylor cache, its nine squarings, the residual phase approximation, the real exponential and the integral envelopes. Taylor degree 19 at an imaginary argument uses the unit modulus of the exponential along the real phase path. The residual cubic error bounds both components. Degree 13 for the scaled real exponential needs the factor two provided by the bound on $e^{1/2}$. Integer-to-binary conversions for all dyadic abscissas are exact. The scalar operations outside the interval class in the quadrature routines are either exact grid operations, explicitly outward padded quantities or index choices with a subsequent residual enclosure. The nearest-rounding padding includes slack for the final addition. For tiny arguments where multiplication by $2^{-50}$ may underflow, the absolute $2^{-95}$ term alone exceeds the needed correction. The alternate build and main build both terminated without triggering the invalid, overflow or division-by-zero tests. The usual assumptions about IEEE arithmetic, no contraction and no fast-math transformations remain material.

## Stress test without reflection pruning

I ran a temporary variant of the same C++ source under the same floating-point flags. I suppressed the early return for $g_1<g_3$, changed the control interval for $b$ to $[-3/8,3/8]$, inflated the outward pad to $2^{-43}|x|+2^{-88}$, used 10 bisections instead of 12 in **width**, and doubled the Simpson panel counts to 64 and 256. There were 80622 exclusions and 10025 inclusions, with maximum depth 11. Curvature had 13378 leaves, with minimum lower endpoint $0.0028805098499386$. The trial lower endpoint was $3.9052313624579$.

To check coverage by ray pattern, I assigned a terminal cell at depth $d$ the integer weight $2^{(18-d)f}$ with $f$ the number of finite coordinates. I checked $d\le18$ and a total of exactly $2^{18f}$ separately for each pattern. The count is the volume in finite coordinates after division by the initial volume, measured in units of the depth-18 dyadic partition. The full control box passed the same check with $f=3$. The bit for gap $j$ in the following table is $2^{j-1}$.

| Ray mask | Sum of weights | Largest excluded bound |
|---:|---:|---:|
| 0 | 18014398509481984 | 3.9050229327674 |
| 1 | 68719476736 | 3.7980985390663 |
| 2 | 68719476736 | 3.5765602688257 |
| 3 | 262144 | 2.8853567013514 |
| 4 | 68719476736 | 3.7980985390665 |
| 5 | 262144 | 3.1437337850041 |
| 6 | 262144 | 2.8853567013518 |
| 7 | 1 | 0.3907906546017 |

Volumes alone could miss defects on shared faces. The closed parent and child endpoints and the unchanged ray axes supply the additional boundary argument. This stress run reuses the five-piece analytic estimates.

## Independent enclosure of the trial and the entire curvature box

For this check I used Python-FLINT 0.9.0 at 140 bits, a different horizontal contour at $u=5/16$, mesh $1/128$ and samples from $-5$ through $5$. A shift of $1/16$ either way stays inside the established strip and gives total aliasing error at most $400000/(e^{16\pi}-1)$. The two omitted tails contribute at most $2\cdot6^4e^{-625/6}$ by the same decreasing-envelope argument. Their sum with aliasing is below $10^{-15}$ for each moment.

Use normalized controls $(A,B,C)\in[-1,1]^3$ about the center $(-55/16,0,19/16)$ of $K$ with half-widths $(5/16,3/8,5/16)$. At each quadrature point $z$ the phase perturbation is
$$
 (5/48)Az^3+(3/16)Bz^2+(5/16)Cz.
$$
Its modulus is at most $r=(5/48)|z|^3+(3/16)|z|^2+(5/16)|z|$. For the sampled sum expand its exponential through degree 18, bounding the remainder by $e^rr^{19}/19!$. Only degrees through eight enter the interval polynomial evaluator. For degrees nine through eighteen I summed absolute values of the *integrated coefficients* of the finite sampled polynomial. No continuum approximation to higher moments is assumed. The resulting error radii for $J_0,J_2,J_4$ including quadrature are bounded by $0.003,0.009,0.039$.

The following calculation independently yields $\operatorname{Re}J_{\rm trial}>3.9052315319$ and $D>1$ on all of $K$. Its full-box subdivision had 292 leaves at depth three, 1652 at four and 864 at five. The smallest lower endpoint was about 1.05665. This stronger numerical margin concerns the same sufficient concavity test. The smaller minimum in the original computation simply reflects wider interval enclosures and its stopping rule.

```python
import math
from flint import arb,acb,ctx
ctx.prec=140
h=arb(1)/128
u=arb(5)/16
trial=acb(0)
M=[acb(0) for i in range(59)]
e=[arb(0) for i in range(3)]
for j in range(-640,641):
 z=acb(j*h,u)
 f=(acb(0,1)*(z**5/5-z**3*55/48+19*z/16)).exp()*h
 trial+=(acb(0,1)*(z**5/5-z**3*217/192+313*z/256)).exp()*h
 q=abs(z)
 r=q**3*5/48+q**2*3/16+q*5/16
 for k in range(3): e[k]+=q**(2*k)*abs(f)*r.exp()*r**19/math.factorial(19)
 for k in range(59):
  M[k]+=f
  f*=z
assert trial.real-arb(1)/10**15 > arb(39052315319)/10**10
print("trial",trial,flush=True)
print("remainders",e,flush=True)
p=[{} for k in range(3)]
for d in range(19):
 for a in range(d+1):
  for b in range(d+1-a):
   c=d-a-b
   term=acb(0,1)**d*(u/3)**a*(arb(3)/16)**b*u**c/(math.factorial(a)*math.factorial(b)*math.factorial(c))
   for k in range(3):
    coef=M[2*k+3*a+2*b+c]*term
    if d<=8:p[k][(a,b,c)]=coef
    else:e[k]+=abs(coef)
print("total errors",e,flush=True)
for x,t in zip(e,[3,9,39]):assert x+arb(1)/10**15 < arb(t)/1000
def ev(P,A,B,C):
 res=acb(0)
 for a in range(8,-1,-1):
  rb=acb(0)
  for b in range(8-a,-1,-1):
   rc=acb(0)
   for c in range(8-a-b,-1,-1):
    rc=rc*C+P[a,b,c]
   rb=rb*B+rc
  res=res*A+rb
 return res
count=[0]*15
small=1000
def visit(i,j,k,d):
 global small
 X,Y,Z=(arb(arb(q)/2**d,arb(1)/2**d) for q in [i,j,k])
 js=[]
 for poly,m in zip(p,[3,9,39]):
  error=arb(0,arb(m)/1000)
  js.append(ev(poly,X,Y,Z)+acb(error,error))
 a,b,c=js
 D=(a.conjugate()*c-b.conjugate()*b).real
 if D>1:
  count[d]+=1
  small=min(small,float(D.lower()))
  return
 assert d<12
 for p1 in (-1,1):
  for p2 in (-1,1):
   for p3 in (-1,1):visit(i*2+p1,j*2+p2,k*2+p3,d+1)
visit(0,0,0,0)
print("leaves",count,sum(count),"min lower",small)
```

## Return to the lattice problem and limits of review

The normal form uses the integer periodicity of the integrand for momentum translations. An order-four zero of the limiting degree-two trigonometric derivative forces nonzero mean. After translation the nonzero limiting fifth derivative allows removal of the fourth derivative. The rescaled controls satisfy the smallness conditions needed for the escape argument, and the monotone first-derivative estimate on the complementary arcs is uniform because the second derivative has bounded trigonometric degree. In the limiting quintic a quadruple zero would force all normalized controls to vanish. The contradiction is therefore uniform along subsequences with escaping controls. On a bounded subsequence the phase-defect expansion gives the factor $6^{3/5}/4$ with the normalization specified by the question. Nonzero leading sine coefficients rule out vanishing hoppings on such subsequences for large indices. The existence of convergent extracted controls on every subsequence suffices for the asserted limit.

The global conclusion rests on the reviewed exclusion inequalities and their exhaustive evaluation, together with the earlier reduction. The independent ball calculation covers the trial and curvature only. I did not use the earlier local peak certificates, assume the prior diameter cutoff, or infer any external acceptance or priority determination from this review.

## Release response

The cubic variation in Section 1 now explains why the possible imaginary part of the quadratic moment does not change the test. Section 2.2 specifies the one-sided invariant of the width bisection. The display delimiters have been converted for publication. Review hashes refer to the earlier proof reproduced in the work record. Both code files are unchanged.
