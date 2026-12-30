# A single preservation threshold for band-limited static dephasing

**Yohtaro Soga** (Independent researcher)

## 1. Result and attribution

The answer to [PC-91070, proposal #9474](https://github.com/OpenRSI-Foundation/physics-commons/issues/9474) is **yes**. There is one threshold $\Lambda_*\in(0,1/20)$, with preservation optimal exactly for $\Lambda\ge\Lambda_*$. The unrestricted optimizer is unique for every bandwidth. The proof uses a finite computer-assisted estimate and analytic bounds for the infinite tails.

Write $e=1/\Lambda$, $x=\Lambda t$, $u=\omega/\Lambda$, $C=2/\pi$. The target is $\exp(-ex)$ for $x\ge0$ and the mandatory density on $[0,1]$ is $Ce/(u^2+e^2)$. Zhang and Cui's [research note](https://github.com/DelicateNorman/dephasing-bandwidth-transition/blob/c1338e1836a3a0caade40fca4527b2b38daa29d1/proof.tex) (ZC) proves preservation for $e\le1/250$, nonpreservation for $e\ge10^6$, and closedness. We use their cosine correction, signed peak map and residue certificate (§§3, 9–10). We replace contraction near a limiting profile by invariant boxes for whole cells. For $e\ge4$ we switch to the total density and bound the variation of all its coefficients. This yields the single transition.

For $j\ge0$ use cells $|x-j\pi|\le\pi/2$ on the positive half-line, including zero. Put $\delta=x-j\pi$, $s(x)=\sin x/x$ with continuous extension, and
$$
 K_k(x)=s(x-k\pi)+s(x+k\pi)
       =\frac{2(-1)^k x\sin x}{x^2-k^2\pi^2}\qquad(k\ge1).
$$
This is the transform of $2\cos(k\pi u)$ on $[0,1]$. For residual $r$ (possibly rescaled by a positive constant), we seek $d>0$ with $\max_j^{\rm cell}(-1)^jr=d$ in each cell, where the maximum is over $x$ in that cell. We also require $(-1)^j r>-d$ there. Then the contacts $x_j$ are strictly ordered and positive, since $r(0)=0$.

Whenever $x_j=j\pi+O(1/j)$, ZC's comparison proves uniqueness and optimality. Indeed the entire function
$$
 D(z)=(z^2-x_0^2)s(z)\prod_{j\ge1}\frac{z^2-x_j^2}{z^2-j^2\pi^2}
$$
has simple zeros at the signed contacts and $D'(x_j)$ has sign $(-1)^j$. On squares of half-side $R=(n+1/2)\pi$ the product tends uniformly to one, since the sum of the absolute deviations of its factors is $O((\log n)/n)$ by separating indices beyond $2n+2$ and summing the reciprocal distances for the rest. Thus $|D|\ge c R\exp(|\Im z|)$. For the transform difference $g$ of any equally good or better probability minus the constructed one, $g(0)=0$, $|g|\le2\exp(|\Im z|)$ and $(-1)^jg(x_j)\le0$. Integrating $g(z)/(zD(z))$ on these squares shows that the partial sums of nonpositive paired residues tend to zero. Hence all residues vanish. The maximum principle applied to $g/D$ gives $g=0$. Even moments identify the law. Existence of the constrained minimum by weak compactness, as in ZC §2, now makes equality equivalent to the unique optimizer dominating the mandatory measure.

## 2. Invariant boxes for $0<e\le4$

Put $z=e^2$ and
$$
 H_z(x)=C\int_1^\infty\frac{\cos(ux)}{u^2+z}\,du,\qquad M_z=H_z(0).
$$
On top of the mandatory measure add
$$
 e\left[d\delta_1+\left(M_z-d+2\sum_{k\ge1}(-1)^k v_k\cos(k\pi u)\right)du\right].
$$
This has the correct mass. The residual divided by $e$ is
$$
 r(x)=d\cos x+(M_z-d)s(x)+\sum_{k\ge1}(-1)^k v_k K_k(x)-H_z(x).
$$
Define $F_0=r$ and $F_j=(-1)^jr-d-v_j$ on cell $j\ge1$. Map $d$ to the maximum of $F_0$ and $v_j$ to minus the maximum of $F_j$. The following estimates show this map takes a compact convex product of intervals into itself. We use the product topology. Absolute summable majorants on the coefficients give continuity of each output, by uniform convergence on each cell. Existence follows from the fixed point theorem, or apply Brouwer to finite truncations with other coordinates fixed in the box and take a diagonal limit.

Here are the precise checks performed by the accompanying program. Write $N=12$, $J=N+1$. A parameter bin $l\le z\le h$ has intervals for $d,v_1,\ldots,v_N$ and $|v_k|\le U/k^2$ for $k>N$. Use $d_-,d_+$ for the first endpoints and $b_k$ for the largest absolute value in interval $k$. The program verifies
$$
 d_->0.15,\qquad M_h-d_+>2\sum_{k=1}^N b_k+2U/N .
$$
In particular the added density is positive. Throughout the box
$$
 |r''|\le M_z+|zH_z+Cs|\le
 \begin{cases}6&j=0,\\2&j\ge1.\end{cases}
$$
Here $H_z''=zH_z+Cs$ on $x\ge0$ with right derivatives, by subtracting the in-band integral from the exponential transform. Use $M_z\le C$, $z M_z\le\sqrt z$ and for $j\ge1$ the integration-by-parts estimate $|H_z|\le 2C/((1+z)x)$.

On cells zero through $N$ we bound the affine expressions $F_j$ on a grid including both ends. For each node the unknown tail has absolute contribution at most
$$
 U\frac{2x|\sin x|}{\pi^2}
 \left[\sum_{k=N+1}^{2N+1}\frac1{k^2(k^2-(x/\pi)^2)}
            +\frac{2}{3(2N+1)^3}\right].
$$
At each node add and subtract the second derivative bound times the square of the larger adjacent mesh length divided by eight for interpolation. The largest upper bound encloses the peak from above. Use the largest unpadded lower bound from below. The smallest padded lower bound, adding back $d+v_j$ for $j>0$, verifies the opposite sign cannot reach $-d$. The resulting intervals of the peak map must lie inside the input box. The preliminary iterations only select the boxes to test.

## 3. All cells beyond the grid

For $x>0$, a contour shift $u=1+iy$ in the complex tail gives
$$
 H_z(x)=A(x)\cos x-B(x)\sin x,\qquad
 A=C\int_0^\infty \frac{2y\exp(-xy)}{(1+z-y^2)^2+4y^2}\,dy .
$$
The other numerator for $B$ is $1+z-y^2$. The first quadrant to the right of 1 has no poles and the circular arc vanishes by quadratic decay. The denominator is at least $p=(1+l)^2$ for $l\le1$ and $p=4l$ otherwise by minimizing in $y^2$. Hence
$$
 0<A\le2C/(p x^2),\qquad |B|\le C/(\sqrt p\,x).
$$
If $j\ge J$ and $|\delta|\le1/2$, integrating only to $1/x$ gives
$$
 j^2 A\cos\delta \ge
 \frac{2C(1-2/\exp(1))\cos(1/2)}
 {(\pi+1/(2J))^2(1+h+1/((J-1/2)\pi)^2)^2}
 >\frac{0.02}{(1+h)^2}.
$$

Set $f=J-1/2$. For $X=x/\pi$ the coefficient
$$
 M_z-d+\sum_{k\ne j}\frac{2X^2 v_k}{X^2-k^2}
$$
has absolute value at most
$$
 Q=M_l-d_-+\sum_{k=1}^N\frac{2 f^2 b_k}{f^2-k^2}
   +2U\left[\frac1N+\frac{2.1(1+\log(2J))}J\right].
$$
Indeed $X^2/(k^2|X^2-k^2|)\le k^{-2}+1/|X^2-k^2|$. For $k\ne j$ we have $1/|X^2-k^2|\le2.1/|j^2-k^2|$ by the half-cell shift and $j\ge13$. The latter unscaled reciprocals sum to $H_{2j}^{\rm harm}/j-3/(4j^2)$ by partial fractions, where $H_n^{\rm harm}$ is a harmonic number.

Thus with $W=Q+C/\sqrt p$,
$$
 F_j\le -d_-(1-\cos\delta)-A\cos\delta
 +K|\delta|/j+ U\delta^2/(6J^2),\quad
 K=\frac{W}{\pi-\pi/(2J)}+\frac{U}{2\pi J^2-\pi J/2}.
$$
The diagonal correction is $v_j[s(\delta)-1+\sin\delta/(2j\pi+\delta)]$. All other frequency terms have a common factor $\sin\delta/x$. The program checks
$$
 K/J<(4d_-/\pi^2-U/(6J^2))/2,\qquad
 K^2<4(0.48d_--U/(6J^2))(U+0.02/(1+h)^2).
$$
For $|\delta|\ge1/2$ use $1-\cos\delta\ge4\delta^2/\pi^2$ to get $F_j\le0$. For smaller offsets use $1-\cos\delta\ge0.48\delta^2$ and complete the square to get $F_j\le U/j^2$. At $\delta=0$, $F_j=-A(j\pi)\ge-U/j^2$ by the check $2C/(p\pi^2)<U$. These bounds give invariance and force every maximizing offset to be $O(1/j)$. Finally $(-1)^jr\ge-W/(\pi f)-2U/J^2>-d_-$ by the program, using $d>A$ in these cells. This completes the argument on the entire half-line.

## 4. Numerical certificate details

**Correction of 30 December 2026.** The previous implementation formed the upper endpoint of the interval product from the smallest of its four corner products. The result could exclude valid values. The following certificate replaces the earlier 29-bin calculation. The theorem and the analytic bounds on the tails are unchanged.

At a Horner step let $[L,H]$ and $[a,b]$ be integer endpoint pairs for the accumulator and argument in units of $1/S$, with $S=10^{11}$. For the scaled coefficient $k$ and $\mathcal P=\{La,Lb,Ha,Hb\}$ the updated bounds are

$$
L'=k+\left\lfloor\frac{\min\mathcal P}{S}\right\rfloor,\qquad
H'=k+\left\lceil\frac{\max\mathcal P}{S}\right\rceil
   =k-\left\lfloor\frac{\min(-\mathcal P)}{S}\right\rfloor .
$$

Bilinearity gives the two extrema at corners. For example, in unscaled units the product of $[1,2]$ and $[0,1/4]$ has upper endpoint $1/2$. The previous rule returned zero.

Run `python -B check.py --bins` and `python -B check_intervals.py` with python-flint 0.9.0 and assertions enabled. For $z$ in $[0,16]$ the program uses 620-bit Arb balls and scaled integers. The grid extends from each cell centre to both ends. The interpolation allowance uses the larger adjacent mesh length. Each of the 31 accepted bins passes the box, opposite-peak and tail tests. The last two columns round down the separate minima over each row. The integer `surplus` includes the tail deduction and rounding allowance.

| Range of $z$ | Bins | Lower bound on $d_-$ | Lower bound on surplus divided by $S$ |
|---|---:|---:|---:|
| 0 to 0.35 | 5 | 0.40766 | 0.01606 |
| 0.35 to 1.75 | 6 | 0.33374 | 0.01441 |
| 1.75 to 4.4 | 4 | 0.27531 | 0.00275 |
| 4.4 to 10.1 | 8 | 0.21993 | 0.00760 |
| 10.1 to 16 | 8 | 0.18972 | 0.00464 |

The first row has internal cuts at 0.04375, 0.0875, 0.175 and 0.2625. The second row has cuts at 0.525, 0.7, 0.875, 1.05 and 1.4. The last three rows use equal subdivisions. See [all scaled endpoints and margins](check-bins.txt). The separate endpoint tests compare 2,352 Horner steps with exact rational arithmetic. All 64 narrow-band intervals in Section 5 also pass.

For reproducibility, here is the evaluation of the tail. At a reference $z_0$ in $0,1,3,7,15$ use the right data $H(0)=C\arctan(\sqrt{z_0})/\sqrt{z_0}$ by continuity, $H'(0)=-1$. At a positive center $X=j\pi$ and $z_0=0$ use $H'=C(\operatorname{Si}(X)-\pi/2)$, $H=C\cos X+XH'$. At $z_0>0$, put $a=\sqrt{z_0}$ and
$$
 U=\exp(-aX)E_1(-aX-iX),\qquad V=\exp(aX)E_1(aX-iX).
$$
Then $H=\Im(U-V)/(\pi a)$ and $H'=-\Im(U+V)/\pi$. Indeed these are partial fractions, integrating $\exp(ixu)/(u\mp ia)$ first with a small positive damping. The principal exponential integral is continued from positive damping to the indicated points without crossing its cut, and the undamped limits follow by integration by parts. The cell data follow by degree 61 Taylor expansion of $H$ using its differential equation and polynomial division for $s$. Differentiating this polynomial gives the derivative grid. Since $|s^{(m)}|\le1$ by its cosine representation and $|H|\le1$, the same equation gives $|H^{(62)}|\le2\cdot 4^{62}$. With radius $\pi/2$ the value and derivative errors are below $10^{-34}$ and $10^{-33}$, respectively.

For $b=1+z_0$, the coefficients in powers of $(z_0-z)/b$ are
$$
 f_r=C b^{r-1}\int_1^\infty\frac{\cos(ux)}{(u^2+z_0)^r}\,du
 \quad (r\ge1,\ \text{power } r-1).
$$
Start with $f_1=H_{z_0}$ and its derivative. Integration by parts yields
$$
 2r f'_{r+1}=-bx f_r-C\sin x,\qquad
 2rz_0 f_{r+1}=b[(2r-1)f_r-x f'_r]-C\cos x .
$$
For $z_0=0$ use $(2r+1)f_{r+1}=C\cos x+x f'_{r+1}$ instead. All coefficients have magnitude below one. The normalized argument has modulus at most $0.4$, so the omitted tail after degree 22 costs less than 150 units of $1/S$.

The function near returns an integer within two units of its scaled argument, tested by Arb. The Horner interval uses outward integer divisions. Coefficient errors cost at most $2/(1-0.4)$ further units. The constant term $M_z(-1)^js(x)$ uses monotonicity of $M_z$ with both factors rounded within two units. Thus the 240-unit allowance more than covers all these errors. For linear terms, $d+\sum b_k<1$ by the surplus check, so 25 more units cover rounding of their coefficients and final conversion to integers. Only the last box, where all these inequalities are checked, is used in the proof.

## 5. Total-density construction for $e\ge4$

Here change notation. Use an atom $1-M$ at one and a **total** density
$$
 p(u)=M+2\sum_{k\ge1}(-1)^k v_k\cos(k\pi u).
$$
Let $r$ be the unscaled residual, $d=1-M$, and put
$$
 D_0(x)=1+s(x)-\cos x,\qquad
 A=A(e)=\min_{0\le x\le\pi/2}\frac{1-\cos x+\exp(-ex)}{D_0(x)} .
$$
We have $1\le D_0\le1+2/\pi<1.64$ by integrating $\cos(ux)-\cos x$ on $0\le u\le1$. Also
$$
 2.2/e^2\le A\le0.24,\qquad A\le0.036\quad(e\ge20).
$$
For the upper bounds evaluate at $0.55$ for $e=4$ and $0.226$ for $e=20$. For the lower set $y=ex$ and use $e^2(1-\cos x)\ge0.4 y^2$ and
$$
 0.4 y^2+16\exp(-y)
 \ge 0.4(4.4 y-2.2^2)+1.76(1-\log(0.11)-y)>2.2\cdot1.64.
$$

Use the box
$$
 0.97A\le M\le1.03A,\qquad
 -B/k^2\le v_k\le0.001 A^2/k^2,\qquad B=A^2/8 .
$$
The density is positive since $2\sum |v_k|<3.3B$. Map $M$ to the minimum defining $A$ with the numerator reduced by $\sum (-1)^k v_k K_k(x)$. This enforces the positive peak condition at a fixed point. The perturbation in that numerator is bounded by
$$
 B\sum_{k\ge1}\frac{2x^2}{\pi^2(k^2-1/4)}\frac1{k^2}
 \le0.30 B x^2\le0.75 B(1-\cos x).
$$
Thus the output differs from $A$ by at most $0.75 BA$, inside the box. Also $r\ge -d$ strictly in the first cell since its transform is at least $d\cos x$ and, more explicitly, on $[0,1/2]$ use $d\cos(1/2)-1>-d$, and beyond use $-\exp(-2)>-d$.

For $j\ge1$ keep the update $v_j\leftarrow-\max F_j$, now with
$$
 F_j=-d(1-\cos\delta)+Q\frac{\sin\delta}{x}
 +v_j\left[s(\delta)-1+\frac{\sin\delta}{2j\pi+\delta}\right]
 -(-1)^j\exp(-ex),
$$
$$
 Q=M+\sum_{k\ne j}\frac{2X^2 v_k}{X^2-k^2},\qquad X=x/\pi .
$$
The value at $\delta=0$ gives the output upper bound, since
$$
 j^2\exp(-e j\pi)\le0.001 A^2,\qquad
 j^2\exp(-e(j-1/2)\pi)\le0.10 A^2.
$$
Both follow from the lower estimate on $A$, maximizing $j^2 e^4$ times the corresponding exponential at $j=1,e=4$.

In these cells
$$
 \sum_{k\ne j}\frac{2X^2}{k^2|X^2-k^2|}<12.
$$
Indeed $1/|X^2-k^2|\le2.4/|j^2-k^2|$ since $j+k\ge3$, and the harmonic sum in §3 is at most $1.5$. Thus $Q>0$. For $\delta\ge0$ the portion $k>j$ in this absolute sum is at most $4\sum_{k>j}1/(k^2-j^2)=2H_{2j}^{\rm harm}/j\le3$. Hence
$$
 Q\le 1.03 A+3B+12(0.001 A^2)\le1.124 A\quad(\delta\ge0).
$$
Using $d\ge1-1.03A$ gives, on the positive and negative offsets respectively,
$$
 F_j\le -0.30\delta^2+c A|\delta|/j+b A^2/j^2,\quad
 (c,b)=(0.366,0.001),\ (0.007,0.10).
$$
Here the diagonal correction costs at most $B(\delta^2/6+|\delta|/(1.5j\pi))/j^2$. Completing the square gives $F_j<B/j^2$. In addition $(-1)^jr\ge-M-3.3B-\exp(-2\pi)>-d$ by positivity of the transform's edge term in the signed cell. These estimates prove invariance, and comparison to $F_j(j\pi)$ gives $|\delta|=O(A/j)$ at each peak. As in §2 the fixed point exists. Section 1 proves optimality and uniqueness.

For $4\le e\le20$ we have
$$
 p(u)\ge A(1-0.75 B)-3.3 B\ge A(1-0.51 A)>C/e.
$$
The last inequality is the check narrow. In each of 64 intervals $[n/4,(n+1)/4]$ lower bound $A$ by using the right endpoint for $e$. On a grid of step $1/200$ through $1.6$ use the left endpoint in $1-\cos x$, the right in $\exp(-ex)$ and the upper denominator $1+x^2/3$ at the right endpoint, from Taylor bounds on sine and cosine. Apply monotonicity of $a(1-0.51 a)$ on this range. Thus preservation holds through $e=20$.

## 6. The transition

For $e\ge20$ regard $M,v$ as functions of $t=\log e$. They are uniquely determined, by uniqueness of the optimum, the edge mass and the cosine coefficients. We prove that $e\,p(u)$ strictly decreases for every $u$ in this regime. This is where bounding only the approximation error would be insufficient.

First, every maximizing offset on a positive-index cell satisfies $|\delta|\le A/j$. Indeed $A\le0.036$ now allows the quadratic coefficient $0.30$ in §5 to be replaced by $0.389$ using $4d/\pi^2-B/6>0.389$. At $j|\delta|/A\ge1$ both resulting bounds lie strictly below $-0.001 A^2/j^2$.

Write $\|\Delta v\|=\sup_j j^2|\Delta v_j|$. For two parameters in this range, put $A_0$ equal to the larger of their $A$ values. Comparing the maxima at either maximizing point yields
$$
 \|\Delta v\|\le0.35 A_0|\Delta M|
              +4.2 A_0\|\Delta v\|+10^{-9} A_0^2 |\Delta t|.
$$
Indeed the $M$ response is $1-\cos\delta+\sin\delta/x$ and the off-diagonal sum is bounded by $12|\delta|/x$ per unit norm. Add the diagonal bound in §5. Use $x\ge j(\pi-0.036)$. For the last term, $j^2 ex\exp(-ex)<10^{-9} A^2$ follows already from $x\ge 3j$ and $A\ge2.2/e^2$, since the polynomial times exponential is decreasing beyond the left endpoints. The minimum defining $M$ gives
$$
 |\Delta M|\le|\Delta t|+0.75\|\Delta v\|.
$$
This follows from $ex\exp(-ex)\le1$ and the first-cell sum of §5. Together these imply Lipschitz continuity. Hence almost everywhere $M$ and every $v_j$ have derivatives, with
$$
 L=\sup_j j^2|v'_j|\le0.42 A|M'|+2\cdot10^{-9}A^2.
$$
Here take each coordinate limit in the first inequality after moving the norm term to the left. The function $A$ is continuous as a compact minimum.

At any first-cell contact put $y=ex$. It is interior since $r(0)=0$ and $r(\pi/2)\le M<d$. We have $x<0.4$, since $(1-0.75B)(1-\cos x)\le1.64M$. At the maximum,
$$
 e\exp(-y)=d\sin x+\int_0^1 u p(u)\sin(ux)\,du\in[d\sin x,x].
$$
Thus $y\exp y\ge e^2\ge400$ and $y>4$. Consequently
$$
 M D_0(x)\le(1/2+1/4+0.30 B)x^2,\qquad
 y\exp(-y)\ge d x\sin x>1.23 M D_0(x).
$$
For the second inequality use $\sin x/x\ge1-x^2/6$ and $d\ge1-1.03(0.036)$.

At the common differentiability points, differentiate the minimum formula for $M$ holding any such minimizing $x$ fixed: the difference from this candidate touches zero there. Absolute summability of the coordinate Lipschitz bounds permits termwise differentiation. Hence
$$
 M'\le-1.23M+0.30 x^2 L .
$$
Inserting the bound on $L$ first gives $M'<0$, then $|M'|>1.22M$ using $M\ge0.97A$. It follows uniformly in $u$ that
$$
 p(u)+\partial_t p(u)
 \le M+3.3 B-|M'|+3.3L<0 .
$$
This proves the claimed strict decrease by absolute continuity.

Finally $e p(u)$ tends uniformly to zero, by the trial $x=2\log(e)/e$ in $A$ and the coefficient bounds. Meanwhile $C/(1+u^2/e^2)$ is nondecreasing in $e$ and tends uniformly to $C$. The minimum over $u\in[0,1]$ of their difference is continuous and strictly decreasing on $[20,\infty)$, positive at 20 and eventually negative. Its unique zero $e_*$ determines $\Lambda_*=1/e_*$. Since the density is continuous, its pointwise comparison is exactly the required domination, and §1 completes the proof.

OpenAI Codex assisted with research, proof development, the interval program and writing. The calculations certify explicit inequalities. The passage from the estimates to the continuum conclusion is mathematical.
