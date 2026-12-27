# Beyond the leading ice-line resolution law

## 1. Result and relation to earlier work

Consider [PC-91145, issue 10150](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150) with all modes through $2N$. Here $M(d)$ is the last index permitting two admissible equilibria at a common threshold. [Zhang and Cui](https://github.com/DelicateNorman/ice-line-resolution/blob/03ec2a445d3d047b6beb6c45f1358c667563a808/proof.md), abbreviated ZC, derived the leading law on compact latitude intervals and the global lower bound. [Abylkairov's earlier submission 10638](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638), abbreviated A, supplies the global polar estimates and states the full leading law. Its [README](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/README.md) leaves the next term open.

We determine the correction at every inverse-logarithmic order and the sharp size of the remaining error. Write $L=\log(1/d)$. Define $y>1/2$ and $\mathcal B$ by
$$
 e^{-2y}=\tfrac32d^2(y-\tfrac12),\qquad
 \mathcal B=\frac1{3\pi d^3y^2}.                                      \tag{1}
$$
The root exists and is unique by monotonicity.

**Theorem.** The set of all subsequential limits as $d\downarrow0$ of
$$
 \boxed{\ \frac{1-M(d)/\mathcal B}{(dL)^{2/3}}\ }
$$
is the closed interval $[0,(3/\sqrt2)^{2/3}]$, and the displayed quantity stays bounded. In particular
$$
 \begin{aligned}
 M(d)&=\mathcal B\big(1+O((dL)^{2/3})\big),\\
 3\pi d^3L^2 M(d)&=1+\frac{\log L+\log(3/2)}L
                          +O\big((\log L)^2/L^2\big).
 \end{aligned}                                                        \tag{2}
$$
Indeed $y=L-\tfrac12\log((3/2)(y-1/2))$, so the second line follows from the first. Iteration starting at $L$ decreases the error in $y$ by a factor $O(1/L)$ at each step. The implicit expression in (1) thus gives any prescribed inverse-logarithmic accuracy.

A §10 already points out the relative order $\log L/L$ of the curvature correction and the importance of integer phases. The small-$d$ illustration in [A's verification script](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/verify.py) uses $e^{-2z}=(3/2)d^2z$ with balance $1/(3\pi d^3 z(z+1/2))$. That model would give an extra $-1/(2L)$ on the second line of (2), since $z-y=O(1/L)$. A makes no claim at this precision. Section 3 identifies the constant curvature cancellation needed to resolve that order.

The mechanism behind the last scale is a quartic profile with a tilt. Close to the last possible index the two maxima merge on a much smaller scale than one oscillation. The excess curvature needed to resolve the two peaks depends on how nearly an integer index can place a particular phase at the continuum maximum. The proof needs a first-derivative error smaller than one phase step.

## 2. Global input and location of the critical points

Use angular latitude $u$ with equal margins $a=b=\sin u$, and denote the stationary edge temperatures by $F_N(u)$ and $F(u)$ for the truncated and continuum problems. Thus $F_N$ is ZC's notation and corresponds to $F_n$ with $n=2N$ in [A's proof](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/proof.md). Put $H=d^{-3}L^{-2}$, and in all estimates take $N\ge\kappa H$ with any fixed $\kappa>0$. We will use $\kappa<1/(3\pi)$.

We record precisely the prior results needed for the reduction.

* By A, Propositions 10 and 11, every linearly stable interior equilibrium has equal margins with colatitude $\alpha=\pi/2-u>\alpha_0=.9(d/12)^{1/3}$. By the stability test of ZC §6 it requires $F_N'(u)<0$. The part $\alpha_0\le\alpha\le\pi/8$ has $F_N''(u)>0$ by A, Lemmas 4(b), 5 and 8, as used in the first part of Proposition 12. These steps use only $\kappa>0$. The restriction on $\kappa$ in the statement of Proposition 12 enters later, at the equatorial maximum.
* For uniformity in arbitrarily large $N$, in Case A of A's Proposition 11 one should bound both the exponential interaction and the first derivative tails by $C\eta_0$ with $\eta_0=(d^2(2\kappa H)^2\alpha_0)^{-1}$. The comparison $e^{-1/(2d)}\le (d^2 n^2\alpha_0)^{-1}$ there can fail as $n$ grows without bound. Replacing the latter majorant by $\eta_0$ gives $\Delta=O(\eta_0)$ for the colatitude difference, with the same $\eta_0=O(d^{11/3}L^4)$ used in that proof. In particular $\Delta^2d^{-7/3}=O(d^5L^8)$, so (9) and the contradiction there are unchanged.
* On $0<u\le3\pi/8$, ZC §§10–11,14,17 give a unique continuum maximum $u_*=u_*(d)\sim dL$, with $F'(u_*)=0$. All zeros of $F_N'$ in this region have $|u-u_*|\le C d^3L^4=o(d)$. The derivative is positive on the left of that window and negative on the right. These particular conclusions precede the curvature test in ZC §17. In the window $F''\sim-3L/2$ and $|F_N'-F'|\le C/(d^2N^2u)$, by ZC (14),(18). Hence at every such zero
$$
 |z|\le C,\qquad z=4N(u-u_*),                                        \tag{3}
$$
since $1/(d^2N u_* L)=O(H/N)$.
* At any root of $F_N(u)=h$ with $|z|$ bounded and $F_N'(u)<0$, the remaining stability and strict profile tests follow from ZC §§19–20. In detail the cross derivative is asymptotic to $3dL/8$ before truncation, with error $O(d^{-2}N^{-2}/u)=o(dL)$. Its positivity gives strict stability in the other symmetry sector. At fixed margins the continuum profile is nonincreasing in the northern hemisphere with angular slope asymptotic to $-1/(4d)$ at the edge. On a fixed small multiple of $d$ about the edge the slope is below $-1/(8d)$. The truncated derivative error there is $O(d^{-2}/N)=o(1/d)$ and the uniform value error on the full sphere is $O(d^{-2}N^{-3/2})=o(1)$. Therefore the signs persist. This uses only strict negativity of the edge slope, with no lower bound on its magnitude.

Consequently if two admissible states occur at one threshold, there must be a zero of $F_N'$ satisfying (3) and $F_N''\ge0$. Indeed the two states have distinct latitudes and negative slopes, so a minimum occurs strictly between them. Past $3\pi/8$ the derivative is increasing and cannot have a zero followed by a negative slope at the second state. Conversely two negative-slope crossings at a single height with bounded $z$ suffice.


## 3. Center and curvature to the needed accuracy

In angular variables put
$$
 s(u)=1-\tfrac12\sin^2u,\qquad U=\tfrac56+\frac{s-5/6}{1+6d^2}.
$$
Write $R$ and $B$ for ZC's regular homogeneous solutions evaluated at $\sin u$, with $B(u)=R(-u)$. Primes in this section are angular derivatives. From the Wronskian and ZC (10)–(12),
$$
 \begin{aligned}
 F(u)&=A(u)-e^{-2u/d}C_0(u),\qquad C_0=s/4+O_{C^3}(d),\\
 A&=U-\frac12\frac{U'-(R'/R)U}{B'/B-R'/R}.
 \end{aligned}
$$
By ZC (11) the logarithmic derivatives of $R,B$ are respectively $-1/d+\tfrac12\tan u+O_{C^2}(d)$ and $1/d+\tfrac12\tan u+O_{C^2}(d)$. In particular
$$
 A=\tfrac34 s-\tfrac d4(s'-\tfrac12s\tan u)+O_{C^2}(d^2).
$$
For $u\sim dL$ this yields
$$
 A'=-\tfrac34 u+\tfrac38 d+O(d^2),\quad
 A''=-\tfrac34+O(d),\quad
 C_0=\tfrac14+O(d),\quad C_0'=O(dL),\quad C_0''=O(1).
$$

Put $\epsilon=u_*$, $x=\epsilon/d$ and $\mathcal K=-F''(\epsilon)$. Evaluating at $\epsilon$ gives
$$
 e^{-2x}=\frac{-A'}{2C_0/d-C_0'}=\tfrac32d^2(x-\tfrac12)(1+O(d)).
$$
Hence $x=y+O(d)$ by taking logs in (1), since the derivative of $2x+\log(x-1/2)$ is at least two. Also
$$
 \mathcal K=-A''+(-A')\frac{4C_0/d^2-4C_0'/d+C_0''}{2C_0/d-C_0'}
           =\tfrac32 x+O(d).                                         \tag{4}
$$
Indeed the quotient is $2/d+O(dL)$, and the constant $3/4$ cancels the contribution from $3d/8$ in $A'$. It follows that
$$
 \frac{s(\epsilon)}{\pi d^2\mathcal K\sin(2\epsilon)}
    =\mathcal B(1+O(d/L+\epsilon^2))
    =\mathcal B(1+o(\epsilon)).                                      \tag{5}
$$
In the range of bounded $z$ in (3), $F'''=O(L/d)$ by the same continuum formula and ZC's $C^3$ amplitude bounds. Throughout the proof the phase will use the exact $\epsilon$, even when (5) suffices for the amplitude.

## 4. Phase accuracy for the truncated derivative

Use the variables
$$
 \theta=(4N+3)\epsilon\pmod{2\pi},\quad -\pi\le\theta\le\pi,\qquad
 q=\frac{\mathcal B}{N},\qquad
 D_N(z)=\frac{4N}{\mathcal K}F_N'\!\left(\epsilon+\frac z{4N}\right).
$$
Uniformly for bounded $z$ and $N\ge\kappa H$ we claim
$$
 \begin{aligned}
 D_N(z)&=-z+q\sin(\theta+z)+o(\epsilon),\\
 D_N'(z)&=-1+q\cos(\theta+z)+O(\epsilon).
 \end{aligned}                                                       \tag{6}
$$
Here $q=O(1)$. The continuum errors in the two lines are $O(1/(Nd))=o(\epsilon)$ by (4) and the bound on $F'''$. The second line follows directly from ZC (20) with $r=2$ and (5). Replacing the phase $(4N+3)u$ by $\theta+z$ costs $O(1/N)$ modulo $2\pi$, and freezing the amplitude at $\epsilon$ costs a relative $O(1/(N\epsilon))=o(\epsilon)$.

For the first line the $O(u)$ error in ZC (20) needs refinement. Use $j=2k$, $m=2k+1/2$, $\lambda=m^2-1/4$, $P=P_{2k}(\sin u)$ and $Q=\int_0^{\sin u} S(t)P_{2k}(t)\,dt$. Primes below are angular. For $k>N$ we have by ZC (15)
$$
 Q=\frac{\cos u}{\lambda-6}\big[-(s-5/\lambda)P'+s'P\big],
 \qquad Q'=s\cos u\,P .
$$
Let $v=\sqrt{\cos u}\,P$ and $b=(-1)^k\sqrt{2/(\pi m)}$. Then
$$
 v''+(m^2+\tfrac14\sec^2 u)v=0,\qquad
 v(0)=b(1+O(m^{-2})),\qquad v'(0)=0 .
$$
The initial error uses the $-1/(8k)$ correction in $\binom{2k}k4^{-k}$ relative to $1/\sqrt{\pi k}$, already contained in $b$. On the short interval from zero to $u\sim dL$, variation of constants as in ZC §13 gives
$$
 (v,v'/m)=b\big[(\cos(mu),-\sin(mu))+O(u/m+m^{-2})\big].
$$
Indeed the integral correction to either component is bounded by $C(u/m)\sup|v|$. Using $s'=O(u)$ and $\tan u=O(u)$ now gives
$$
 (PQ)'=\frac{2s}{\pi m}\cos(2mu)+O(u/m^2+m^{-3}).
$$
The two leading parts here are $s\cos u$ times $P^2-(P'/m)^2$.

Multiply by $m/(1+d^2\lambda)$ and sum as in ZC (16). Replacing that weight by $1/(d^2m)$ costs $O(d^{-4}m^{-3})$ per weight. Absolute summation of all product errors gives
$$
 F'-F_N'=\frac{s}{2\pi d^2}
       \sum_{k>N}\frac{\cos((4k+1)u)}{(k+1/4)^2}
        +O(d^{-2}u N^{-2}+d^{-4}N^{-3}).
$$
The series on the right equals
$$
 -\frac{\sin((4N+3)u)}{2N^2\sin(2u)}+O(N^{-3}u^{-2}).
$$
To see this, isolate the geometric first term
$N^{-2}e^{i(4N+5)u}/(1-e^{4iu})$ and take its real part. The remaining first differences are monotone in modulus with first magnitude $O(N^{-3})$, so one more geometric sum bound proves the estimate, including the replacement of $(N+5/4)^{-2}$ by $N^{-2}$. Relative to the prefactor $s/(4\pi d^2N^2\sin(2u))$, the aggregate error is
$$
 O\left(u^2+\frac{u}{d^2 N}+\frac1{Nu}\right)=o(\epsilon).
$$
Together with (5) this proves the first line of (6).


## 5. A local criterion at the merging peaks

Say that $N$ succeeds if some threshold gives two admissible states. At a successful index in our range, §2 provides a bounded $z$ with $D_N(z)=0$, $D_N'(z)\ge0$. Hence by (6)
$$
 q\ge1-O(\epsilon).                                                  \tag{7}
$$
Introduce
$$
 A_N=\frac{q-1}{\epsilon^{2/3}},\qquad T_N=\frac{\theta}{\epsilon}.
$$
Along successful sequences with $A_N$ bounded, the two quantities $T_N$ and $w=z/\epsilon^{1/3}$ must also be bounded. In fact $1-\cos(\theta+z)=O(\epsilon^{2/3})$ by (6). Thus $z=O(\epsilon^{1/3})$ by the sine equation, and then $\theta=O(\epsilon^{1/3})$ since we used a principal phase. Expanding the sine through its linear term in the same equation gives $\theta=O(\epsilon)$.

Whenever $A_N\to a$ and $T_N\to t$ are finite, define
$$
 V_N(w)=\frac{(4N)^2}{\mathcal K\epsilon^{4/3}}
       \left[F_N\left(\epsilon+\frac{\epsilon^{1/3}w}{4N}\right)
                           - F_N(\epsilon)\right].
$$
Then in $C^2$ on compact $w$ intervals,
$$
 V_N(w)\longrightarrow V(w)=tw+\tfrac a2w^2-\tfrac1{24}w^4.        \tag{8}
$$
Indeed the derivatives are $D_N(\epsilon^{1/3}w)/\epsilon$ and $D_N'(\epsilon^{1/3}w)/\epsilon^{2/3}$, so (6) and Taylor expansion suffice. The constants of integration vanish.

For a successful sequence a subsequential limit of the bounded critical points satisfies $V'=0$, $V''\ge0$. This means $a\ge0$ and $t=-aw+w^3/6$ for $|w|\le\sqrt{2a}$. Consequently
$$
 a\ge0,\qquad |t|\le c\,a^{3/2},\qquad c=\frac{2\sqrt2}3 .          \tag{9}
$$
Conversely, when $a>0$ and the inequality is strict, the sequence succeeds eventually. Indeed $V'$ then has three simple real zeros giving two maxima separated by a minimum. A level strictly between that minimum and the smaller maximum gives two simple descending crossings, since $V$ tends to $-\infty$ on the right. These persist at a common rescaled level by (8), and §2 checks the full admissibility conditions.

## 6. Uniform bound over all phases

Put $K=(2/c)^{2/3}=(3/\sqrt2)^{2/3}$. Fix $a>K$ and aim at the real target
$$
 N^\circ=\mathcal B/(1+a\epsilon^{2/3}).
$$
Changing this by $O(1/\epsilon)$ yields an integer $N$ with $|\theta|\le2\epsilon$. One can first move to a multiple of $2\pi$ in phase, then round to the nearest integer. Since $1/(\mathcal B\epsilon)=O(d^2 L)=o(\epsilon^{2/3})$, this has $A_N\to a$. Every limit of $T_N$ satisfies the strict condition in §5. By compactness the index succeeds for all sufficiently small $d$.

Together with (7) this proves $0<M(d)<\infty$ for all sufficiently small $d$ and
$$
 0\le\liminf_{d\downarrow0}\ell(d)\le\limsup_{d\downarrow0}\ell(d)\le K,
 \qquad \ell(d)=\frac{1-M(d)/\mathcal B}{\epsilon^{2/3}}.             \tag{10}
$$
Indeed the successful constructed indices exceed $\kappa H$, and all successful indices above that cutoff satisfy (7). In particular $M/\mathcal B\to1$ and $A_M=\ell(d)+o(1)$.

## 7. Realizing every value in (10)

The exact period in the real index variable is
$$
 r=\frac{\pi}{2\epsilon},\qquad
 \mathcal B\sim C r^3\log r,\qquad C=\frac{8}{3\pi^4}.
$$
The equivalence follows from $\epsilon\sim dL$, $y\sim L$ and $\log r\sim L$. The function $r(d)$ tends continuously to infinity as $d\downarrow0$. Continuity follows from the simple continuum critical point and smooth dependence on $d>0$ locally, for instance by ZC's hypergeometric representation in §8.

Fix $s_0\in[0,K]$. Let $D=c\,s_0^{3/2}\in[0,2]$, $\beta=3/4-D/4$. For each sufficiently large integer $p$ select $d=d_p$ by the intermediate value theorem so that
$$
                   r=p+\frac{\beta}{C p^2\log p}.                    \tag{11}
$$
We may work on a fixed sufficiently small interval $0<d\le d_0$, so $d_p\to0$. For every sequence $N/\mathcal B\to1$, let $j$ be a nearest integer to $(N+3/4)/r$. Then $j\sim C p^2\log p$ and $j(r-p)\to\beta$. Consequently
$$
 T_N=4(N+3/4-jr)=4(N-jp)+D+o(1).
$$
Since $N-jp$ is integral and $0\le D\le2$, we have $\liminf|T_N|\ge D$. Applying this at $M$, the necessary bound (9) gives $\liminf\ell(d_p)\ge s_0$.

For the reverse bound take any $a>s_0$ and the target of §6. Choose $j$ nearest to $N^\circ/p$ and set $N=jp$. The error $O(p)$ in the index still gives $A_N\to a$. Here $N+3/4-jr\to D/4$, so $T_N\to D$ and the strict condition holds. Thus $\limsup\ell(d_p)\le a$. Sending $a$ down to $s_0$ shows $\ell(d_p)\to s_0$.

This proves the full interval of limit values. Replacing $\epsilon$ by $dL$ in (10) and in the normalization of the cluster set makes no difference, because their ratio tends to one.
