# Twelve frequencies identify every mixture of at most five blackbodies

**Answer to [PC-91024](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148).** Yes. In fact, every nonzero real linear combination of ten distinct Planck factors $(e^{\beta x}-1)^{-1}$ has at most eleven positive zeros, counting multiplicity. This is sharp by the integer example in §2 of [Zhang and Cui's proposal](https://github.com/DelicateNorman/eleven-blackbody-crossings/blob/a2332effd9056710b03bd24d720746c904ad4ef2/proof.tex), abbreviated ZC.

ZC §§3–8 establish the order-nine sign theorem, the two zeros of the fully confluent determinant at order ten, and the result for sufficiently close temperatures. The issue is to pass from close to arbitrary temperatures. We give a deformation argument. A second local determinant, with last row selected from derivatives of orders nine through eleven, fixes the direction of the curvature at any multiple zero. Interpolation in the shift variable fixes the direction in which that zero moves under dilation. Together the two signs rule out creation of further zeros.

## 1. Two local tests

Use $t=\log x$, $v=\log\beta$ and
$$
 f(s)=\frac1{\exp(e^s)-1},\qquad f_i=f^{(i)},\qquad
 \epsilon_n=(-1)^{n(n-1)/2}.
$$
All functions considered on the real axis are real analytic. Write
$$
 [g_1,\ldots,g_n](s)=\det[g_i^{(j-1)}(s)]_{1\le i,j\le n},
 \qquad H_n=\epsilon_n[f_0,\ldots,f_{n-1}].
$$
We need the following facts on the whole real line.

1. $H_1,\ldots,H_9$ are positive. The function $H_{10}$ is positive outside a compact interval and has at most two real zeros counted with multiplicity.
2. With $g=f_{11}+26f_{10}+840 f_9$,
$$
 K=\epsilon_{10}[f_0,\ldots,f_8,g]>0. \tag{1}
$$

The first fact is part of ZC's local theorem. Section 4 below gives an integer certificate for both facts, including the new inequality (1).

We recall the zero count from ZC §3. If the first $n-1$ initial Wronskians of a list of $n$ analytic functions never vanish on an interval and the last has at most $r$ zeros with multiplicity, then any nontrivial combination has at most $n-1+r$ zeros there. Indeed, divide by the first function and differentiate. The resulting list with the zero first entry dropped has initial Wronskians of size $j$ equal to the original ones of size $j+1$ divided by the first function to power $j+1$. This follows from the product rule and expansion along the constant function. Apply Rolle's theorem with multiplicities and induct, treating a multiple of the first function directly. In the case $r=0$, the determinant of values of the functions in rows at $n$ strictly increasing arguments in columns is nonzero and has the sign of the last Wronskian. This follows by connectedness and confluence, dividing by the positive Vandermonde before taking the limit.

In particular, for any ordered real $s_1<\cdots<s_{10}$, the matrix with rows $f_0,\ldots,f_8$ evaluated at these arguments has every maximal minor positive since $\epsilon_9=1$. Also
$$
 -\det [f_0,\ldots,f_8,g]_{\rm values}>0 \tag{2}
$$
where the rows are in the displayed order and the columns correspond to the $s_j$. This is exactly the $r=0$ case with (1), since $\epsilon_{10}=-1$.

## 2. Multiple zeros under dilation

Fix any $v_1<\cdots<v_{10}$ and let
$$
 s_j=t+\lambda v_j,\quad
 R_i=(f_i(s_1),\ldots,f_i(s_{10})),\quad
 W(t,\lambda)=-\det(R_0,\ldots,R_9),\qquad \lambda>0 ,
$$
with the $R_i$ as rows. We claim that at every point where $W=W_t=0$,
$$
                   W_{tt}>0,\qquad W_\lambda>0. \tag{3}
$$

**Curvature.** Differentiating in $t$ advances only the last row, since the other terms have a repeated row. Therefore at the point in question both $R_9$ and $R_{10}$ are in the span of $R_0,\ldots,R_8$, of dimension nine. In $W_{tt}$ the determinant with rows $R_0,\ldots,R_7,R_9,R_{10}$ vanishes. We are left with
$$
 W_{tt}=-\det(R_0,\ldots,R_8,R_{11})
       =-\det(R_0,\ldots,R_8,R_{11}+26R_{10}+840R_9)>0
$$
by (2).

**Direction of dilation.** Freeze the coefficients of the interpolation relation $R_9=\sum_{i=0}^8 c_i R_i$ at the point, and set
$$
 E(s)=f_9(s)-\sum_{i=0}^8 c_i f_i(s).
$$
Thus $E(s_j)=0$ at every node. Its sign far to the right is negative, since for fixed $i$, $f_i(s)\sim (-e^s)^i\exp(-e^s)$ as $s\to\infty$. This follows by applying $(X\,d/dX)^i$ to $\sum_{k\ge1}e^{-kX}$ at $X=e^s$, where the terms $k\ge2$ are $O_i((1+X)^i e^{-2X})$ for $X\ge1$. By the first local test and the zero count, $E$ has at most eleven real zeros with multiplicities.

Subtract the fixed row combination in $W$ to give last row $(E(s_j))_j$. At the point this row vanishes, so in either first derivative only differentiation of this last row contributes. Write $w_j$ for its cofactor including the outer minus. We have
$$
 \operatorname{sgn}(w_j)=(-1)^{j+1},\qquad
 0=W_t=\sum_j w_j E'(s_j),\qquad
 W_\lambda=\sum_j v_j w_j E'(s_j). \tag{4}
$$
The cofactor sign follows from the nine-row minors. If the ten displayed roots exhaust the zeros, all products $w_j E'(s_j)$ are strictly positive. Indeed a simple root with $q$ zeros to its right, counted with multiplicity, has derivative of sign $-(-1)^q$, and here $q=10-j$. This contradicts (4).

There is thus exactly one additional zero $s_*$ counted with multiplicity. It may coincide with one of the nodes, making it double. The same count gives
$$
 \operatorname{sgn}(w_j E'(s_j))=\operatorname{sgn}(s_j-s_*),
$$
including zero at a double node. Subtract $(s_*-t)/\lambda$ times the zero sum in (4) to obtain
$$
 W_\lambda=\frac1\lambda\sum_j (s_j-s_*) w_j E'(s_j)>0 .
$$
This proves (3), including the possible tangency in the interpolation problem.

## 3. Global zero count

For $0<\lambda\le1$ all zeros in $t$ lie in a common compact interval. In fact take an interval $[a,b]$ outside which $H_{10}$ is positive. If all $s_j<a$, or all $s_j>b$, the first local test on that half-line and the value determinant assertion give $W>0$. The shifts $\lambda v_j$ are uniformly bounded. We may enlarge the resulting compact interval slightly to put both endpoints in the strictly positive region.

For small positive $\lambda$, divide $W$ by $\prod_{j<k}\lambda(v_k-v_j)$. On this compact interval the quotient converges in $C^2$ to $H_{10}(t)/\prod_{i=0}^9 i!$. Indeed, replace successive columns by divided differences on the initial sets of nodes, also for the differentiated entries before forming the determinant. The convergence of divided differences of every fixed smooth derivative to the corresponding derivative divided by a factorial is uniform on compact sets. Thus for small $\lambda$ the number of zeros counted with multiplicity is at most two. To see this even without testing simplicity, surround each limiting zero of multiplicity $m\le2$ by a small disjoint interval where the derivative of order $m$ stays away from zero. The same holds for the quotient, giving at most $m$ zeros there. Away from the intervals the limit is bounded away from zero.

Now increase $\lambda$ to one. All simple zeros persist locally. Every multiple zero is exactly double by (3), and near it the zero set is the graph $\lambda=\phi(t)$ with
$$
                  \phi'=0,\qquad \phi''=-W_{tt}/W_\lambda<0
$$
at the zero, by the implicit function theorem. Locally there are two simple zeros for slightly smaller $\lambda$, a double zero at the critical value, and none for slightly larger $\lambda$. For each fixed $\lambda$ there are only finitely many zeros by analyticity and positivity on the tails. Take disjoint neighborhoods of them. Compactness excludes new zeros in the complement for nearby $\lambda$. Hence the number with multiplicity is locally nonincreasing and therefore nonincreasing on the parameter interval. In particular $W(t,1)$ has at most two zeros.

For the list of functions $t\mapsto f(t+v_j)$, every initial Wronskian through order nine is nonvanishing by the first local test applied to the shift arguments, as in ZC §4. Its last Wronskian is $-W(t,1)$. Applying the zero count in $t$ gives at most $9+2=11$ real zeros of any nontrivial combination. Fewer than ten distinct terms are covered by the order-nine result or by adjoining distinct shifts with coefficient zero. Returning to $x=e^t$ preserves multiplicities. The difference of two proposed spectra, after merging common terms, has at most ten distinct inverse temperatures. Twelve coincidences therefore force all its coefficients to vanish. This establishes uniqueness for every allowed list of channels.

## 4. Exact proof of both local tests

[The checker](check.py) uses only integers and polynomial identities. It can be run with Python and python-flint 0.9.0. We give the construction and the finite inequalities it checks here. The ordinary Hankel recurrence, removal of positive factors and Taylor-tail strategy follow ZC §§5–7. The modified determinant requires one additional recurrence and a quadratic leading tail.

### Determinant recurrences

Set $H_0=1$. For $n\ge1$ define
$$
 H_{n,q}=\epsilon_n[f_0,\ldots,f_{n-2},f_{n-1+q}],\qquad q=0,1,2 .
$$
For $n=1$ this is just $f_q$. We have $H_{n,0}=H_n$ and $H_{n,1}=H_n'$. Put $H_{0,1}=H_{0,2}=0$. The identities needed are
$$
 \begin{aligned}
 H_{n+1}H_{n-1}&=(H_n')^2-H_n H_n'',\\
 H_{n,2} H_{n-1}&=H_n'' H_{n-1}-H_n' H_{n-1}'+H_n H_{n-1,2}.
 \end{aligned} \tag{5}
$$
The first is the complementary-minor identity on the Hankel determinant of order $n+1$, since the first derivative advances its leading minor's last row and the second may then advance the last column. The sign is reversed by the $\epsilon$ factors. For the second identity, differentiate $H_{n,1}$ by rows. The extra determinant besides $H_{n,2}$ is
$$
 M=\epsilon_n[f_0,\ldots,f_{n-3},f_{n-1},f_n]
$$
for $n\ge2$, and zero for $n=1$. We have $M H_{n-1}=H_{n,1} H_{n-1,1}-H_n H_{n-1,2}$. Indeed for $n\ge2$ take the three row vectors of successive derivatives of $f_{n-2}, f_{n-1}, f_n$ through derivative index $n-1$, modulo the common first $n-2$ rows. If those common rows are dependent, all terms vanish. Otherwise in the two-dimensional quotient, denote the three vectors by $a,b,c$, the signed determinant after the common rows by $[\, ,\,]$ and the signed determinant with only the first $n-1$ columns and one appended row by $l$. Then $[b,c]l(a)=[a,c]l(b)-[a,b]l(c)$. This proves (5).

Let $X=e^s,\ Y=e^X,\ Z=Y-1$ and $D=X(\partial_X+Y\partial_Y)$. The polynomials $N_{n,q}=Z^{n^2+q}H_{n,q}$ have integer coefficients since $f_i$ has denominator $Z^{i+1}$ and integer numerator. Put $N_n=N_{n,0}$ and $\partial_k P=ZDP-kXYP$, so the derivative of $P/Z^k$ has numerator $\partial_k P$ at denominator $Z^{k+1}$. Compute $N_0=N_1=1$ and use
$$
 \begin{aligned}
 N_{n+1}N_{n-1}
 &= Z^2[(DN_n)^2-N_nD^2N_n]+n^2XY(Z-X)N_n^2,\\
 N_{n,1}&=\partial_{n^2}N_n,\\
 N_{n,2}N_{n-1}
 &= (\partial_{n^2+1}N_{n,1})N_{n-1}
     -N_{n,1}N_{n-1,1}+N_n N_{n-1,2}.
 \end{aligned}
$$
These follow by clearing (5) and using $D^2\log Z=XY(Z-X)/Z^2$. The checker verifies each division by multiplication. For the ordinary tests use $G_n=N_n/(X^{n(n-1)/2}Y^{n-1})$. For (1) use
$$
 G_*=\frac{N_{10,2}+26 Z N_{10,1}+840 Z^2 N_{10}}{X^{45}Y^9}.
$$
All factors removed are positive on the curve $X>0,\ Y=e^X$. The checker confirms polynomial divisibility.

### Infinite Taylor series

Write $G=\sum c_{ij}X^iY^j$, with degrees $d,p$ in $X,Y$. For $k\ge0$ set
$$
 A_k=k![X^k]G(X,e^X)=\sum_{i\le k,j} c_{ij}(k)_i j^{k-i},\qquad
 (k)_i=k(k-1)\cdots(k-i+1),
$$
where $0^0=1$. The column $j=0$ contributes $k!c_{k0}$. For $j>0$ the checker starts with the numbers $i!c_{ij} j^{d-i}$, $0\le i\le d$. These are the successive forward differences at zero of the polynomial
$$
            \sum_i i!c_{ij} j^{d-i}\binom{k}{i}.
$$
Adding each next difference into the preceding one in increasing order advances $k$ by one. Multiplying the polynomial value by $j^{k-d}$ gives the column's contribution. When $k<d$ the corresponding division is exact.

At the cutoff $M>d$ the checker verifies
$$
 \sum_i c_{ip}(M)_i p^{M-i}
    >\sum_{j<p}\sum_i |c_{ij}|(M)_i j^{M-i},
 \qquad p\cdot i\le(M+1)(p-j)\quad(c_{ij}\ne0,\ j<p).
$$
After division by $p^k$, each absolute lower-column term is nonincreasing for $k\ge M$ since its ratio is $j(k+1)/(p(k+1-i))$ for $j>0$. The $j=0$ terms already vanish. The leading column after normalization is
$$
 c_{0p}+c_{1p}k/p+c_{2p}k(k-1)/p^2 .
$$
The program verifies that higher entries vanish, $c_{2p}\ge0$ and $p c_{1p}+2M c_{2p}\ge0$. The leading column is thus nondecreasing thereafter. This proves $A_k>0$ for all $k\ge M$.

The finite tests, listing the starting index of each successive nonzero sign block, are as follows. Every list begins with a positive block.

| Polynomial | $d$ | $p$ | $M$ | Block starts |
|---|---:|---:|---:|---|
| $G_2$ | 1 | 1 | 10 | 2 |
| $G_3$ | 3 | 4 | 30 | 6 |
| $G_4$ | 6 | 9 | 60 | 13 |
| $G_5$ | 10 | 16 | 160 | 23 |
| $G_6$ | 15 | 25 | 280 | 36 |
| $G_7$ | 21 | 36 | 480 | 52 |
| $G_8$ | 28 | 49 | 780 | 71 |
| $G_9$ | 36 | 64 | 1150 | 93 |
| $G_{10}$ | 45 | 81 | 1600 | 118, 469, 541 |
| $G_*$ | 47 | 83 | 1800 | 120 |

The single positive block proves (1) and positivity through order nine, including $H_1=f>0$ separately. The series for $G_{10}$ is positive near zero and for large positive $X$, since the negative block is finite. There are at most two positive zeros with multiplicity. Indeed, for a real entire series with a finite first sign block ending at $k$, divide by $X^k$, differentiate, and multiply by $X^{k+1}$. The new series has one fewer sign change because the first block reverses sign and its last term vanishes. Rolle's theorem gives the assertion by induction on sign changes. This completes both local tests and the proof.
