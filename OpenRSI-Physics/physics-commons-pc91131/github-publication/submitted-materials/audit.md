The reviewed proof.md is distributed as [solution.md](solution.md) with unchanged contents.

# Independent review of PC-91131

Reviewed 2026-12-27 UTC against [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993) and [Zhang and Cui's fixed note](https://github.com/DelicateNorman/ion-cover/blob/b999d3d7c231ed0698e89630fa61bd56b0d62fe0/proof.md). The local source has Git blob eb0656e9b74fa0f1b19d63b70eba3bed0708aeb7, matching the pinned file.

| File | SHA-256 |
|---|---|
| proof.md | 122934C4AA74425871190FE8FAEB7577730D8EF1BEBDD78222F06978958838FC |
| check.py | 9CAE57CB9554B8453D452CC113C4B3EFE76B57405D16090B164A13AB7C949E93 |

**Finding.** I found no required correction. The proof supplies the missing lower bound for signed weights, even when both the total mass and the damped moments are exponentially small on different scales. The field estimates and positive upper construction are due to Zhang and Cui. This review covers the asymptotic argument only.

## 1. Annular comparison and degree

With $a=e^{-ix_j}$, substitution in $az/(1-az)$ gives the reflected value $-1-\overline{az/(1-az)}$. This uses real coefficients when summing. A zero coefficient deletes a pole, which can only reduce the degree bound. The cylinder Green function has derivative jumps $-1$ for the constant mode and $-2$ for every cosine mode. Thus its singular part is $-\log$ of the local distance with coefficient one. Subtracting it cancels a simple pole of the logarithmic modulus. For $0<u<1/2$ an absolute bound on the Taylor error at angle zero is
$$
 \frac{u^3}{3}\sum_{j\ge1}j^2e^{-j/2}.
$$
This follows from $0\le\sinh x-x\le x^3e^x/6$ and $d\ge1$. It also covers poles approaching the outer boundary. The proof only needs the angle-zero comparison below the pole heights.

In the first-passage case, the two heights $s,4-s$ are reflections of one another. The inequality for $L$ uses the maximum on the former to supply a lower bound and reflection to supply an upper bound on the latter. Solving for $L/H$ gives denominator $4-2s\ge1.9$. No constant becomes singular as $s\downarrow0$, and the comparison at $u$ does not require $u<s$. The two constant Fourier terms sum to
$$
 \frac{2-s}{4-s}\left(1+\frac{s}{4-2s}\right)=\frac12.
$$

In the remaining case, the disk through height $1.05$ has no roots of $F+p_0$ and $p_0\ne0$. At each actual pole of $F$ the quotient extends to one. At every other point of the unit circle the real part of $F+p_0$ is $p_0/2$. No circle zero or pole of the quotient remains. Its interior zeros and poles determine the quotient up to a unimodular constant by applying the maximum principle twice. The reflected exterior factors cannot cancel because the interior lists are disjoint. Thus their combined count is its rational degree, at most $N$. Jensen's formula contributes at least $-2$ per interior zero, including a zero at the origin, and exactly $2-d_j$ from each interior pole. This cancels the constant part of that pole in the linear growth coefficient. A zero on the inner circle introduces only an integrable logarithm. Finally $|F+p_0|\le3|p_0|/2$ and $b\le 2B/|p_0|$ account for the factor three, without a lower bound on $|p_0|$.

## 2. Independent certificate for the two delicate inequalities

The standard-library checker reproduced all four fractions in the technical record. Its last exponential tail begins at degree 25 with subsequent ratio at most $x/26$. I also used a monotonicity argument to avoid the two subintervals entirely.

Put $a=2j$, $x=j(2-s)$ and $y=a-x\ge0$. A summand of (4) is
$$
 (2+\sinh(y)/x)\frac{\sinh x}{\sinh(a+x)}.
$$
The logarithmic derivative of the ratio with respect to $x$ is less than $2/(e^{2x}-1)<1/(2x)$ for $x\ge0.95$, since $e^{2x}>1+4x$ there. The negative logarithmic derivative of the first factor is
$$
 \frac{x\cosh y+\sinh y}{x(2x+\sinh y)}\ \ge\ \frac1{2x}.
$$
Hence every summand increases with $s$, and only $s=1.05$ needs checking. With $q=e^{-1/20}$ the endpoint ratio becomes $q^{40j}(1-q^{38j})/(1-q^{118j})$ and the pole ratio is $q^{21j}(1-q^{38j})/(1-q^{80j})$. The following independent computation gives $\gamma<0.976974$ and pole oscillation below $0.977354$. The two explicit tails use the geometric majorants in the proof.

~~~python
from fractions import Fraction as R
from math import factorial

def partial(n):
    return sum(R(1, (-20)**j * factorial(j)) for j in range(n+1))

lo, hi = R(95122942450071, 10**14), R(95122942450072, 10**14)
assert lo < partial(9) < partial(10) < hi
G, T = R(1, 2), R(0)
for j in range(1, 7):
    A = (1-lo**(42*j))/(2*lo**(21*j))
    D = hi**(40*j)*(1-lo**(38*j))/(1-hi**(118*j))
    G += (2+20*A/(19*j))*D
    T += 2*hi**(21*j)*(1-lo**(38*j))/(1-hi**(80*j))

def tail(p):
    return hi**(7*p)/(1-hi**p)

G += 2*tail(40)+R(10, 19*7)*tail(19)
T += 2*tail(21)
assert 10**6*G < 976974 and 10**6*T < 977354
~~~

## 3. Field and count

I checked the dependencies in the pinned §§4–10 and 13. With the outward bottom normal the correction at height one is $-SB$, and the row of the readout is $v^*P$ with $v_k=-ikp_k$. Expanding the difference of powers yields the negative quadratic correction $-SB^2S$, including the intermediate index zero even though $v_0=0$. The energy identity follows by zero extension across the grounded cover and orthogonality to the open extension. For the complex shift, the flattened coefficients remain a small bounded perturbation of the flat form on the fixed strip. Translation gives the phase $e^{i(k-l)\alpha}$, hence exponential off-diagonal control. The growth of the two $S$ factors in the quadratic term is absorbed by $|k|+|l|\le 2|m|+|k-m|+|l-m|$. This retains a summable majorant even in the escaping-carrier limit.

The limiting flat multiplier divided by the carrier tends to two. The linear scaling in the covariance contributes $\cosh(a-b)$, giving the stated symbol. Compactness below threshold and averaging finite windows with the triangular weights yield coercivity on the punctured band. The chosen fixed $u$ leaves an exponential tail margin $u(1-(1+\eta)c/t_0)>0$, which absorbs $C_2\epsilon$ and the polynomial derivative weight for small $\epsilon$. Both the cross terms and the tail square are $o(M^2)$ uniformly. The argument includes bounded $N$ and arbitrarily close probes.

For the converse, the positive density realizing the packet has a strictly positive Gram matrix on degrees through $m$. A unitary extension of the shift gives a probability measure at at most $m+1$ distinct phases after merging eigenvalues. With the conjugate convention in the question, integrating $e^{-ikx}$ gives the prescribed $p_k$. The two reflected packets contribute twice the negative limiting form, with negligible cross term. Even the worst case $|p_k|=1$ beyond $m$ contributes weighted norm $O(m e^{C_2\epsilon m}r^m)=o(Kr^K)$. This gives the strict reversal required for the upper bound and accounts for every omitted harmonic.
