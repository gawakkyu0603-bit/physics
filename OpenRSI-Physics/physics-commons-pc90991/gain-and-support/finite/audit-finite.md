# Independent checks of the finite-order claims for PC-90991

Reviewed on 2026-12-27 UTC against [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) and [Zhang and Cui's fixed derivation](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.tex). The all-order conclusion concerns radial marginals. A nonradial optimizer could still have angular freedom. None of the computed finite intervals alone control the limit as the degree tends to infinity.

## Support argument

The first draft placed the small-support exclusions before the notation they needed. After requesting a reorder I read the corrected version. I found no remaining mathematical objection.

* The rim value is 2. The trial from the proposal gives the positive right derivative used in §1, while the universal trial $2T_n$ gives the upper bound 4. The derivative test at a proposed optimizer needs nonsingular lower-degree Gram matrices only through the truncation index. With $M$ positive nodes and no other mass, the mode $M$ has zero cost but still has such a nonsingular matrix. Thus dropping only the higher modes really does leave a differentiable objective maximized by that law. The endpoint count includes a double root for every interior equality even if the law has infinitely many support points. In the mixture argument the common polynomial's weighted values form a nonzero Vandermonde null vector on the union, which makes division by its individual values legitimate. An atom at zero in the full even case has exponent zero in that test.
* Dividing $F_n-R_M$ by $(1-s)\prod_{i<M}(s-x_i)^2$ gives a leading coefficient $C+b_M$ and a contribution $-b_Ms^\ell(1-s)$ from mode $M$. This yields $A d_{\ell+1}=C$. The even case $\ell=0$ fails the test at zero. For $\ell>0$ the positive geometric convolutions have decreasing forward ratios, since $B_j^2-B_{j-1}B_{j+1}=a_jB_j-a_{j+1}B_{j-1}$ for a single added geometric factor. They also strictly increase here. Extending the finite geometric majorant at $s=2r/(1+r)$ makes (4) strict.
* In mode $M-1$ the interpolation residues have the sign of a common constant divided by $w_i x_i^{\ell+2} p_M'(x_i)^2$, hence are positive by monicity. Comparing the next two coefficients gives $A d_{\ell+2}=b_{M-1}A_1^2$ and $d_{\ell+3}/d_{\ell+2}=2A_2/A_1-1$. Using $A_2\ge A_1^2$ gives $b_{M-1}/C\ge4u/(1+u)^2$. Together with (4) this forces $r>(\ell+1)/(n+1)$. In (6) each power $y^\gamma$ with total degree $j+1$ is counted with total weight $\sum\gamma_i=j+1$. Pairing the terms interchanging any two exponents proves the ordering of the means. Thus $\bar y=1+2L/(2M-1)<(n+1)/(n-1)$, as required.
* For $M\ge5$, $D_0-\ell L_0=4+(2M-1)L_0$, sufficient for the product estimate using $e^{L_0}\le1+2L_0$. The bracket for the first logarithmic coefficient equals $(M^2+M)/2+9/4$. For higher powers the ratio bound starts at $147/169$ and decreases. At the endpoint $M=5$ I checked $(4\cdot13^4)^2>2(5!)^2(272/100)^{13}$, and the ratio bound thereafter is at least $2(1+8/13)/e>1$. The square of the resulting estimate must be doubled in mode $M$, since $\ell>0$.
* The small-support trial is monic by evaluation of $q_k$ at $-n$. Its pointwise estimate extends to zero by continuity. Running `python support.py` gave the stated depths and leaf counts $(2,3),(3,4),(5,6)$ and excluded $0,12,34$ further orders.

I independently checked the last step by integer translations. Set
$$
 P(x)=N^N((M-1)!)^2\big[(1+x/N)^N-\sum_{k<M}q_k(x)^2\big]/x,\qquad D=N-1 .
$$
For $(M,N)=(2,5),(3,19),(4,43)$ respectively, take $U=3,6,9$. For integers $0\le u<U$ I checked positivity of every coefficient of $(1+z)^D P(u+z/(1+z))$, and at $u=U$ every coefficient of $P(U+z)$. These cover $x\ge0$. Equivalently if $B_k=\sum_{j\ge k}P_j\binom jk u^{j-k}$, the first test checks $\sum_{k\le j}B_k\binom{D-k}{j-k}>0$ for each $0\le j\le D$. For the 46 remaining orders the final necessary inequality fails at the following dyadic points, in increasing order of $n$ starting at $2M+1$.

* For $M=3$, use $1/4,1/2,3/4$ repeated respectively $3,3,6$ times.
* For $M=4$, divide the following numerators by 32.

      1 4 7 9 11 13 15 17 18 19 20 21 21 22 23 23 24
      24 25 25 25 26 26 26 26 27 27 27 27 27 28 28 28 28

## Reverse moments and enclosures

The reversed sequence defines a truncated linear functional. Keeping $M_0$ is essential for the last even mode, where the mass at zero is active. For the reversed polynomial the $j$th normal equation is proportional to $\mathcal L(x^{k-1-j}\pi_k)$. If the row at $k$ has entry $r_j=\mathcal L(x^{k+j}\pi_k)$, the next row uses $r_{j+2}-a_k r_{j+1}-b'_k r^{\rm old}_{j+2}$. This explains both right shifts of size two in the code. The last recurrence at even $n$ has two entries available and does not consume the empty next row. The polynomial recurrence uses reversed coefficients. Shifting the running sum by two and finally by $n\bmod 2$ restores all powers $s^{n-2k}$.

The flattening factor has a simple root at the rim, a simple root at zero for even orders and double roots at positive interior nodes. Its sign and leading coefficient are correct. For $H=R+G$, direct binomial expansion gives the coefficient of $z^i$ as
$$
 c_i=\sum_{j=|i|}^n H_j\,4^{-j}\binom{2j}{j+i}.
$$
Thus $c_0+2\sum_{i=1}^n |c_i|$ is a valid global upper bound. The shifted Horner code uses exactly one copy of the constant coefficient.

As a separate calculation, for every $2\le n\le32$ I took $s_i=(2i+(n\bmod 2))/n$ and masses proportional to $i+1$, $0\le i\le\lfloor n/2\rfloor$. I solved each original modal system separately over the rationals, with matrix $[M_{n-2k+i+j}]_{i,j<k}$ and right side $[-M_{n-k+i}]_{i<k}$. I formed the sum of squares by convolution, multiplied out $G$ by linear factors, and used the binomial expression above. At 1200 bits all 558 residual coefficients and all 31 pairs of scaled bounds from this direct calculation lay in the corresponding balls in the verifier. This exercises both parities, including the small even case with the origin.

I also ran the verifier on all 34 [original designs](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/designs.json), retaining scale $10^{17}$ and using precision $12n+240$. After dividing the certified gains by $n$ and adding two, each pair was strictly inside the published endpoints in units of $10^{-10}$. For the new records I checked each reported trial statistic separately from the integers at scale $2^{80}$, to within half a unit of its last decimal place. The optional floating-point design optimizer is outside the certification chain.

With Python 3.14.11 and python-flint 0.9.0 I replayed `python -B certify.py high.json trials.json` and checked the printed ball endpoints by decimal arithmetic. All 13 rows were strictly enclosed by the corresponding columns of `numerical.md`. The smallest margin was $2.048846\cdot10^{-12}$ at the lower end of the order-800 interval. At 1600 the lower certificate was $1.503635182128209\pm5.57\cdot10^{-17}$ and the upper certificate was $1.503635214100638\pm3.01\cdot10^{-16}$. I found no additional corrections needed.

## Reviewed SHA-256 digests

```
88E527D0D544150CFECA16ED57B9448BB2219C4174D29F60FD4E702E53AA1EF9  support.md
0E7CE22CD03C235F1FD6DEE1420C0C832176BAF5AB5827A8021D8886ABCC627B  support.py
FD23A7C0CF08D54F68C4003E46EB271800832D7203C9FDE0170EBB426462F85C  numerical.md
27D0A1177D50228A7D58C2B2A4D430E3297169E34B2799D8F142B20158CB648F  certify.py
0460CE3FC5044CE7D6BC9560AB877AA1C089F2169F18626CBED8065435960476  high.json
6C9DE27ED9A362B2BB408DF724D17857CDBE9481F5AC5D7AD688C69242C5A3DC  trials.json
```
