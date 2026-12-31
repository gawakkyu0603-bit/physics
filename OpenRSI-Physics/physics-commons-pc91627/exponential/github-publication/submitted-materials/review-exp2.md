# Independent review of the exponential persistence bound

|Reviewed file|SHA-256|
|---|---|
|[exponential.md](exponential.md), initial version|9968168071AD308265B7B8740552DCF539AFAFE27291D7A7E8E5F55F2D07DB8D|
|[exponential.md](exponential.md), with explicit constants|1B44FE5D87BA6244FACB4321D146536DED1635947FAC1F86B82DCD0CE55D46F6|
|[iterate.md](iterate.md)|B21094969A6A11D2CB19713E1DD8114A5AC17B523383ED5043085A81ADFFC08F|
|[strength-cuts.md](strength-cuts.md)|1DCAEFD003A91D2A17051C839027792DDF741E1578B334E77B6C8CF37048CF07|
|[check-exponential.py](check-exponential.py)|FA7584997984F7F11B3F44BB411212FEA2F26573C47C011087E251F64BCC2CA5|
|[exp-notes.md](exp-notes.md)|3BA3F37E75AB4E10B4ED954069CE5F4A396B21CAEE50FF70CB1FF0CC99E8AAA4|

**Verdict.** I found no gap in the proof of an exponential upper bound uniform over $\zeta^k\ge4T$. I checked the initial version and the revision specifying the rank threshold and adding §6. In particular the induction uses a single $s_0$ at all depths. Together with the limits and upper rate certificate of [#16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066), this gives $0<\lambda<0.26121$. The new conclusion is the strict lower inequality. It gives no effective numerical value for $\lambda$ and does not give a bounded prefactor for $e^{-\lambda T}$.

## 1. Input bounds and descent

The one-sided gate and stationary variance estimates have the correct powers. For the gate, the derivative in the small-ratio case of [strength-cuts.md](strength-cuts.md), §1, takes its lower bound at $x=9/40,u=b$, giving approximately $0.02313$. The coefficients compared on the remaining interval are at most $0.11407$ and at least $0.12132$ respectively. These decimal values are diagnostics for the inequalities proved there. The stationary predictor semigroup on a subtree divides both elapsed times and lags by the same $\zeta^h$. Conditional independence is required only for disjoint subtrees at a given time.

Iteration of the gate inequality and $r<2$ give the squared gain $(4/\zeta^2)^D$. A downward deviation of size $u$ implies one intermediate complement exceeds $p+u/4$. Its tree has height $D-1$, and bounding each squared leaf deviation by twice the sum for its two original leaves costs at most two. This gives $c_1=\zeta^{-\alpha}/32$, including $D=1$.

For ranks $d_1\ge\cdots\ge d_{4^D}$ the squared sum is at most $\sum_{j=0}^{2D}2^j d_{2^j}^2$, also when the last bin has only one entry. Retaining all ranks through $2^j$ pays the stated threshold. Pigeonholing over the bin used by different nodes loses the second factor $2D+1$. Hence $c_2=c_1/4$ works. The common threshold is at least
$$
 u\sqrt{\frac{c_1 R_*^\alpha}{4^D(2D+1)}}.
$$
It depends only on $u,D$ and the chosen rank, not on the selected random values. The union over deterministic possibilities therefore costs at most $(2D+1)2^{n4^D}$. Distinct parent entries have distinct descendants at a shared time.

## 2. Conditional concentration

The stopping argument of [iterate.md](iterate.md), §2, uses fixed mean and variance tolerances in its centered comparison. Waiting for a root deviation from its **conditional mean** separates this tolerance from the variable threshold. Given the starting state, all stopping decisions are deterministic. Without a warning the conditional variance is at most
$$
 p^2+\epsilon/2-(p-\epsilon/8)^2\le 3\epsilon/4 .
$$
For independent paired variables the variance of their product is at most the sum of the two variances. Their complement mean differs from $p$ by at most the sum of the two mean errors. Thus the doubled tolerance covers the intermediate trees. In the lower tail the complement of the root is a product of two independent intermediate variables conditional on the starting state. A rise by $z$ over the product of their means forces a rise by at least $z/2$ in one factor.

Pairing shifts the weight by at most $c_B^{-1}$ and choosing the marked parent costs at most another $c_B^{-1}$. The small total warning weight excludes exceptional roots in both tree descriptions, and $c_B^{-2}c_3<\theta 4^{-r}/2$ pays the smallest upward deviation $\eta/4$. Therefore the negative term in (7) is at least a fixed positive constant times $\eta^r\mathcal D^{H_0}$ in magnitude. In detail, $\gamma^{-\lfloor\kappa H\rfloor}\ge\gamma\gamma^{-\kappa H}$ for either height $H$, and the intermediate height loses one additional fixed factor $\mathcal D$. No floor loss depends on $D$.

For fixed $D$, taking $s_0^{\nu/2}\ge4\zeta R_*$ suffices for $H_0\ge(\nu/2)\log_\zeta s$. The ratio of the negative magnitude to the positive term in (7) is then bounded below by a constant times
$$
 s^{(\nu/2)\log_\zeta(\mathcal D/4^\kappa)-r\chi}.
$$
Its exponent is strictly positive. Also $\mathcal D^{H_0}\ge\zeta^{-a}(s/L_0)^a$. The growing negative magnitude absorbs the finite union over tails and proves (6) with a fixed $c_4$. In stationarity the unconditional calculation has no marks. The lower limit $s/R\ge L_0$ ensures the variance input is uniformly small in both arguments.

## 3. Induction and probability accounting

The following checks concern lists of arbitrary finite size and arbitrary coincidences of times allowed in the statement.

1. The residue class with the largest entry count is fixed by the given list. With at most $m$ times, one deterministic time already has at least $J/m$ entries. Otherwise the span bound gives $\zeta^j t\le T$ and hence $s+t\le\zeta^d$. Each preceding retained time is in the history used at the next conditioning. For a fixed subset of unflagged successes, backward conditioning multiplies the bounds for distinct subtrees at each time, with the flag itself measurable in that earlier history. Summing over subsets costs at most $2^{J_1}$. The ratio $(s/L_0)^a/(ms\rho)$ is bounded below by a positive constant depending on $D$ times $s_0^{0.01}$, since $a-1-\nu=0.1>0$ and $m\le2s^\nu$. The factor $\eta^r$ is at least $\eta^2$. The quantity $\eta^r(s/L_0)^a$ also grows uniformly, so the subset cost is absorbed.
2. Outside the unflagged case, at least $J_1/4$ entries must have the large mean or at least $J_1/4$ must have excessive warning weight. Rounding their counts upward weakens none of the lower estimates. For a large mean the new lag satisfies $s'\ge s^{1+\nu}/(2R_*)$ and $(s')^\chi c_D\eta/2\ge c_D s^{\nu\chi}/[2(2R_*)^\chi]$. This eventually exceeds one uniformly. Equation (10) follows with $c_5=c_2/16$. The logarithm of the list count divided by $\rho J_1(s+t)\eta^2$ tends to zero, since $\rho s^{1+\nu-2\chi}\ge s_0^{0.11-2\chi}$.
3. In the warning case, summing both warning types and upper bounding $\sum_{h\ge0}(1+h)^{-2}$ by two gives (11) with $c_6=c_3/32$. For a feasible choice, $J_1 4^h/n\le c_6^{-1}(1+h)^2R^{2r-\ell}\eta^{-r}$. Its logarithm is $O(\log s)$ independently of $J_1$. The second-moment warning comparison conditions only on the fixed increasing event for the selected $V$ entries. Association of $2U-V$ with that event yields conditional expectation at least $p+\epsilon/8$ for their average $U$. A conditional probability below $\epsilon/32$ of finding the stated fraction above $p+\epsilon/16$ would put that expectation below $p+\epsilon/16+2\epsilon/32$. This justifies the probability comparison and the union over subsets. No induction bound is applied under the warning conditioning.
4. After the further $D$ levels the lag is at least $2s_0^{1-\nu}s^\nu$, and the threshold is bounded below by a positive constant depending only on the fixed choices. The resulting lag is at most $\zeta^{d-h-D}$ by $s+t\le\zeta^d$, so there are enough levels. The common backward shift preserves the span and $t\ge(s+t)/2$ ensures the next spacing condition. The two costs in (12) have respective constants $c_8=c_2 c_7^3$ and $c_9=c_8c_6/2000$, since $\zeta^{(\ell-1)h}/(1+h)^2\ge1/1000$. The first pays the entropy of all selections, including the union over possible depths and types. For $s_0>e^{1/\nu}$ the function $(s/s_0)^\nu/\log s$ is increasing for $s\ge s_0$, so the uniform cost ratio tends to infinity at least as $s_0^{0.01}/\log s_0$. The second cost pays the target exponent.
5. All coefficients multiplying $R_*^{\alpha-1}/(1+D)^2$ in the final two branches are independent of $D$. Once those coefficients times the gain exceed ten, a single enlargement of $s_0$ pays all the selection, threshold and rounding requirements. Only one appeal to a strictly smaller remaining depth is needed for each selected list. Since $\rho s\eta^2\ge s_0^{0.01-2\chi}$ the sum of the three branch bounds is still below (8). There is no accumulation of uncovered factors over the number of levels.

## 4. Explicit margins and final step

I checked the revision's numerical choices separately. In the increment bound each partial derivative and each distinct mixed derivative has modulus at most one. Varying the four means therefore costs at most $4d_*$ times each $t_i$ in the integrated expression. The variance comparison uses the eleven monomials of degree at least two. Each squared norm is bounded by $d_*$ times the sum of the variances. The following rational inequalities reproduce the comparisons with slack, with $d_*=2\cdot10^{-7}$.
$$
\begin{gathered}
 0.3819+32d_* <1.0001(0.3819-d_*),\qquad 1.0001^2<2c,\\
 (0.382+3d_*)^2+11d_*<\omega,\qquad 4\omega<\lambda_0,\\
 1.53^5<0.58^{-4},\quad c^6\lambda_0^{-5}<0.8^6,\quad
 2.2/(1-c/0.58)<25 .
\end{gathered}
$$
For the small-moment case the normalized mark bound gives $E D_x\le26$ and $\log E\exp(\theta D_x/\gamma)\le54$. The required factor is bounded by $26^{1/5}e^{-6}<1$. The floor absorption and separation of exponents follow from the integer comparisons
$$
 153^8<32\cdot100^8,\qquad (4c)^{-48}\lambda_0^{-65}>1.01^{128},\qquad 1.01^{500}>2 .
$$
I also checked the displayed large-integer inequality for $D=10000$ directly by clearing denominators. I then inspected and ran the supplied finite verifier in Python isolated mode with bytecode disabled. Its seven lines matched the recorded output. These estimates are sufficient for existence. They need not make the final $s_0$ numerically practical.

At the root the $K$ martingale differences are adapted to the successive observation times. If persistence occurs without a deviation in their average of at least $b/2$, the mean of the predictions is at least $p+b/2$. In fact at least a third then exceed $p+b/4$, so the smaller fraction used in the text suffices. The target threshold is admissible for large $s_0$. The union over subsets costs at most $2^K$, absorbed because $\rho s_0=s_0^{0.01}$. For $T\ge2s_0$, $K\ge T/(2s_0)$ gives the exponential bound with constants independent of depth. Bounded $T$ is handled by enlarging the prefactor. The depth limit is taken first at each fixed $T$ as required.
