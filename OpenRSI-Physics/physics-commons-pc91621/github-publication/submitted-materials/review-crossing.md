# Independent review of the crossing and contact argument

I checked [proof.md](proof.md), SHA-256 **DB6E55340E767140823CD0A59D010A1FA8D2718E9BAC9569095F308787A6C96D**. I found no gap in the stated result with a finite-dimensional nonclassical receiver and the uniform domination hypothesis on the measured side, including the face and retract transfers. The arbitrary receiver case is not assumed in this verdict.

## Scope of earlier results

The text supplied for [Cao, #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) agrees with the [fixed manuscript](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) after newline normalization. It proves the finite-dimensional result and several extensions with different hypotheses. Its Lemma 2, §§3–5 and the receiving-side arguments of §6.3 are the relevant inputs. The two-base construction in Lemma 2 uses the exposed geometry from [ALPP, Proposition 13 and Claim 19](https://arxiv.org/pdf/1911.09663). In particular the exposed singleton on the dual cone and the approximately positive functionals on the ordinary cone are separate uses of the lemma. [Umekawa, Ono and Wen, Lemma 4.6(ii)](https://arxiv.org/pdf/2612.45218#page=14) gives a strictly positive normalized midpoint deficit for all $0<t\le1$ at one fixed triple. The argument here does not deduce fixed-unit steering from a theorem that allows postselection.

## Peaks and unbounded total mass

The maps of §1 are positive since each dominating functional bounds the modulus of $\eta$ on every positive element. In the four-table sum the divided first row is
$(\rho(e)+\sigma(1-e))a+(\sigma(e)+\rho(1-e))b$. The first column is $(v+4\eta(f)w)/2$ and the total is $v$. Thus the whole table is bounded for each fixed split. Taking the limit and only then maximizing over splits requires no common subsequence over all splits.

For §2 put $u=y_2(e)$, $w=y_0(f)$, $a=y_0(1)$, $v=y_2(1)$ and denote the four errors of (2) in order by $\alpha,\beta,\gamma,\delta$. Direct multiplication gives

$$
 \begin{aligned}
 T(\cdot,e)&=u x_0+(a-u)x_2-\alpha x_2+\beta x_1,\\
 T(\cdot,f)&=w x_0+(v-w)x_3-\gamma x_3+\delta x_1.
 \end{aligned}
$$

Thus the error in the scalar expansion of $T(W)$ is precisely the last two terms in the first line evaluated on $a_2-a_1$, plus those in the second line evaluated on $a_3-a_1$. No multiple of $\nu(1)$ occurs. Swapping the two indexed pairs of the receiver data negates the leading coefficient. Positivity of the two tested refinements forces both evaluations to tend to zero. Since the four cell contributions are nonnegative, each tends to zero separately.

The first column is bounded under the hypotheses and bounds its positive $11$ entry. Its subsequential limits for that entry lie on the exposed ray of $x_0$. Evaluating the first row on $a_2$ kills the potentially divergent coefficient of $x_2$, while evaluating the first column on $a_3$ kills the coefficient of $x_3$. The two limits agree by strict positivity of $x_0(a_2),x_0(a_3)$. This argument never needs compactness of the whole table with unbounded total.

## Determinism and limit order

Separation in a finite product of normed copies of $B$ gives membership in the closure of the cone of product sums. Completeness of $B$ is unnecessary. At a fixed ordinary kite, $H(u)=1$ is a compact positive base. The affine square evaluation has a strictly positive minimum off any prescribed corner neighborhoods, since at most one corner value can vanish. Boundedness of $\nu$ and of the norm of the sum of the positive second factors controls the total weight. Thus the weighted distance error tends to zero even with an unbounded number of summands.

The selected sum $b$ has bounded norm, with $y_0(b)$ bounded away from zero. Its two possible assignments make $|y_2(b)-p(b)y_2(e)|$ asymptotically at least $y_0(b)\min(s,1-s)-o(1)$. The peak of $e+hb$ is an approximate peak of $e$ as $h\to0$, so the norm expansion follows by squeezing between its evaluation and that at $p$. The same $b$ can be used for any fixed kite. The rate of $h\to0$ may then depend on the kite and can handle both signs at once.

For the varying kites the order of limits matters. Fix each kite first, so $g$ is bounded on its normalized base. Negative terms have order-unit norm at most $\epsilon(1+o(1))$ in total after their signs are reversed. The remaining factors assigned to the two second-bit groups have the requisite vanishing evaluations by the weighted distance estimate. A diagonal choice can control all fixed-kite errors before sending $\epsilon$ to zero. Finally domination by $\tau$ bounds the sum of the piece norms by $1+o(1)$, and testing at the peak gives the reverse inequality and saturation for each nonvanishing piece. Reciprocity applies again to the normalized piece using (2) and boundedness of the common total. This replaces the measured-side compactness and extreme-ray argument of the prior finite theorem.

## Checks on the conclusion

The pairwise peak separation is uniform by contradiction along any offending sequence. The class-weight bounds use the bounded total weight, so the number of summands in the approximate identity need not be controlled. The finite quotient uses only the span of a fixed number of representatives at a time. That span is weak-star closed. The support tests use the actual elements of $B$ vanishing on it. In the penalized case, testing against both signs of a functional establishes membership in the indicated compact convex image without taking a limit of unbounded lifts. The difference of the two successive penalties controls $L m(h)$, and choosing the diagonal slowly also controls the coefficient errors of order $L$ times the cluster errors. This is exactly the situation covered by the unbounded-total calculation above.
