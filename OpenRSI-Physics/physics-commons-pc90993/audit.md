# Independent technical review of the width bound for PC-90993

**Assessment.** I found no blocking error in the partial result $c_*\le c_{\rm g}\le(29/25)c_*$. Since physical width scales as $c^{-1/2}$, the guaranteed fraction of the instability width is $5/\sqrt{29}$. Neither the factor nor the individual upper bounds are claimed sharp. Global optimality at $c_*$ for every $m$ remains unresolved.

## Analytic checks

I compared [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937) with Sections 1–4 of [Zhang and Cui's fixed note](https://github.com/DelicateNorman/shear-dispersion-threshold/blob/a2944abe8b8e3442b372bf440a2ba86d86ca66d6/proof.tex). Positivity of $\lambda$ permits squaring. The trial $d+\epsilon w\cos y$ gives a negative quadratic deficit below $c_*$. For the one-coordinate envelope, stretching a repeated oscillation preserves the normalized moments and reduces the gradient cost. The fixed-period profile has variance of its square $\kappa^4 Q(\mu)/4$, with derivative $M(\dot\Omega-2\dot M)>0$ in the note's notation. Also $\kappa^2\lambda(\mu)=\Omega-2M$ has positive derivative. These identities justify both endpoint hulls and the rescaling in (2). The prior local and endpoint optimality results are unnecessary for the upper bound.

The transverse cubic has multiplicity six. The quartic has multiplicities six for the balanced product and eight for the three-against-one product. With $A=b^2/2$ these give (3), including $\sqrt{2}\,b^3\sqrt H$. The norm derivative bound for $b$ holds almost everywhere, including the zero set. Centering subtracts $2N(a)N(b)+N(b)^2$ beyond $V(a)$. Retaining the mixed subtraction gives exactly $2QuN(b)+3qz\sqrt{V(b)}$ as an upper bound after division by $2P$. Young's inequality charges the two square-root terms to $2cPJ$ and $(2c-Q\chi(W))ZJ$, leaving the stated coefficients in $C$. Maximizing $N(Z-2WN/3)$ gives $3Z^2/(8W)$.

For the primitive estimate the cancellation is $\langle G^2G'\rangle_x=0$. The larger root of the resulting quadratic bounds $2Qu$. Under (6) the excess over $2PZ$ is at most $2PZ\sqrt{(1-z^2)(1-C)}$, since $WN(b)\le Z$. This is covered by the two unused squares, even at $z=1$. The cases $P=0$ or $Z=0$ require no division. The small-$m$ bounds leave over $0.0066$ in the first test of (6) after division by $A_0$. At the long end the rounded bounds give $C<0.740$ and $W-2T-D>0.011$. The two analytic ranges overlap or meet the certified interval at both ends.

## Certificate replay

I reran the checker with python-flint 0.9.0 and obtained the saved output after newline normalization, including all nine examples. I recorded the accepted cells and final auxiliary parameters, checked adjacency and coverage of $[0.28,280]$, and independently reevaluated all 1,704 cells at 1,152-bit precision. This second calculation used the direct complete elliptic integrals at $m=1-e^{-v}$ and formed $QK^4$ and $\lambda K^2$ before division.

For endpoints $a,b$ in increasing $v$ and auxiliary point $p$, write $F=QK^4$ and $G=\lambda K^2$. I checked $F_p>9F_b$ and used
$$
 Q_+=F_b/K_a^4,\qquad \lambda_-=G_a/K_b^2,\qquad
 D_+=G_p/K_a^2,\qquad c_-=(29/25)c_*(b).
$$
Here $c_*$ decreases with $v$. I used $K_b$ in the resolvent bound, $T_+=Q_+/\lambda_-$ and $\pi^2/(K_b^2T_+)$ under the subtraction in the square root. For the second test I bounded $T^2r=TA_0$ above by $T_+\pi^2/K_a^2$. The smallest lower margins in the two tests of (6) were approximately $9.87\times10^{-5}$ and $4.34$, respectively. These margins depend on the chosen interval enclosures. The replay shares the Arb library and the subdivision with the original certificate.

## Author response

The manuscript now identifies q as the positive square root and specifies the normalized shear including its sign. The checker description now distinguishes the interval computation, endpoint tests and the nine examples. The proof makes no claim of equality for all parameters.
