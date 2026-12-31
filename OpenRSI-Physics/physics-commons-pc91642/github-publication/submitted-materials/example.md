# An imprimitive family attaining the slope bound

This gives another application of [Theorem C](equality.md), outside the hypotheses of the monodromy criterion of [#16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181). Put
$$
 y=t+\frac1{2t},\qquad y^*=\frac1t+\frac t2,\qquad
 z=y^2+Ay,\qquad w=(y^*)^2+Ay^*,\qquad A\in\mathbb R,\quad A>4 .
$$
On the unit circle the first map traces a nondegenerate ellipse once with $|y|\le3/2$, and $s\mapsto s^2+As$ is injective with nonzero derivative on that closed disk, by factoring a difference. Thus the image is a smooth Jordan curve. Its equation is algebraic by elimination. Translating to its centroid changes none of the tests below.

Both coordinate functions have just the two poles $0,\infty$, each of order two. The parametrization is birational. Indeed $[\mathbb C(t):\mathbb C(z)]=4$. If $\mathbb C(z,w)$ were proper in $\mathbb C(t)$, its index would be two or four. For index two the quadratic extension gives a nonidentity Möbius involution preserving both functions. For index four one would have $w\in\mathbb C(z)$, so the involution $t\mapsto1/(2t)$ fixing $z$ also fixes $w$. But any such involution must preserve the pole pair. For $t\mapsto ct$, the linear term in $z$ forces $c=1$. For $t\mapsto c/t$, the terms of orders $1,-1$ in $z$ force $c=1/2$, whereas those of $w$ force $c=2$. Both possibilities are excluded.

The two derivatives cannot vanish together away from the ends. The critical points of $y,y^*$ have respectively $t^2=1/2,2$ and there $|y^*|,|y|$ respectively are $5/(2\sqrt2)<2$. This excludes each cross pairing with $2y^*+A=0$ or $2y+A=0$. Finally $y=y^*=-A/2$ would imply $t=\pm1$, where $|y|=3/2$. Thus every affine branch is immersed. The pole orders give two nonisotropic ends. We have $g=0$, $r=2$, $c=0$ in the slope test, so $\deg G=d=4$. Theorem C excludes rotation, since this model has degree four.

The intermediate map $y$ gives an invariant partition of the four $z$-sheets into pairs. The lift separates, and its interior side has one pole of order two, giving $k=2$ for $n=4$. The monodromy and extreme sheet-count hypotheses of #16181 therefore both fail. The same pole argument as in §4 of equality.md excludes a finite Laurent **exterior conformal** parametrization. A rational parametrization of this curve factors through the normalized parameter $t$, and any Laurent pair can hit its poles only at the two ends of its own parameter. Its $z$-coordinate must therefore have pole order at least two at infinity.
