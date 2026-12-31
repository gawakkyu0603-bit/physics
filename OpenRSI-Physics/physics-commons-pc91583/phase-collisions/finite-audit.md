# Independent review of finiteness off the unit circle

I checked the cutoff-two argument in final.md, SHA-256 prefix EB3D3B45BF9D. The exceptional nonzero ratios off the unit circle form a finite set of algebraic numbers for fixed $m$. The stated $O(m^6)$ count is valid. No correction is needed.

For pivot $i<m$ the exponents reduce to
$$
 h_j=(j-i)(j+i-1)/2,\qquad q_j=(j-i)(j+i+3)/2 .
$$
Dividing the row equation by $\zeta^ju_i$ gives the factor $R^{-q_j}t^{h_j}$ on $\bar b_j$. Conjugation of the real-coefficient polynomial in $t$ on the unit circle replaces $t$ by $1/t$. With $A_j=\Delta_{j-1}E_j$ and $\Delta_i=1$, the cleared recurrence is
$$
 \Delta_j b_j=R^{2q_j} A_j(R,t)+R^{q_j}t^{h_j}A_j(R,1/t).
$$
The shift $h_j-h_\ell$ in $E_j$ and the extra factors $\Delta_{j-1}/\Delta_\ell$ give degree at most $2\sum_{i<\ell<j} q_\ell+h_j$ in $R$ for $A_j$, and degree at most $h_j$ in $t$. This proves the stated bound $W=2\sum_{j>i}q_j+H$ in $R$ at the last step, $H=h_m$.

There is a direct check against degree degeneration. Every cleared term after the first vanishes at $R=0$. Thus the two cleared polynomials in the degree-$H$ Sylvester map specialize to $d^{m-i}$ and $d^{m-i}t^H$. Its determinant at zero is $\pm d^{2H(m-i)}\ne0$ even though the first polynomial loses degree. At an admissible radius the denominators never vanish. The endpoint transfer determinant is greater than one for $k_j>1$ and negative for $0<k_j<1$. If both extreme coefficients vanished, the last step would force $C_{m-1}=D_{m-1}=0$, contradicting invertibility. Hence $B$ is never identically zero there.

The Sylvester determinant has size $2H$ and degree at most $2HW$ in $R$. Distinct unit roots at a fixed radius give independent evaluation rows by the Vandermonde determinant. Taking these rows as part of a constant change of basis forces at least their number of factors of $R-R_0$. This counts all angles without a further factor of $H$. The coefficient field is $\mathbb Q(\sqrt2)$, giving algebraicity first of the radii and then of the roots and ratios. The resultant can introduce spurious candidates, so the original test is still necessary.

As a check, I expanded the cleared bivariate polynomials over $\mathbb Z[\sqrt2]$ at all 36 pivots for $2\le m\le9$. All degree bounds and constant specializations held. Since $\sum_{j>i}q_j=(m-i)(m-i+1)(m+2i+5)/6$, summing $2HW$ over pivots has degree at most six in $m$. The sums for these eight mode counts were 14, 178, 988, 3644, 10498, 25606, 55384 and 109368. They are upper bounds.
