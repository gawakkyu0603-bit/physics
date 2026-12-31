# Two neighboring high frequencies

Consider $h_n(a)=1+n^{-9/2}(\cos(na)+\cos((n+1)a))$. Curvature radii are positive for large $n$. A translated centrally symmetric body has no odd frequencies beyond the first, so these are nonelliptic. Their errors from $1$ are $O(n^{-1})$ in $C^{3,1/2}$ by $|e^{ikx}-e^{iky}|\le\min(2,k|x-y|)$, but at least $n^{1/2}/2$ in $C^5$.

For large $n$ no affine image satisfies either quantified hypothesis of [G, Theorem A and the second $C^2$ range](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md) with $c,\delta_0,b_0\le1/20$. This cap is explicit. G uses existential small constants which may be decreased. No optimal thresholds or exclusions from the generic theorem are asserted.

Write $H=1+g+e$ for such a transformed support, with period $q\ge3$ selected by G and $\epsilon=\|e\|_{C^2}$.

1. In the first case $\widehat g(k)=0$ for $|k|\le2$, $\|g\|_{C^5}\le\delta_0$, and $\epsilon\le c q^2|\widehat g(q)|\le c\delta_0/q^3$ by the maximizing property.
2. In the second $g=(b/q^2)\cos(qa+\varphi)$, $0<|b|\le b_0$ and $\epsilon\le b_0|b|=2b_0 q^2|\widehat g(q)|$. Drop the additional restriction $q\|e\|_{C^1}\le b_0$.

Both imply $\|H-1\|_\infty\le.053$ and
$$
 \epsilon\le q^2|\widehat H(q)|/9                               \tag{1}
$$
since $q^2|\widehat e(q)|\le\epsilon$ and $\epsilon\le q^2|\widehat g(q)|/10$.

Write $E=|L^T\nu(a)|$, $\nu(a)=(\cos a,\sin a)$, $\theta=\arg(L^T\nu(a))$ for an invertible linear part $L$. With translation $v$,
$$
 H=E+v\cdot\nu+R,\qquad R=E(h_n(\theta)-1).
$$
Taking half-widths cancels the translation and multiplies $E$ by a factor within $2n^{-9/2}$ of one. Thus $D=\|E-1\|_\infty\le .06$ for large $n$. Both singular values of $L$ lie in $[1-D,1+D]$, giving $\|R\|_\infty=O(n^{-9/2})$ and $\|R\|_{C^2}=O(n^{-5/2})$ uniformly, using $\theta'=\det L/E^2$.

Only frequencies $0,\pm2$ occur in $E^2$. At each of these $|\widehat{E-1}(k)|\le\epsilon+\|R\|_\infty$. Expanding $E^2-1=2(E-1)+(E-1)^2$ gives
$$
 (2-D)D\le6(\epsilon+\|R\|_\infty)+3D^2,\qquad
 D\le4(\epsilon+\|R\|_\infty).
$$
The squared singular values differ by at most $4D$, so $\|(E^2)'\|_\infty\le4D$ and $\|(E^2)''\|_\infty\le8D$. Consequently $\|E'\|_\infty\le3D$ and $\|E''\|_\infty\le5D$. At every $k\ge3$ the expansion gives
$$
 k^2|\widehat E(k)|\le\|E'\|_\infty^2+D\|E''\|_\infty\le14D^2 .
$$
Using (1), $D\le(56/9)D^2+O(n^{-5/2})$. Since $D\le.06$, we get $D=O(n^{-5/2})$.

By polar decomposition $\theta$ differs from $\theta_0(a)=\pm a+\alpha$ by $O(D)$ uniformly for some constant $\alpha$, choosing compatible lifts. The same holds for the first and second derivatives by the formula for $\theta'$. Thus
$$
 \|R-(h_n(\theta_0)-1)\|_{C^2}=O(n^{-9/2}n^3 D)=o(n^{-5/2}).
$$
Two derivatives cost at most two powers of the frequency and the change of phase one more. Therefore uniformly for $k\ge3$,
$$
 k^2|\widehat H(k)|=
 \begin{cases}
 (1/2+o(1))n^{-5/2}& k=n,n+1,\\
 o(n^{-5/2})&\text{otherwise}.
 \end{cases}
$$
Equation (1) forces $\epsilon\le(1/18+o(1))n^{-5/2}$. In the first case $k^2|\widehat g(k)|\le\delta_0/k^3$ at both high frequencies. In the second case $g$ misses at least one of them. Either way, at one such frequency $\epsilon\ge k^2|\widehat e(k)|\ge(1/2-o(1))n^{-5/2}$, a contradiction.
