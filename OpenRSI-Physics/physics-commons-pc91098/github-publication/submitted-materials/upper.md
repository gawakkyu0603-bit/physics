# A strip certificate below 13/4 for PC-91098

An independent numerical refinement of the strip argument of [Zhang and Cui, §§3–4](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex) gives
$$
 \Xi<3.249981 .
$$
It uses only the upper-bound reduction in §1 of solution.md. It is independent of the recovery theorem.

Let $n=31$, $u=1631/2000$ and take the integers $b_j$ in the list B in upper.py, indexed from $1$ to $n-1$. On $0<\operatorname{Re}z<\pi/2$ use
$$
 L=\sum_{j=1}^{n-1} b_j\sin(ju/n),\qquad
 t(z)=\frac{i}{L}\sum_{j=1}^{n-1} b_j\sin(jz/n).
$$
The code checks $L\ne0$. Then $t(u)=i$ and the left boundary maps to the real line. For any feasible $v$ in (2) of solution.md the subharmonic composition $v(t(z))$ is at most $-\xi$ on the left and at most the even function $H(t(\pi/2+is))$ on the right, with $s=\operatorname{Im}z$. Injectivity is unnecessary. Both the interior upper bound and the right data grow at most as $O(e^{2(n-1)|s|/n})$. This exponent is strictly below $2$.

The strip Poisson kernel for the right side at $u$ is $\sin(2u)/[\pi(\cosh(2s)+\cos(2u))]$, with total mass $2u/\pi$, by the map $z\mapsto e^{2iz}$. The Poisson extension of the two majorants converges and is bounded below by $-\xi$. To compare on finite rectangles first add $\varepsilon\cos(\lambda(\operatorname{Re}z-\pi/4))\cosh(\lambda s)$ to the extension, with $2(n-1)/n<\lambda<2$. This positive harmonic function dominates at the ends. Send the rectangle height to infinity and then $\varepsilon$ to zero. Using $v(t(u))=0$ gives
$$
 \xi\le\frac{2\sin(2u)}{\pi-2u}\int_0^\infty
 \frac{H(t(\pi/2+is))}{\cosh(2s)+\cos(2u)}\,ds.
$$

For a finite integral with no numerical tail truncation put $r=e^{-s/n}$, $d=r^{2n-2}$, and write $r^{n-1}t(\pi/2+is)=-X+iY$. Then
$$
\begin{aligned}
 X&=\sum_j\frac{b_j\cos(j\pi/(2n))}{2L}(r^{n-1-j}-r^{n-1+j}),\\
 Y&=\sum_j\frac{b_j\sin(j\pi/(2n))}{2L}(r^{n-1-j}+r^{n-1+j}),\\
 M&=\sqrt{(d+X^2-Y^2)^2+4X^2Y^2},\\
 D&=\sqrt{Y^2\left(4X^2+\frac{2Md}{d+X^2+Y^2+M}\right)}.
\end{aligned}
$$
In fact $M=d|1+t^2|$ and $D=dH(t)$ by (3) of solution.md. At $r=0$ the coefficient $b_{n-1}$ gives $X^2+Y^2>0$, so the scaled formulas are continuous through the endpoint. The upper bound becomes
$$
 \frac{4n\sin(2u)}{\pi-2u}\int_0^1
 \frac{rD}{1+2\cos(2u)r^{2n}+r^{4n}}\,dr .
$$

Run `python upper.py` with Python 3 and python-flint 0.9.0. The program uses 144-bit ball arithmetic, translating the two polynomials to the centers of 16 equal integration intervals. All square roots use the nonnegative determination on the real interval. Both forward the analyticity flag in the complex ball integration callback, so a disk crossing a branch cut cannot be used as an analytic quadrature domain. Polynomial operations and division require no branch choice. The tolerance requests affect the effort of quadrature. The final comparison uses the returned enclosure.

The observed enclosure was $[3.24998088394\pm5.07\cdot10^{-12}]+i[0\pm7.16\cdot10^{-14}]$. In particular the strict rational upper bound holds and excludes $13/4$. The trial coefficients came from numerically minimizing the strip integral in a sine basis after orthogonalization on a quadrature grid. The certificate uses only the displayed curve with its fixed integer coefficients.
