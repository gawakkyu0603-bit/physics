# A rectangular example with intersecting flat and quartic directions

Use the following Hilbert–Schmidt orthonormal family in the complex $2$ by $6$ matrices:
$$
\begin{aligned}
 X&=(2E_{11}+E_{22})/\sqrt5,& B&=(2E_{13}+E_{24})/\sqrt5,\\
 Y&=(\sqrt3 E_{12}+\sqrt2 E_{25})/\sqrt5,&
 Z&=(7E_{14}+E_{15})/10+E_{26}/\sqrt2 .
\end{aligned}
$$
Let $K$ be its complex span. For every $1<p=2\alpha<2$ the **entire** minimum set on the unit sphere is the unit sphere of $\operatorname{span}(X,B)$. The growth transverse to that family at $X$ along $Y$ is quartic. There is no nontrivial splitting of $K$ into two subspaces with mutually vanishing output cross terms.

Indeed, for $D=uX+vB+yY+zZ$ put $U=|u|^2+|v|^2$, $T=|y|^2+|z|^2$ and
$$
 C=\tfrac35 |y|^2+\tfrac12 |z|^2,\qquad
 A=\tfrac{\sqrt3}{5}y\bar u+\tfrac7{10\sqrt5}z\bar v,\qquad
 E=\tfrac1{10}\sqrt{\tfrac25}\,z\bar y .
$$
The diagonal entries of $DD^*$ are $4U/5+C$ and $U/5+T-C$, and the upper off-diagonal is $A+E$. By Cauchy–Schwarz, $|A|^2\le UC/5$. Thus before subtracting $2\operatorname{Re}(A\bar E)+|E|^2$ we have
$$
\begin{aligned}
 &(4U/5+C)(U/5+T-C)-|A|^2-\tfrac4{25}(U+T)^2\\
 &\hspace{1em}\ge \tfrac45 U\big((T-C)-\tfrac25 T\big)
                  + C(T-C)-\tfrac4{25}T^2
 \ge \tfrac2{25}(U|z|^2+T^2).
\end{aligned}
$$
The last inequality uses $T/2\le C\le 3T/5$. Also
$$
 2|A|\,|E|+|E|^2
 \le \tfrac{\sqrt2}{50}(U|z|^2+T^2)+\tfrac1{250}T^2
 \le \tfrac1{25}(U|z|^2+T^2),
$$
by $C\le T$, $|y|\le\sqrt T$ and $2\sqrt U|z|T\le U|z|^2+T^2$. Consequently
$$
         \det DD^*\ \ge\ \tfrac4{25}\|D\|^4+
                  \tfrac1{25}(U|z|^2+T^2) .                       \tag{1}
$$
On trace-one positive two by two matrices the sum of the $\alpha$ powers of the eigenvalues increases strictly with the determinant for $0<\alpha<1$. Equality with the minimum in (1) on the unit sphere holds just for $T=0$. Along $(X+tY)/\sqrt{1+|t|^2}$ the normalized determinant is exactly
$$
                    \frac4{25}+\frac{2|t|^4}{25(1+|t|^2)^2}.
$$
The derivative of the power sum as a function of the determinant at $4/25$ is strictly positive and finite, giving the stated fourth-order growth.

To check the assertion on splittings, suppose $K=K'\oplus K''$ with $RS^*=0$ for $R\in K'$, $S\in K''$. This is automatically an orthogonal sum. Its projection onto $K'$ commutes with every operator $Q(M)$ on $K$ defined by $\langle S,Q(M)R\rangle=\operatorname{Tr}MRS^*$. In the displayed basis $Q(E_{11})$ for the two by two output matrix unit has diagonal $4/5,4/5,3/5,1/2$ and no off-diagonal entries. Therefore $Y,Z$ must each belong to one summand. They must belong to the same one since $YZ^*\ne0$. Any vector in the other summand now has form $uX+vB$, and vanishing cross products with $Y,Z$ force $u=v=0$ successively. This proves the assertion.

By the rectangular theorem in proof.md, $X\otimes X$ is a local minimum on the tensor square. Zero rows may be appended to make square singular representatives. The mixed direction $B\otimes B$ is flat because $XB^*=0$ and $XX^*=BB^*$. Thus strict positivity on all mixed directions fails in this example, and even transverse to the flat family the factor lacks a quadratic lower bound. In particular equality of the output matrices along a copy line does not force vanishing matrix products with the remaining directions.
