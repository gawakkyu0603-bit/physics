# Four measurement entropies at a prescribed spectrum

Use the four column measurements $I,F,J,K$ and five unit phases $\omega=(a,b,c,d,e)$ in [the companion proof](proof.md). All logarithms here have base two. Write $\mathcal H$ for the sum of their four Shannon entropies in bits. Fix arbitrary eigenvalues $s_1\ge s_2\ge s_3\ge s_4\ge0$, with sum one. Define
$$
 Q(\omega,s)=\min_{\rho: \,\mathrm{spec}(\rho)=s}\mathcal H(\rho).
$$
Here both the phases and the eigenvalues can vary, and the minimization is only over the eigenvectors. The spectrum can have any multiplicities.

The four-bit bound and pure equality list are in *Seven Bits*, [Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex#L65-L140) and [Chinese Section 20](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/more.typ). [Shen, #16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) gives an equality test for density matrices. [Cao, #16068](https://github.com/OpenRSI-Foundation/physics-commons/issues/16068) obtains the sharp leading gap for the unrestricted minimum as the phases approach equality, using leakage from supports. That minimum is attained on pure states. Here we use support leakage with a spectral constraint, including the cost that persists exactly at those phases when the state is mixed. The proof uses the quadratic estimate in the companion proof. We claim no priority for the original bound, the equality classification or the unconstrained leading phase term.

## 1. A finite spectral formula

Choose nonempty subsets $E_B$ of the four outcomes in each measurement, subject to $\prod_B |E_B|=16$. There are 3,120 choices. For each choice put
$$
 G_E=\sum_B (I_4-P_{B,E_B}),\qquad
 P_{B,E_B}=\sum_{j\in E_B} |B_j\rangle\langle B_j|.
$$
Write $\lambda_1(E)\le\cdots\le\lambda_4(E)$ for the eigenvalues of $G_E$. The comparison variable is
$$
 u(\omega,s)=\min_E\sum_{i=1}^4 s_i\lambda_i(E),\qquad
 f(x)=x\log_2(1/x),\quad f(0)=0.
$$

**Theorem.** Uniformly over phases and spectra as $u\downarrow0$,
$$
 4+f(u)-10u\ \le\ Q(\omega,s)\ \le\ 4+f(u)+6u.             \tag{1}
$$
The upper bound holds for $0\le u\le 1/2$. The lower bound holds for all sufficiently small $u$ with a uniform, unspecified threshold. In particular, if an eigenbasis is obtained by pairing the ordered eigenvalues with a minimizing $G_E$, its entropy sum is within $16u$ of the minimum in this regime. This description requires only matrices of size four even at intersections of equality conditions.

**Proof.** For fixed $E$, minimization of $L=\mathrm{tr}(\rho G_E)$ gives the displayed scalar product. Indeed the matrix of squared overlaps between eigenbases is doubly stochastic, so the rearrangement inequality and the convex decomposition into permutations prove the claim. Pairing in reverse order of size realizes it.

For any state and choice $E$, let $l_B$ be the probability outside $E_B$, so $L=\sum_B l_B$. For $L\le1/2$, condition the outcomes on being inside the selected sets, obtaining probability vectors $v_B$ padded with zeros. In the binary entropy decomposition distinguishing inside from outside, the sum of the four binary entropies lies between $f(L)$ and
$$
 f(L)+L(\log_2 4+\log_2 \mathrm e).
$$
Indeed $\sum_B f(l_B)=f(L)+L H((l_B/L)_B)$ for positive $L$, and $0\le f(1-l_B)\le l_B\log_2\mathrm e$. The entropy inside is at most $\log_2 |E_B|$ and that outside is at most two. Hence $\mathcal H\le 4+f(L)+6L$.

For the reverse inequality use the quadratic functional $Q_2$ in the companion proof. On the probability simplex it is Lipschitz with constant four in the sum norm. The term $4w(1-w)$ changes by at most twice the sum norm because the change in the mass of a pair is at most half that norm. The sum of the two terms $4xy/(x+y)$ changes by at most twice the sum norm because all four partial derivatives are in $[0,4]$ and the increment has coordinate sum zero. The estimates extend to the boundary by continuity. Conditioning changes each vector by $2l_B$ in sum norm. Therefore
$$
 \sum_B H(v_B)\ \ge\ \sum_B Q_2(v_B)\ \ge\ 4-8L .
$$
The factors $1-l_B$ in front of these entropies lose at most $2L$. We obtain
$$
 \mathcal H(\rho)\ge 4+f(L)-10L.                             \tag{2}
$$

Choose a minimizer of $Q$ and among all $E$ minimize its leakage, calling the result $L_*$. Clearly $L_*\ge u$. As $u\to0$, the upper bound forces the minimizing entropy sum to tend to four. Then $L_*\to0$ uniformly. Otherwise compactness gives a limiting phase tuple and equality state with positive minimum leakage. This contradicts the equality classification in the companion proof, since every equality distribution is uniform on its support with the four sizes multiplying to 16. The minimum of finitely many leakage functions is continuous. Since $f(x)-10x$ increases in a neighborhood of zero, (2) gives (1). At $u=0$ the upper bound and four-bit theorem give exact equality.

## 2. Three ways in which a mixed state leaves equality

Fix phases at which the unrestricted minimum is four. Write $x=1-s_1$. For all sufficiently small $x$, the following table gives $u$ exactly. Use the least listed expression if several types occur. The types refer to the four rows of the ray table in Section 4 of the companion proof.

|Equality ray available|Eigenvalues of the leakage matrix|Cost|
|---|---|---|
|Vertex|$0,2,2,2$|$2x$|
|Row or edge midpoint|$0,2,3,3$|$2x+s_3+s_4$|
|Purely imaginary case|$0,2,2,3$|$2x+s_4$|

In particular two states of the same leading eigenvalue can incur different leading costs after optimizing their eigenvectors. For $a=b=c=d=e=i$, spectra $(1-x,x,0,0)$ and $(1-x,x/3,x/3,x/3)$ give respective leading terms $2x\log_2(1/x)$ and $(7/3)x\log_2(1/x)$ above four.

To prove the table, every choice with positive lowest eigenvalue is eventually irrelevant for these fixed phases. A null vector for $G_E$ must achieve equality since its entropy sum is at most four. The vector uses every selected outcome and is uniform on each support. Thus all possible null cases are obtained from the ray table.

The spectral data in this table also follow immediately from the support sizes and [Cao, Section 4, equation (11)](https://github.com/gitchw/physics-commons-contributions/blob/bafeea1f4b1666c656efad54eb7bcb38b8837c93/pc91617/proof.md). The quadratic identity there gives eigenvalues two or three off the ray, and the trace fixes their multiplicities. We use them for the spectrum-constrained minimum and include a direct check.

For a vertex the two singleton supports coincide as lines and the other two measurements have full support. This gives the first spectrum. At a midpoint the two $J,K$ support planes coincide with the coordinate plane of its two vertices. Each of the other two support planes meets that plane on the given ray. Indeed the trace of the product of the two projections is one, since $I,F$ are each unbiased to the vertex basis. The trace of the product of the $I,F$ support projections is also one by mutual unbiasedness. After removing the common ray the three remaining lines are pairwise orthogonal. Counting the common coordinate plane twice gives the second spectrum.

In the imaginary case $I$ has full support and $F$ has singleton support. Each of $J,K$ selects a plane spanned by the two restrictions of the ray to the corresponding matching edges. Its additional line is generated by changing the sign on one edge. The two additional lines are orthogonal because all vertex masses are $1/4$ and the two matchings cross. This proves the last row. Consequently the leading coefficient in (1) can depend on how the small eigenvalues split, a dependence not visible in a phase-only minimum.
