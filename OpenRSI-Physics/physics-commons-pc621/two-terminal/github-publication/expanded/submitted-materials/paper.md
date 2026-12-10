# Conditional total positivity of nonlocal pair observables in a two-terminal rotor network

Yohtaro Soga · Independent researcher

### Result and model

Consider equilibrium unit spins in dimension $n\ge3$ with uniform single-spin reference measure and finite ferromagnetic dot-product interactions at zero field. Choose two different sites carrying spins $x,y$ in any finite background graph. Add $d\ge1$ disjoint pairs of new sites carrying spins $u_j,v_j$. The only interactions involving these new sites are

$$
 (a_jx+b_jy)\cdot(p_j u_j+q_j v_j),\qquad a_j,b_j,p_j,q_j>0,
$$

in the log Gibbs weight, summed over $j$. This requires the two attachment profiles *within each pair* to be proportional. Their ratios may differ across pairs. Write $T=x\cdot y$ and $S_j=u_j\cdot v_j$. Each $S_j$ measures an unjoined pair. The four-satellite graph without background edges is $K_{2,4}$.

For any nonzero exponent vectors $r,s\in\mathbb N_0^d$,
$$
 \operatorname{Cov}\left(\prod_j S_j^{r_j},\prod_j S_j^{s_j}\right)>0 .
 \tag{1}
$$
The same pair can occur in both products. We prove a stronger law for two distinct pair readings. After fixing the others or integrating them out, their joint density has strictly positive minors of every order. Formula (4) gives a lower bound with optimal coefficient under simultaneous weak scaling of the two observed pairs. A four-spin ferromagnet with nonproportional attachments violates even order-two total positivity for the terminal and satellite readings. The unrestricted PC-621 conjecture remains open.

### Exact one-dimensional reduction

Let $w_n$ be the probability law of the dot product of two independent uniform spins. It has density proportional to $(1-z^2)^{(n-3)/2}$ on $(-1,1)$. Write
$$
 H(z)=\sum_{i\ge0} c_i z^i,\quad c_i=[4^i i!(n/2)_i]^{-1},\quad U_j(t)=a_j^2+b_j^2+2a_jb_jt,\quad V_j(z)=p_j^2+q_j^2+2p_jq_j z .
$$
Here $(v)_i$ denotes the rising factorial. If a uniform unit vector $e$ is projected onto a fixed axis, its odd moments vanish and its even moments of order $2i$ equal $(1/2)_i/(n/2)_i$ by beta integration. Thus the angular average of $e^{h e_1}$ is $H(h^2)$. Under the independent site reference, conditional on $S_j=z$, the vector $p_j u_j+q_j v_j$ has length $\sqrt{V_j(z)}$ and uniform direction by common rotation invariance. The zero-vector endpoint follows by continuity.

Let $\rho$ be the law of $T$ in the background alone. The joint law of $T,S_1,\ldots,S_d$ is proportional to
$$
 \rho(dt)\prod_j H(U_j(t)V_j(z_j))\,w_n(dz_j). \tag{2}
$$
All normalizers are finite and positive. The proof uses only the pushforward law $\rho$, so the formula also holds with a general positive finite terminal measure. In the physical model the finite Gibbs weight is bounded above and below by positive constants on the compact spin space. Consequently $\rho$ has full support on $[-1,1]$.

### Density minors and the optimal constant

Consider readings 1 and 2. Starting from $\rho$, multiply by the factors $H(U_j(t)V_j(z_j))$ for conditioned readings $j>2$, or by their integrals against $w_n(dz_j)$ for marginalized ones. Denote the resulting finite measure by $\mu$. Formula (2) gives the following unnormalized density relative to $w_n(ds)w_n(dz)$:
$$
 G(s,z)=\int H(U_1(t)V_1(s)) H(U_2(t)V_2(z))\,d\mu(t). \tag{3}
$$
To obtain minors for the probability density, divide the order-$k$ minors below by $(\iint G\,dw_n\,dw_n)^k$. For increasing tuples $s_1<\cdots<s_k, z_1<\cdots<z_k$ in $(-1,1)$, put $\Delta(s)=\prod_{i<j}(s_j-s_i)$, $M=k(k-1)/2$ and $C_k=\prod_{i=0}^{k-1}c_i$. With $U'_j=2a_jb_j$, $V'_j=2p_j q_j$,
$$
 \det[G(s_i,z_j)]_{i,j=1}^{k}\ \ge C_k^2 (U'_1 V'_1 U'_2 V'_2)^M\Delta(s)\Delta(z)
 \det\left[\int t^{i+j}d\mu(t)\right]_{0\le i,j< k}. \tag{4}
$$
The last determinant is positive exactly when the support of $\mu$ has at least $k$ points. If it has fewer points, (3) has rank below $k$.

Indeed, expanding any finite truncation of $H(XY)$ by Cauchy–Binet yields a sum over increasing $k$-tuples of powers of products of two generalized Vandermonde determinants and their positive coefficients. Every such alternant at ordered nonnegative arguments is nonnegative, by the Schur-polynomial expansion of the alternant divided by the ordinary Vandermonde. Keeping the powers $0,\ldots,k-1$ gives $C_k\Delta(X)\Delta(Y)$. Uniform convergence on compact sets permits passage to $H$. The continuous Cauchy–Binet formula for (3) now integrates the product of the two channel determinants over ordered $t_1<\cdots<t_k$. Applying the bound to each and using the affine slopes leaves the integral of $\Delta(t)^2$, exactly the moment determinant in (4). For a general finite measure, ties contribute zero. Positivity of this Gram determinant follows from the zero count of a nonzero polynomial of degree below $k$.

Fix all other data with positive moment determinant. Scale $p_j,q_j$ by $\varepsilon$ for $j=1,2$. In a channel determinant the contribution of powers $0,\ldots,k-1$ is of order $\varepsilon^{2M}$; every other tuple has total degree at least $M+1$. Absolute convergence of the power series on compact sets gives a uniform $O(\varepsilon^{2M+2})$ remainder, for example by bounding the nonnegative tail at $\varepsilon=1$ on ordered tuples. In the composed minor the ratio to the positive right side therefore tends to one as $\varepsilon\downarrow0$. This proves the asserted optimal coefficient.

### Why ordinary powers, including even powers, satisfy (1)

Write $V(s)=A+Bs$, $B>0, A\ge B$, for one channel. Conditional on $T=t$, its order-$p$ moment is the mean of $m_{p,k}=\int s^p V(s)^k dw_n/\int V(s)^k dw_n$ under weights proportional to $c_k U(t)^k\int V^k dw_n$. We check that $m_{p,k}$ is nonnegative and nondecreasing in $k$. For any even base measure $w_n$ tilted by a positive increasing function $L$, condition on $|s|=h$. The conditional sign has mean $D(h)=[L(h)-L(-h)]/[L(h)+L(-h)]$, nonnegative and increasing. Thus the conditional moment of a power $p$ is $h^p$ for $p$ even and $h^p D(h)$ for $p$ odd. All are nonnegative and increasing in $h$. Conditional covariance of two powers at fixed $h$ vanishes if either power is even, and otherwise is $h^{p+q}(1-D(h)^2)\ge0$. The law of total covariance then gives nonnegative covariance for every pair of powers. The same reasoning includes constant $L$ and endpoint zeros by restriction to the interior.

Apply this to $L=V^k$. Reweighting by $V$ shows $m_{p,k+1}-m_{p,k}=B\operatorname{Cov}_{k}(s^p,s)/\mathbb E_k V\ge0$. For $p>0,k\ge1$, both conditional means are strictly increasing on $0<h<1$, so the difference is strictly positive. Increasing $U>0$ strictly increases the mean of $m_{p,k}$, since the weights are tilted by a strictly increasing geometric factor in $k$. It follows that the one-reading moment is strictly positive and strictly increasing in $t\in(-1,1)$ when $p>0$.

At fixed $t$, readings are independent by (2) and every one-reading density is tilted by the increasing function $L(s)=H(U(t)V(s))$. The positive one-variable moments and their nonnegative covariances imply that the conditional covariance of the two products in (1) is nonnegative. Each nonconstant product has strictly increasing, positive conditional mean. Their covariance under the posterior law of $T$ is strictly positive, by the independent-copy covariance identity and full support. This proof still applies when readings outside the supports of both exponent vectors are fixed. If either product is constant its covariance is zero.

### A failure of order-two total positivity after changing the attachment ratios

Take dimension three and the four-spin graph with fields $600x+200y$ and $400x+200y$ on its two satellite spins. Let $S$ be their dot product. Conditional on $T=t$, their means point along the two fields and have lengths $A(h)=\coth h-1/h$, obtained by differentiating $\log(\sinh(h)/h)$. At $t=-1$ their directions coincide, so the continuous extension of the conditional mean is greater than $(1-1/400)(1-1/200)>7/\sqrt{50}$. At $t=0$ the field directions have cosine $7/\sqrt{50}$, and both mean lengths are below one. By continuity an interior $t_1<0$ has larger conditional mean than $t=0$. A TP2 joint density of $T,S$ would give monotone likelihood ratios and hence a nondecreasing conditional mean of $S$. This proves failure of that strengthened property. It concerns the terminal–satellite density and leaves the unconditional Griffiths covariance for these couplings undecided.

### Relation to the target

The scalar-product monomials in (1) are partial instances of Simon's invariant second Griffiths problem and of PC-621. Soga established inequalities on decorated trees, Pirinen proved a two-edge-cut result for two bond energies, and Titov studied powers of observed edges on cactus graphs. Formula (4) concerns the joint law of satellite-pair readings across a common pair of terminals. [Soga, #143](https://github.com/OpenRSI-Foundation/physics-commons/issues/143), [Pirinen, #259](https://github.com/OpenRSI-Foundation/physics-commons/issues/259), [Titov, #371](https://github.com/OpenRSI-Foundation/physics-commons/issues/371).

The attachment and observation constraints are essential to this proof. The full general-graph Lean milestone is open. The [source comparison](sources.md) details overlap and limitations. The [reproduction program](check.py) exercises the transfer, the determinant bound and its sharp limit.
