# A second-order fidelity law when Bob must recover an orthogonal label

Use (1) of [the one-shot theorem](half.md). Assume further that the target conditional on $x$ is one basis vector $|y_x\rangle$, with different $x$ giving orthogonal vectors. We keep the input side information $B$ and the purifying system $A$. We must recover the **pure** target. In particular, a classical guess followed by dephasing would not suffice.

All logarithms are binary. Let $(X,B)$ be distributed according to $p_xp(b|x)$ from (1), with $B$ here denoting Bob's basis label. On the support define
$$
 J=-\log p(X|B),\qquad W(t)=\mathbb E_X\sqrt{\Pr[J\le t\mid X]} .
$$
The square root is inside the expectation. At every integer budget $m\ge0$ and every $\gamma>0$,
$$
 W(m)\ \le\ \sqrt{f_{\rm EA}(m)}
 \ \le\ \sqrt{f_{\rm NS}(m)}
 \ \le\ W(m+\gamma)+2^{-\gamma/2}.                       \tag{W1}
$$

## Proof of the sandwich

Given $b$, list all $x$ with $p(x|b)\ge2^{-m}$. There are at most $M=2^m$. Fix an ordering and pad to $M$ with arbitrary valid labels, including for empty lists. In the input purification of [Section 1](half.md) Alice knows $x,b$ coherently. She copies the index of $x$ in this list coherently to Bob with $m$ classical bits, using index one if the label is absent. Bob can prepare the corresponding target basis vector controlled by $b$ and the index. He keeps only the target register $Y$ and teleports every auxiliary register, including a copy of the output label, to Alice. These operations are those of Section 3 in the one-shot proof. Alice retains $x,b$ and a purification, so the Uhlmann step there yields root fidelity at least $W(m)$.

For the upper bound take any NS protocol and the compressed effect $L_x$ for the single label $y_x$ in Section 1. Thus $L_x\le I$ and $L_x\le M\,\mathrm{diag}_b T(y_x|b)$, with $\sum_x T(y_x|b)\le1$. Split the vector with entries $\sqrt{p(b|x)}$ into the coordinates with $J(x,b)\le t$ and the rest. Use the triangle inequality after applying $\sqrt{L_x}$, bounding the first part by its original norm and the second by the diagonal comparison. Equation (3) of the one-shot proof gives
$$
 \sqrt f\le W(t)+\sum_x p_x\sqrt{M\sum_{b:J(x,b)>t} p(b|x)T(y_x|b)}.
$$
The square of the last term is at most $M\sum_b p(b)\sum_{x:J(x,b)>t}p(x|b)T(y_x|b)\le M2^{-t}$ by Jensen's inequality. Taking $t=m+\gamma$ proves (W1).

## Independent copies

Write
$$
 h=\mathbb E J,\quad a(x)=\mathbb E[J\mid X=x],\quad
 u=\mathrm{Var}(a(X)),\qquad v=\mathbb E\,\mathrm{Var}(J\mid X).
$$
If $u+v>0$ and $m_n=nh+s\sqrt n+o(\sqrt n)$ are integer budgets, **both squared fidelities** for $n$ copies tend to
$$
 \left(\mathbb E_{Z\sim N(0,u)}\sqrt{\Phi((s-Z)/\sqrt v)}\right)^2 .   \tag{W2}
$$
Here $\Phi$ is the standard normal distribution function, $Z=0$ for $u=0$, and for $v=0$ use $\mathbf 1_{\{Z\le s\}}$ in place of the inner distribution function.

Indeed, use (W1) with $\gamma=n^{1/4}$ and $J_n=\sum_i J_i$. Both thresholds have the same normalized displacement $s+o(1)$. Given $X^n$, the summands are independent, with total mean $\sum_i a(X_i)$ and variance $n v_n$ where $v_n$ is the empirical average of the conditional variances. For $v>0$, $v_n\to v$ in probability. On $v_n\ge v/2$ the conditional Berry–Esseen error is $O(n^{-1/2})$ uniformly, since the alphabet and hence the supported values of $J$ are finite. The error after a square root tends uniformly to zero by $|\sqrt a-\sqrt b|\le\sqrt{|a-b|}$. The remaining event has vanishing probability. The ordinary central limit theorem applied to the conditional means and convergence of $v_n$ give (W2) by bounded continuous convergence in distribution. If $v=0$, the conditional event is deterministic, so its square root is the same indicator. The ordinary central limit theorem with $u>0$ then gives the stated convention. No critical-window assertion is needed here when both variances vanish.

If $u=v=0$, then $p(x|b)$ is uniform on a set of the same cardinality $k$ for each supported $b$. The exact squared fidelity for both models is $\min(1,M/k)$ at one use and $\min(1,M/k^n)$ at block length $n$. Indeed the diagonal bound alone, followed by Jensen as in (W1), gives $f\le M/k$. For $M<k$ prepare a uniform subset of $M$ labels from this conditional support coherently, controlled by $b$, and supply Alice with a coherent copy by backward teleportation. The probability of including the true label is $M/k$ for every supported pair. The same index protocol and Uhlmann step attain the bound. For $M\ge k$ use the entire support. The argument tensorizes with support size $k^n$.

## Example with entangled output basis

Let $X$ be uniform on a finite abelian group, $B=X+N$ with independent noise law $P$, and assume compatible orthogonal output vectors. Then $J=-\log P(N)$ is independent of $X$, giving $u=0$. The limit is $\Phi(s/\sqrt v)$ for $v>0$. This is the usual fixed-length source coding window for the noise, now with coherent recovery and a matching NS converse. For the classical background see [Hayashi](https://arxiv.org/abs/cs/0503089).

For a qubit example take $1/2<a<1$ and the pure state
$$
 2^{-1/2}\sum_{x=0}^1 |x\rangle_R|x\rangle_A|\phi_x\rangle_{BC},
 \quad |\phi_0\rangle=\sqrt a|00\rangle+\sqrt{1-a}|11\rangle,
 \quad |\phi_1\rangle=\sqrt{1-a}|00\rangle-\sqrt a|11\rangle.
$$
The two vectors are orthogonal. Tracing out $C$ gives the binary noise law $(a,1-a)$ conditional on the flag, with the probabilities interchanged when $x=1$. Both $A$ and $B$ are nontrivial, $R$ and $B$ are correlated, and the output basis vectors on $BC$ are entangled.

In this additive case there is also a simple finite bound. Let $S$ be the mass of the $M$ largest noise probabilities (including all if fewer), and $q$ the next probability or zero. Send the coherent index in the list of the $M$ most likely noises conditional on $b$, with ties broken by a fixed ordering of noises. The conditional success probability is at least $S$ for every $x$. Splitting as in (W1) at that list instead of a threshold gives
$$
 S\le f_{\rm EA}\le f_{\rm NS}\le(\sqrt S+\sqrt{Mq})^2\le 4S .
$$
For independent copies with $m=\lfloor nr\rfloor$ the common exponent is therefore
$$
 \min_{\nu:\,\mathrm{supp}(\nu)\subseteq\mathrm{supp}(P)}
 \left\{D(\nu\Vert P)+[H(\nu)-r]_+\right\}.
$$
For each noise type $\nu$ all words have probability $2^{-n(H(\nu)+D(\nu\Vert P))}$. One can take the smaller of $M$ and the type size from that class alone. Summing the same bound over classes gives an upper bound for $S$. The type size lies between $2^{nH(\nu)}/(n+1)^{|\mathrm{supp}(P)|}$ and $2^{nH(\nu)}$, and the number of types is polynomial. Density of types and continuity on the supported simplex finish the calculation. This last step uses ordinary classical source coding. The operational comparison above is the ingredient for transfer to redistribution.
