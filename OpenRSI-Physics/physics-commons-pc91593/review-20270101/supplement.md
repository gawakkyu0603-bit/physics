# A uniform remainder for coherent recovery and the role of the two variances

Yohtaro Soga (Independent researcher) · Supplement to [#16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) for [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778)

## 1. Prior work and precise scope

I omitted an important reference in the original discussion of (W2). For a pure state, [Abdelhadi and Renes, Theorem 11, Eq. (22)](https://arxiv.org/pdf/1905.08268#page=6) give the expansion of the negative partially smoothed conditional min-entropy $-H_{\min}^{\epsilon,P}(A|\dot R)$ with normal quantile $\Phi^{-1}(\sqrt{1-\epsilon^2})$. For Schmidt weights $p_x$, the entropy and its variance here are the mean and variance of $-\log_2 p_X$. With $f=1-\epsilon^2$, inversion gives the squared normal window $\Phi(s/\sqrt u)^2$ for $u>0$. This is the trivial-$B$, $v=0$ endpoint at the entropy level and I withdraw any implication of priority for that endpoint. Here we compare spectra and the expansion, without assuming that the redistributed marginal is itself pure. It assumes no finite-block operational identity between the tasks. For $u=0,v>0$, the usual source coding normal window is also classical, as discussed in the [original note](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/window.md) with a reference to [Hayashi](https://arxiv.org/abs/cs/0503089).

The present refinement uses exactly the finite-alphabet orthogonal-label model of that note, including its purification hypotheses and coherent output. It concerns the transition at fixed target fidelity. For related exponent results and extensions of the input/output classes see [#16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333), [our earlier follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266#issuecomment-8258605783) and [#17070](https://github.com/OpenRSI-Foundation/physics-commons/issues/17070). We make no assertion here of a normal approximation for arbitrary noncommuting inputs or a solution of the original general problem.

## 2. Result

Use independent copies of the joint law of $X,B$ in (W1). On its support write
$$
 J=-\log_2 p(X|B),\quad h=EJ,\quad a(X)=E[J|X],\quad
 u=\mathrm{Var}(a(X)),\qquad v=E\,\mathrm{Var}(J|X).
$$
Suppose $u+v>0$. Write $\Phi,\phi$ for the standard normal CDF and density, and
$$
 G(s)=E_{Z\sim N(0,u)}\sqrt{\Phi((s-Z)/\sqrt v)} .
$$
For $v=0$ replace the inner function by the indicator $Z\le s$, and for $u=0$ use $Z=0$.

**Theorem.** For each of the entanglement-assisted and non-signalling models of (W1), let $f_n(m)$ denote optimal squared fidelity at nonnegative integer forward budget $m$. For the fixed source, uniformly in $m$,
$$
 \sqrt{f_n(m)}=G((m-nh)/\sqrt n)+O(\log(n+1)/\sqrt n).
$$
For each fixed $0<f<1$, the least budget reaching squared fidelity $f$ is
$$
 nh+\sqrt n\, G^{-1}(\sqrt f)+O(\log(n+1)).
$$
The constants may depend on the source, and for inversion also on $f$. At fixed $u+v>0$, for any finite $s$, $G(s)$ is strictly decreasing as $u$ increases from zero to $u+v$.

## 3. A square-root CDF estimate

For independent centered real random variables $Y_i$, $1\le i\le n$, with $\sum E Y_i^2=1$ and $|Y_i|\le D/\sqrt n$, we claim
$$
 \sup_z\left|\sqrt{\Pr[\sum Y_i\le z]}-\sqrt{\Phi(z)}\right|
 \le C_D/\sqrt n.                                                 \tag{1}
$$
The independent-summand Berry–Esseen inequality bounds the CDF error by an absolute constant times $\sum E|Y_i|^3$ at unit total variance. This proves (1) for $z\ge0$ by division by the sum of square roots. For the other tail put $U=-\sum Y_i$ and use natural exponentials and logarithms in this paragraph. Let $K(t)=\log E\exp(tU)$. Under the probability tilt with density $\exp(tU-K(t))$, the terms stay independent and bounded, so $|K'''(t)|\le8D^3/\sqrt n$ by summing their third centered moments. Thus for $0\le x\le L=\sqrt{8\log n}$ and large $n$,
$$
 K(x)=x^2/2+O_D(x^3/\sqrt n),\quad K'(x)=x+O_D(x^2/\sqrt n),\quad
 K''(x)=1+O_D(x/\sqrt n).
$$
At tilt $x$ the total variance stays between $1/2$ and 2. Berry–Esseen applied after recentering and scaling gives distance $O_D(n^{-1/2})$ in CDF to the normal with those tilted moments. Moving its mean and standard deviation to $x$ and 1 costs $O_D((x^2+x)/\sqrt n)$ uniformly by the boundedness of $\phi(y)$ and $y\phi(y)$.

Now
$$
 \Pr[U\ge x]=e^{K(x)-x^2} E_x[e^{-x(U-x)}{\bf1}_{U\ge x}].
$$
The function in the expectation has total variation at most two, including the jump. CDF control also controls left limits, so lattice atoms are permitted. For $N(x,1)$ the expectation equals $I(x)=\int_0^\infty e^{-xy}\phi(y)\,dy=e^{x^2/2}\Phi(-x)$. Integration up to $1/(1+x)$ gives $I(x)\ge e^{-1}\phi(1)/(1+x)$. Relative to that expectation the error is $O_D((1+x)^3/\sqrt n)$. The exponential prefactor relative to $e^{-x^2/2}$ has the same bound since $L^3/\sqrt n\to0$. Hence
$$
 \left|\sqrt{\Pr[U\ge x]}-\sqrt{\Phi(-x)}\right|
 \le C_D(1+x)^3\sqrt{\Phi(-x)}/\sqrt n.
$$
The polynomial times the Gaussian square root is bounded. For $x>L$ use monotonicity of both tails and their bounds at $L$, where $\sqrt{\Phi(-L)}\le n^{-2}$. Increasing the constant for the finitely many small $n$ proves (1).

## 4. Averaging and inversion

Write $J_n=\sum J_i$, $A_n=\sum(a(X_i)-h)/\sqrt n$ and $v_n=n^{-1}\sum\mathrm{Var}(J_i|X_i)$. Put $W_n(t)=E\sqrt{\Pr[J_n\le t\mid X^n]}$. When $v>0$, $\Pr[v_n<v/2]=O(1/n)$ by Chebyshev. On the complementary event, condition on $X^n$ and apply (1) to $(J_i-a(X_i))/\sqrt{nv_n}$. A fixed $D$ suffices by finite support. For $t=nh+s\sqrt n$ the conditional root probability is
$$
 \sqrt{\Phi((s-A_n)/\sqrt{v_n})}+O(n^{-1/2}).
$$
Replacing $v_n$ by $v$ costs $O(n^{-1/2})$ on average since $E|v_n-v|=O(n^{-1/2})$ and the derivative in the variance is uniformly bounded there. Indeed $|y|\phi(y)/\sqrt{\Phi(y)}$ is bounded by the tail estimate for $I$ above. For $u>0$ the resulting function of $A_n$ is monotone with variation at most one, so another Berry–Esseen bound replaces $A_n$ by $N(0,u)$ to the same accuracy. For $u=0$ the shift is identically zero. For $v=0$ the conditional event is deterministic and the ordinary Berry–Esseen estimate for $A_n$ suffices directly. In every case
$$
 \sup_s |W_n(nh+s\sqrt n)-G(s)|=O(n^{-1/2}).
$$
Use the original operational sandwich (W1),
$$
 W_n(m)\le\sqrt{f_{n,\mathrm{EA}}(m)}
 \le\sqrt{f_{n,\mathrm{NS}}(m)}
 \le W_n(m+\gamma)+2^{-\gamma/2}.
$$
Take $\gamma=\log_2(n+1)$. The derivative of $G$ is bounded, continuous and strictly positive at every finite argument, by the same density estimate or the ordinary normal CDF if $v=0$. Its endpoint limits are zero and one. This proves the uniform estimate. At the required quantile, a sufficiently large constant times $\log(n+1)$ bits in either direction dominates the error by the local lower bound on the derivative. Rounding costs one bit, and $h>0$ follows from $J\ge0$ and positive variance. This proves inversion, also if achievability is interpreted via a strict margin above the target.

## 5. Comparing sources of equal total variance

Let $B_t$ here denote a standard Brownian motion, $T=u+v$ and $M_t=\Pr[B_T\le s\mid B_r,\ 0\le r\le t]$. Then $G(s)=E\sqrt{M_u}$. For $0\le t<t'\le T$ the conditional law of $M_{t'}$ given the path to $t$ is nonconstant almost surely. This follows from the independent Gaussian increment and the strictly decreasing conditional CDF as a function of $B_{t'}$ for $t'<T$, or the nontrivial indicator for $t'=T$. Strict conditional Jensen proves the last assertion. In particular, at fixed total variance the mixed squared window is strictly between the two endpoint laws. The deterministic zero-variance law remains as in the original note.

## 6. When the logarithmic order is necessary

There is a directional strengthening if $r=E\,\mathrm{Var}(J|B)>0$, a condition on the reverse conditioning. For fixed $0<f<1$ set $b_n=nh+\sqrt n\,G^{-1}(\sqrt f)$. For either model the least budget $m_n(f)$ satisfies
$$
 b_n-\log_2 n-O(1)\ \le\ m_n(f)\ \le\ b_n-\tfrac12\log_2 n+O(1).
$$
Thus the order of the remainder about the unshifted normal approximation is optimal in this case. We do not determine the coefficient within this interval.

For the classical conditional counting method and logarithmic saving see [Gavalakis and Kontoyiannis, Eq. (28) and Theorem 5.1](https://arxiv.org/pdf/1912.05734#page=15). We apply the count inside the coherent recovery construction with the square root taken conditionally on the input label.

Indeed, outside a set of $B^n$ strings of probability $O(1/n)$, the conditional variance of $J_n$ is at least $nr/2$, by Chebyshev. On each such good string $b$, ordinary Berry–Esseen for the conditional independent summands and a unit-interval normal bound give
$\sup_t\Pr[t-1<J_n\le t\mid b]\le C/\sqrt n$
with fixed $C\ge1$. For the posterior threshold list on that string, summation over the unit intervals ending at $t,t-1,\ldots$ gives
$$
 \#\{x:p(x|b)>0,\ -\log_2 p(x|b)\le t\}
 =E[2^{J_n}{\bf1}_{J_n\le t}\mid b]\le 2C\,2^t/\sqrt n.
$$
Here $x,b$ denote whole strings. Choose $t=m+\tfrac12\log_2 n-\log_2(2C)$. Use this list on the good strings and any permitted list elsewhere, with exactly the coherent indexing and purification of (W1). Removing successes on bad strings costs at most $E_{X^n}\sqrt{\Pr[\mathrm{bad}\mid X^n]}\le\sqrt{\Pr[\mathrm{bad}]}$ in root fidelity. Hence the achieved root fidelity is at least $G((t-nh)/\sqrt n)-O(1/\sqrt n)$. The converse in §4 retains the shift $+\log_2(n+1)$ with error $O(1/\sqrt n)$. Invert these shifted bounds as before. For any fixed central displacement $s$ and $m=\lfloor nh+s\sqrt n\rfloor$, the lower shift gives a strictly positive leading gain of at least $(G'(s)/2+o(1))\log_2(n)/\sqrt n$ over $G((m-nh)/\sqrt n)$.

For a genuinely mixed example, use the two orthogonal target vectors of the original qubit example at $a=3/4$, with input amplitudes changed to $\sqrt{2/3},\sqrt{1/3}$. The posterior probabilities for label zero are $6/7,2/5$ on the two values of $B$. Thus $v,r>0$, and $a(1)-a(0)=\tfrac14\log_2(400/49)>0$ in the conditional-mean notation of §2. Hence $u>0$ too.

## 7. The logarithmic coefficient for deterministic information given the input

Suppose $v=0<u$. Then $J_n=j(X^n)$ almost surely. For a converse denote by $Q_x$ the conditional probability of obtaining the correct orthogonal label on input $x$. Measurement monotonicity of root fidelity gives $\sqrt f\le E_X\sqrt{Q_X}$ (here the labels denote whole strings). The same diagonal comparison used in (W1) gives
$$
 Q_x\le 2^m \sum_b p(b|x) T(y_x|b),\qquad \sum_x T(y_x|b)\le1 .
$$
Multiplying by $p_x2^{j(x)}$ and summing gives $E[2^{J_n}Q_X]\le 2^m$, because $p(x|b)=2^{-j(x)}$ on compatible pairs. Cauchy–Schwarz on $J_n>t$ now gives
$$
 \sqrt f\le \Pr[J_n\le t]+\sqrt{2^m E[2^{-J_n}{\bf1}_{J_n>t}]}.
$$
The last expectation is at most $C'2^{-t}/\sqrt n$ by unit shells and ordinary Berry–Esseen, since $u>0$. At $t=m+\tfrac12\log_2 n$ the square root term is $O(n^{-1/2})$. For $r>0$ this matches §6 up to bounded cost:
$$
 m_n(f)=b_n-\tfrac12\log_2 n+O(1).
$$
For related prior entropy bounds see also [Abdelhadi and Renes, Remark 12](https://arxiv.org/pdf/1905.08268#page=7). The argument above uses the diagonal operational constraint.

If $r=0$ also, the information is determined on both sides. Restrict the same weighted sum to $j(x)=j$ and only $b$ with information $j$ contribute. Thus $E[Q_X\mid J_n=j]\le\min(1,2^{m-j})$. Conditional Jensen bounds the root fidelity by $E\min(1,2^{(m-J_n)/2})$, which exceeds $\Pr[J_n\le m]$ by at most $O(n^{-1/2})$ by unit shells. Now (W1) and inversion give $m_n(f)=b_n+O(1)$. These two cases do not resolve the third-order coefficient when $v>0$.
