# The pure state is optimal throughout a finite Bell-side interval

Yohtaro Soga · Independent researcher · 2 December 2026. Companion derivation to the [main result](proof.md).

Use the 2008 normalization $n=\|\rho^\Gamma\|_1-1$ and natural units $\mathcal E_R=(\ln2)E_R$. Write $g(x)=h((1+\sqrt{1-x^2})/2)$ for the pure-state value, with $h$ the binary entropy using natural logarithms. Then

$$\max_{\rho:n(\rho)=n}\mathcal E_R(\rho)=g(n),\qquad 15/16\le n\le1.$$

Only pure states attain the maximum. The lower endpoint is sufficient for this proof. Miranowicz et al. estimated a transition near $n=0.527$. [Miranowicz et al., Eqs. (35)–(36)](https://arxiv.org/pdf/quant-ph/0409009)

### Weight on the dominant eigenvector

Set $\epsilon=1-n$ and start with a mixed $\rho$ and $0<\epsilon\le1/16$. Write $\rho=(1-\delta)P_\psi+\delta\omega$ for its spectral decomposition along the largest eigenvalue, with $\omega$ supported orthogonally to $\psi$. Hilbert–Schmidt invariance under partial transpose and Cauchy–Schwarz give

$$1-\epsilon+\epsilon^2/4=(\|\rho^\Gamma\|_1/2)^2
\le\operatorname{Tr}\rho^2
\le\min\{1-\delta,(1-\delta)^2+\delta^2\}.$$

Consequently $\delta\le\epsilon$ and $2\delta(1-\delta)\le\epsilon$. Since $\delta\le1/16$, this gives $0<\delta\le8\epsilon/15\le1/30$. Put $x=n(P_\psi)$. Convexity of $n$ and $n(\omega)\le1$ imply $(1-\delta)(1-x)\le\epsilon$. It follows that $x\ge14/15$.

Choose the Bell projector $P$ aligned with the Schmidt basis of $\psi$, so that $\langle\psi|P|\psi\rangle=(1+x)/2$. Trace-norm duality, with $\|P^\Gamma\|_\infty=1/2$, gives

$$n\ \ge\ 2\operatorname{Tr}(P\rho)-1\ \ge\ x-\delta(1+x). \tag{1}$$

### Cost of mixing two separable comparison states

The function $g$ is increasing and 1-Lipschitz. Indeed $g'(x)=x\,\operatorname{artanh}(u)/u$ for $u=\sqrt{1-x^2}$, and $\operatorname{artanh}(u)\le u/\sqrt{1-u^2}$ follows by comparing derivatives from zero. In particular $\ln2-g(x)\le1-x$, and $1+x-g(x)$ is bounded above by its value $2-\ln2$ at one. If $x\ge n$, (1) now gives $(1-\delta)g(x)-g(n)\le\delta(1+x-g(x))$. For $x<n$ that difference is nonpositive. Hence

$$(1-\delta)g(x)-g(n)\le(2-\ln2)\delta. \tag{2}$$

Let $\sigma_0$ be the separable state obtained by removing the off-diagonal terms of $P_\psi$ in its Schmidt product basis, so $-\langle\psi|\ln\sigma_0|\psi\rangle=g(x)$. A full-rank comparison state is

$$\sigma_1=a P_\psi+b(I-P_\psi),\qquad
 a=\frac{2+x}{2+4x},\quad b=\frac{x}{2+4x}.$$

It has trace one. The least eigenvalue of $P_\psi^\Gamma$ is $-x/2$, hence $\sigma_1^\Gamma=bI+(a-b)P_\psi^\Gamma\succeq0$. For two qubits this implies separability. Also $1/b=4+2/x\le43/7$. With $\eta=1-x$ one has

$$\ln(2a)=\ln\!\left(\frac{3-\eta}{3-2\eta}\right)\ge\frac{\eta}{3}$$

by integrating the derivative $3/[(3-\eta)(3-2\eta)]$ from zero. Thus $-\ln a-g(x)\le(2/3)(1-x)$. Set $A=2/3$.

For $0<q\le1$ put $\sigma=(1-q)\sigma_0+q\sigma_1$. Operator convexity of $-\ln$ bounds the cross entropy in the principal eigenvector by $g(x)+qA(1-x)$. This expectation inequality for singular $\sigma_0$ follows by adding the same positive scalar identity to the two inputs and taking its limit to zero. The cross entropy in $\omega$ is at most $\ln((43/7)/q)$ because $\sigma\succeq qb I$. The entropy of the input satisfies $S(\rho)=h(\delta)+\delta S(\omega)\ge h(\delta)$ by orthogonal supports. Combining with (2) gives

$$\mathcal E_R(\rho)-g(n)\le(2-\ln2)\delta+A\epsilon q+
\delta\ln((43/7)/q)-h(\delta). \tag{3}$$

Choose $q=\delta/(A\epsilon)\le4/5$. The last three terms of (3) sum to

$$\delta+\delta\ln((43/7)A\epsilon)+(1-\delta)\ln(1-\delta)
\le\delta\ln((43/7)A\epsilon)+\delta^2.$$

At $\epsilon\le1/16$ and $\delta\le1/30$ we obtain

$$\mathcal E_R(\rho)-g(n)
\le \delta\,\left[2+\tfrac1{30}+\ln(43/336)\right]<0. \tag{4}$$

For example, $e^{2+1/30}<2.72^2(30/29)<336/43$ gives the strict sign. The first inequality uses $e<2.72$ and $e^z\le(1-z)^{-1}$ for $0\le z<1$. At $\epsilon=0$ the initial purity bound forces $\delta=0$. For each $n$ a pure state with that negativity attains $g(n)$ by the pure-state relative entropy formula. At $n=1$ it is a Bell state up to local unitaries. [PPT criterion](https://arxiv.org/abs/quant-ph/9605038) · [Pure-state relative entropy of entanglement](https://arxiv.org/abs/quant-ph/9707035)
