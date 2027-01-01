# PC-91563 · Data, admissible ball and the exact audit version

Yohtaro Soga · Supplement to [#15919](https://github.com/OpenRSI-Foundation/physics-commons/issues/15919)

## The inverse problem

Use the dimensionless variables of [Zhang and Cui, #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) and their [fixed note](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md). The known top layer has unit thickness, unit shear modulus and density two, with a traction-free surface. For frequency $\omega$ and horizontal wavenumber $k$ let $\kappa=\sqrt{k^2-\omega^2}$ and $p=\sqrt{2\omega^2-k^2}$.

Below that layer use $x\ge0$. A substrate $f=(s,W)$ has real $s-1,W\in C_c^\infty(0,1)$ extended by zero, with $s>0$ and $W>-1/2$. Physical depth, shear modulus and density are

$$
 z=1+\int_0^x\sqrt{1+W(t)}\,dt,\qquad
 \mu=s^2\sqrt{1+W},\qquad
 \rho=\frac{s^2(1+2W)}{\sqrt{1+W}} .
$$

Set $Q=s''/s$. The ball $\mathcal B_\eta$ consists of these substrates satisfying

$$
 \|Q\|_{H^1}+\|W\|_{H^1}\le\eta,\qquad
 \|u\|_{H^1}^2=\int_0^1 (u^2+|u'|^2)\,dx .
$$

The sole measured function is the fundamental branch $p_f(\kappa)$ on $1\le\kappa\le2$. For sufficiently small $\eta$ it is the unique root in $0<p<\pi/2$ of

$$
 y''=(\kappa^2+Q-p^2W)y,\quad y(x)=e^{-\kappa x}\ (x\ge1),\qquad
 p\sin(p)y(0)+\cos(p)y'(0)=0 .
$$

The second branch in the proof is obtained by analytic continuation. Both models in the supremum below lie in the same ball. With spatial norms taken on $(0,1)$, the quantity to recover is

$$
 M_\eta(\delta)=
 \sup_{\substack{A,B\in\mathcal B_\eta\\
 \|p_A-p_B\|_{L^\infty[1,2]}\le\delta}}
 \left(\|Q_A-Q_B\|_2+\|W_A-W_B\|_2\right).
$$

For $M_\eta^0$ impose $s_A=1,W_A=0$, leaving both profiles of $B$ unknown. Put $D=\log(1/\delta)$, $L=(\log D)/D$. The [submitted theorem](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/proof.md) gives $M_\eta=O_\eta(D^{-1/2})$ and $M_\eta^0=\Theta_\eta(L)$ as $\delta\downarrow0$ for each sufficiently small fixed $\eta>0$. Section 5 supplies an order-$L$ lower obstruction at every fixed reference strictly inside the ball. The full two-model upper bound $O_\eta(L)$ remains unresolved by this argument. [Cao, #16190](https://github.com/OpenRSI-Foundation/physics-commons/issues/16190) subsequently gave additional results including a conditional sharp rate under an energy gap.

## Reproducing the two SHA-256 digests

The [internal AI audit](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/audit.md) names the earlier manuscript. Its retained source and the published proof differ by **two ASCII dollar signs** in §5.

| Version | UTF-8 bytes | SHA-256 |
| --- | ---: | --- |
| Audited manuscript | 14,498 | `f149f7affad0b963240ea0c709d168b664ad67bedf65736f7d8e24c5cf97ed35` |
| [Published proof](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/proof.md#L145-L149) | 14,500 | `282dfaedd5efe6d8729d73193e6d1ada7b6ed20decb11fabfa10e3a0b713c799` |

At one-based lines **146 and 148**, the earlier text has one dollar sign on each line and the published text has two. They delimit the same identity on line 147,

$$
 F_B(\kappa,p)=A_n(\kappa)F_A(\kappa,p)+B_n(\kappa)F_A^+(\kappa,p).
$$

Every other byte is identical, including the single final LF. This was checked against the retained manuscript by direct byte comparison. The earlier digest can also be recovered from the release alone.

~~~text
python -I -B check_supplement.py PC-91563-reproducibility.zip
~~~

The [comparison script](check_supplement.py) takes the original archive or its unpacked root. It verifies the [original manifest](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/SHA256SUMS) and all file hashes, reverses the two delimiter changes in memory and checks the full digest cited by the audit. It restores the delimiters and compares every byte with the released proof. Deleting or doubling the terminal LF fails the earlier digest check.

On 1 January 2027 a fresh run of `python -I -B check.py` from the original directory under CPython 3.14.11 reproduced [the 84 exact transfer-coefficient checks](https://github.com/gawakkyu0603-bit/physics/blob/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91563/check.txt). They test the formal transfer identities. The stability bounds use the analytic proof. Matching the manuscript bytes establishes which version the audit identifies and leaves its status as an internal AI review unchanged.
