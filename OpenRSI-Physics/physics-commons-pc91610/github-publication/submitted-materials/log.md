# Research and reproducibility record for PC-91610

This is a partial, factual record of a proposed solution. The theorem is an analytic argument and has no interval-arithmetic or optimizer dependency.

## Reading order and scope

[The main argument](proof.md) states the length-independent infimum and proves the lower bound and the contact adjustment. [Edge functions](edge.md) supplies the necessary profile rigidity and tail identities. [Finite synthesis](finite.md) fits finite lists of extrema with separately chosen frequencies at the two ends. [Truncation](truncation.md) proves the approximation assertion used in the upper bound.

The baseline is the question by Xinglang Zhang and Zhiqing Cui at [issue 15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813) and their [fixed proof](https://github.com/DelicateNorman/contact-limited-thermal-window/blob/3d2630e561a103d4f9a6f4e3916d9a26654cb29d/proof.md). That proof already establishes the reference loss at large widths, both orders of the excess, the real-root projection, the semicircle comparison, the contour identity and a Chebyshev trial. We use those inputs. The added claim is convergence with the two independent edge variational problems, including recovery with the prescribed total linewidth.

The unrestricted-width comparison in [PC-91034](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216) and the [related solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/12491) have a different constraint. The use of horizontal slits to prescribe critical values is classical. See A. Eremenko and P. Yuditskii, [Comb functions](https://arxiv.org/abs/1109.1464), especially §2. The edge note derives the particular half-power version and normalization used here. Background on coherent filters includes [Whitney](https://arxiv.org/abs/1408.3348v4) and [Ehrlich and Schaller](https://arxiv.org/abs/2103.04322v2).

## Timeline

The following times are approximate UTC on 2026-12-31.

* 10:11–10:14. Read the question, fixed comparison, related issues and scope of prior work. Identified the terms retained in the rectangular contour formula.
* 10:14–10:20. Developed the rescaled endpoint variables, prescribed-height construction, auxiliary root placement and an approximation using matching slit data.
* 10:20–10:27. Wrote the main argument and edge note. Extended the variational class to countably many vertical moves. On the negative half-line the combined logarithmic cost controls the sum of move sizes. This avoids assuming weighted integrability of the projected leakage from that of the actual leakage.
* 10:27–10:32. Wrote the finite synthesis and truncation notes, including exterior disks, collapsed heights and the transport of moves.
* 10:32–10:34. Tested the contact integral and a sequence of finite trial chains. Replaced a subtraction in the numerical exterior integrand by an algebraically equal expression to remove a quadrature roundoff warning. Rechecked the issue identifier by GitHub search. The search returned the original problem alone. This search cannot establish priority.

## Numerical example

Run the following in this directory with NumPy and SciPy installed. Package versions and the observed output are in [check_output.txt](check_output.txt).

~~~text
python -I -B check.py
~~~

[The script](check.py) compares two forms of the contact integral for a polynomial with three moved roots. It then uses the unmoved profile $f(z)=\sin z$ at both ends. Its positive heights are one and it has no negative-side roots. The shifted zeros are all real. To check this directly, truncate the product
$$
 P(Y)=a^{-1/2}\prod_{j\ge1}(1-Y/(\pi j)^2)
$$
after $m$ factors. At the first $m$ positive sine maxima in absolute value, the truncated product has magnitude at least the full one. Hence the shifted polynomial is positive there for $0<\sigma<1$, negative at the $m$ product roots and at $Y=-(1-\sigma)/a$, and positive at large positive $Y$. These signs account for all $2m+1$ roots. Pass to the limit on compact sets. The interior $\Psi$ cost also vanishes.

At $Y=-v^2$ with $X=av^2-1>0$, put $U=(1+\sinh^2(v)/(av^2))^{-1}$. The exterior density in (1) is
$$
 H(X)-H(X(1-U))+2XU,\qquad
 H(X)=2\left(\sqrt{X(1+X)}+\mathrm{arsinh}\sqrt X-X\right).
$$
Indeed $H(X)=\mathbb E\log(1+X/\sigma)$ by differentiating and substituting $\sigma=\sin^2 t$. The quadrature uses $2v\,dv$ and cuts off at $v=19$. It gives approximately $0.1173027060$ for the combined trial in (2).

The comparison sequence uses the Chebyshev trial in §5 of the proposers' proof with a numerically truncated analytic multiplier. The contact constraint is solved independently for the trial and reference. The trial logarithm is integrated in part by factoring its real roots, and the exterior rays are cut off at $n\,\mathrm{arcosh}|y|=30$. The rounded $n=256$ scaled excess is $0.1140274269$. These are floating-point checks. The example does not identify the minimizer of (1) or provide a certified decimal for (2).


## Additional construction

After the convergence proof, varying the zeros of the sine trial gave a strict improvement. The [additional note](trial.md) treats the interior cost, exterior gain and a certified upper sum. The exploratory search uses [trial.py](trial.py). The separate bound uses [trial_bound.py](trial_bound.py), checked against another partition in [the internal review](review-trial.md).
