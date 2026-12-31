# Visiting the corners in a finite observation window

Here we strengthen the local time fraction in [the corner proof](proof.md), §§4–5. In that notation set $E_\epsilon=\{x\in\mathcal U:D(x)\le d_*+\epsilon\}$ and let $\nu$ be normalized Haar measure. The observation length and accuracy can vary together. Uniformly in the starting time $a\ge0$, as $\epsilon\downarrow0$ and $W\epsilon^8\to\infty$,

$$
 \frac{1}{W}\int_a^{a+W}\mathbf1_{E_\epsilon}(-t\alpha)\,dt
 =C\epsilon^9\left[1+O\!\left(\epsilon+(W\epsilon^8)^{-2/19}\right)\right].       \tag{1}
$$

Thus the leading constant holds on every interval long compared with the maximal gap scale. The power eight is necessary for a window-length guarantee in order of magnitude. The gap argument of §5 supplies visit-free intervals of length at least $c\epsilon^{-8}$ for a fixed $c>0$ and all sufficiently small $\epsilon$.

## Proof

Fix $0<\eta<1/10$ and let $\delta=\eta\epsilon$. Let $K_\delta$ be the spatial probability density from §5, supported in a cube of radius $\delta$. Use convolution on the angular torus and put
$$
                g_\pm=K_\delta*\mathbf1_{E_{(1\pm3\eta)\epsilon}}.
$$
For small enough $\epsilon$ every point of $E_{2\epsilon}$ is more than $\delta$ from the boundary of its own neighborhood. Indeed in the original cube it is within $80000\epsilon$ of the center, and both a symmetry and its inverse are 2-Lipschitz. Thus the 3-Lipschitz estimate for $D$ gives $g_-\le\mathbf1_{E_\epsilon}\le g_+$. The mean $\nu_\pm$ of $g_\pm$ equals
$$
 \nu(E_{(1\pm3\eta)\epsilon})
      =C\epsilon^9[1+O(\eta+\epsilon)].
$$
Every nonzero spatial Fourier coefficient of $g_\pm$ is bounded by $\nu_\pm$ times $\min(1,(20/(\delta\|k\|))^{20})$, since the indicator has Fourier coefficients bounded by its mass.

Let $\tau=\eta W$. On the time line let $J_\tau$ be the probability density of the sum of two independent uniforms on $[-\tau/2,\tau/2]$, and put
$$
 b_\pm=J_\tau*\mathbf1_{[a\mp\tau,\,a+W\pm\tau]}.
$$
Then $b_-\le\mathbf1_{[a,a+W]}\le b_+$ except possibly at endpoints. Their integrals are $W(1\pm2\eta)$ and the Fourier transform magnitudes at $\omega\ne0$ are bounded by $W(1\pm2\eta)4/(\tau|\omega|)^2$. Extend the line to negative times for these integrals when needed.

The left side of (1) lies between the two quantities $W^{-1}\int_{\mathbb R} b_\pm(t)g_\pm(-t\alpha)\,dt$. Expand the spatial series, which is absolutely convergent. The same reciprocal-square sum and dyadic shells as in §5 bound the total nonconstant contribution relative to $(1\pm2\eta)\nu_\pm$ by
$$
      O(\tau^{-2}\delta^{-16})=O\big((W\epsilon^8)^{-2}\eta^{-18}\big).
$$
This estimate uses no averaging over $a$. Taking $\eta=(W\epsilon^8)^{-2/19}$ proves (1).
