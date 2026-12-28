# Analytic check of PC-91122

I compared [the supplement](supplement.md) with the [submitted argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/10519), the [requested checks](https://github.com/OpenRSI-Foundation/physics-commons/issues/10519#issuecomment-8128499807) and pp. 3–7 of [Zhang and Cui's fixed source](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.tex). The compactness argument, endpoint bootstrap and half-integral exclusion hold for the stated Lipschitz profiles. Below are the points I checked, including a separate calculation of the logarithmic coefficient.

## 1. Testing the difference before taking a limit

The source bounds are for contact changes of order $\tau=\epsilon^{3/4}$ and radius changes of orders $\epsilon^{1/4}$ and $\tau/g$. Its gap in $k/(1+k)$ is comparable to the gap in $k$ by the mean value theorem. The affine change of $y$ follows by eliminating physical time, with
$$
\alpha=\frac{1-T^2/\widetilde T^2}{1-\widetilde q^2},\qquad
1+\beta=\frac{T^2(1-q^2)}{\widetilde T^2(1-\widetilde q^2)} .
$$
Hence a violating sequence gives $h\to0$, $s\to0$, $\tau/h\to0$ and $\epsilon/(sh)\to0$. Uniform convergence of the tilded profiles preserves the bound $|f(b)-f(a)|\le C\int_a^b x^{-1/2}dx$, which yields absolute continuity even at zero.

Fix a strict triangle first. The multiplier and integral kernel of $R_k^{-1}$ and their parameter derivatives are bounded there. After moving this inverse onto a compactly supported test and changing to the perturbed depth, the lower-limit correction is an integral from zero to $l_+$ with integrand $O(u^{3/2})$. Its second parameter derivatives require at worst an endpoint depth derivative $O(\sqrt{l_+})$, as the original integrand and its first parameter derivatives vanish at zero. This justifies the mixed derivative limit even when $l$ changes sign. The upper edge stays away from inner contact.

For a vector $w$ of such tests, exact subtraction gives
$$
w(k_2,v_2)-w(k_1,v_1)=
\int_0^1 w_v(k_1,v_1+t(v_2-v_1))\,dt\,(v_2-v_1)
+s\int_0^1\!\int_0^1 w_{kv}(k_1+ts,qv_2)\,dt\,dq\,v_2 .
$$
Here $w(k,0)=0$ identically. The common untilded profile cancels before any normalization. For independence of the three columns, first invert back on every strict triangle. The $\sqrt A$ term of $E$ forces its coefficient to vanish. The inner square-root term of $T_1$ then forces the second coefficient to vanish, since $G$ is Lipschitz there. The leading outer coefficient of $G$ is nonzero. Thus a finite invertible test matrix exists, and the displayed formula implies $v_2-v_1=O(sh)$, $|d_2|/h\to1$. This avoids assuming $h/s\to0$. The same subsequence gives the identity against every other fixed test by continuity of the mixed derivatives.

## 2. What may be differentiated

On a strict triangle the singular derivative of $\sqrt{A-x}$ in the integration by parts acquires a factor $m(A)-m(x)$, and $m(0)=0$ removes the lower boundary value. The remaining smooth kernels give $H=C f'+L f$ and $J_1=D f'+N_1 f$. In particular $\dot H$ is bounded near zero since $\dot C=O(A)$ and the profile is held fixed. This justifies eliminating the $E$ column by its order at zero. In the resulting identity dots on $H$ are taken at fixed depth. In $(\dot V_k-rV_k)H$ they act only on the kernel.

Near the inner endpoint the apparently dangerous input is $H$ at the **upper** end. On $a\le x\le A\le2k$ the second square root stays at least $\sqrt a$. Dividing the upper kernel by its invertible Volterra factor is legitimate on this entire triangle. The multiplier of $(\dot V_k-rV_k)$ vanishes by the diagonal logarithmic derivative. The resulting smooth integral acts on the upper part of $V_k H$, known to be Lipschitz as $G$ minus its lower part. Therefore its second weak derivative is locally bounded up to the endpoint. This argument never assumes a bound on $H$ there. For the other upper terms one integration by parts leaves bounded densities multiplying $\sqrt{A-x}$ times smooth factors. The additional half integration gives a kernel $(A-x)$ times a smooth factor, hence a bounded second weak derivative.

On the limb side $f-1$ and $H-p$ are only $O(\sqrt x)$ before bootstrapping. After one $u$ derivative, subtraction of the endpoint constant costs $O(u(1+|\log u|))=o(\sqrt u)$ by splitting at $x=u$. The leading inner match therefore fixes $b$ independently of any ordinary limb derivative. Then the outer equation gives $p'+cp+3b/2=0$, and the coefficient multiplying $f'$ has derivative at zero $p'/2+cp/2+b=b/4>0$. Division by $A$ is regular because the undifferentiated multiplier vanishes there and the integral rescales to a fixed interval. The first step gives a continuous representative for $f'$, which is the classical derivative by absolute continuity. Iteration justifies the subsequent smooth limb expansions. For a quadratic density remainder the bound $\int_0^a x^2(x+u)^{-5/2}dx\le2\sqrt a$ suffices through three derivatives.

## 3. Independent half-integral calculation

Write $D>0$ for the fixed distance from the lower integration limit to the endpoint. For a pure $d^{3/2}$ term the left half integral at distance $h$ from that endpoint is exactly
$$
I(h)=\int_h^D\frac{d^{3/2}}{\sqrt{d-h}}\,dd
=\sqrt{D(D-h)}\left(\frac D2+\frac{3h}4\right)
+\frac{3h^2}{4}\operatorname{arcosh}\sqrt{D/h}.
$$
Substitute $d=h\cosh^2 t$ and integrate $2h^2\cosh^4t$. Since $\operatorname{arcosh}\sqrt{D/h}=\log(\sqrt D+\sqrt{D-h})-\tfrac12\log h$, the second difference $I(0)-2I(h)+I(2h)$ has leading term $(3/4)h^2\log(1/h)$. For a remainder $d^{3/2}e(d)$, $e(d)\to0$, the first $4h$ cost $O(h^2)$ by rescaling with each moving lower limit. Beyond $4h$ the kernel difference costs at most $C h^2 d^{-5/2}$. Splitting $\int_{4h}^D |e(d)|\,dd/d$ at a fixed small radius shows it is $o(\log(1/h))$. No derivative of $e$ enters.

An affine term has smooth half integral near the endpoint. Thus a bounded second weak derivative there rules out a nonzero $d^{3/2}$ coefficient. Since $u=d/(2\rho)+O(d^2)$, the nonzero coefficient from the submitted algebra would persist under the coordinate change. This gives the required contradiction.

**Finite checks.** I ran the [supplementary checker](check.py) and matched its saved output after newline normalization. Its 1,001 rational samples test elementary estimates and identities. I separately reran the original SymPy checker, which passed 12 rational identities and the full-interval sign check. The compactness and endpoint arguments above are analytic. The conclusion is an asymptotic order estimate with no numerical value for the uniform constant.
