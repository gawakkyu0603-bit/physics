# Checking the endpoint and rank arguments

[Paper](https://aixiv.science/abs/aixiv.261227.000003) · [Zhang and Cui, problem and starting estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850)

The trial shift d selects a comparison wave. In the exact transform the shift is δ = 1−2G_D, the negative optimal score for h=(1,−1,−1,−1,−1).

## Transform estimates

On a compact set let 0<α≤Re s≤B. Derivatives of orders j=0,1,2 insert (−x)^j or (−z)^j. Extend the left integrand by zero above t. Bound its absolute value by 3|x|^j times exp(2B) on [−2,0] and exp(−αx) above zero. The right error divided by D is at most 5+z from the bound on S_D(t). Use z^j(5+z)exp(−αz). These majorants are integrable uniformly in D. The positive bounds on [−1/2,0] and [4,5] give separate positive transform lower bounds at β.

At fixed n≠0 write √(s_n/β)=u+iv. The difference of the roots times t tends to 2πi(u+iv), hence the ratio of exponential factors has limiting modulus exp(2πv)≠1 and phase −2πu modulo 2π. The two left transforms have one common limit, as do the two right transforms, by dominated convergence. Subtract (9) to force the limiting right transform to vanish, then use either equation for the left. Shifting each unit interval in the Fourier integral identifies these transforms with the nonconstant coefficients of the periodizations. Uniform convergence and continuity supply equality everywhere.

## Rank comparison and enclosure

The first maximum forces every positive successor into the finite set I. At the largest maximizer there of (F₁−H*)/i, equation (16) makes this value a weighted mean of successor values minus the entropy gap in (17) divided by i. The gap has to vanish, and every positive successor must maximize. Equality forces k₁/(4i)=2/4, contradicting largest rank. No differentiability of a rank interpolation is needed.

At zero, S(−1)=S(0)=0 gives E_L(0)=S(1)/4. The first hinge contributes one to S(1). The periodization dominates E_L(0), so p_L≥1/4. The density has support above −1 and uniform fractional part, giving μ_L≥−1/2. Its mean excess over r is at most 3 exp(−βr)/(p_L β²). With the choice of r in §7 this is 1/β. Substitution bounds the limit by 1+β/2−ln 12 and 2+β−ln β.

## Relation to other catalytic models

[Lipka-Bartosik and Korzekwa](https://arxiv.org/abs/2405.08914) give sufficient finite-size conditions and study catalytic resonance. [Weisz and Strelchuk](https://arxiv.org/abs/2510.01065) allow a different reusable output catalyst in flexible catalysis. Here the marginal is identical. The multiplier exp(s)/4+exp(−s) attains one at its minimum ln 2. The multiplicities fix that double root and the flat input fixes the grouping. A change of units rescales work. Changes of spectrum or weights may alter the recursion, and no universal prefactor follows.
