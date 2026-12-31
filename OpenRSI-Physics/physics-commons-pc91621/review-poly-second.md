# Independent review of the threshold proof

I checked poly.md at SHA-256 482FC0CB97533CB3FA31B2DEF516C6222B355CCDFB0096A39A21D8F5A1180861. I found no defect in the claimed polyhedral result. The use of [Umekawa, Ono and Wen, Lemma 4.6(i)](https://arxiv.org/pdf/2612.45218#page=14) requires only the stated strict superadditivity for a nonclassical receiver.

In the principal ideal, the dual norm calculation is made with unit $H$. It gives the required majorants on that ideal even if there is no bounded extension in the ambient dual norm. This suffices because every inequality to which the positive functional $a$ is applied involves elements of the ideal. The maximizing split has $b(x)=a(y)=0$. The common part is subtracted from both $x$ and $h$, which is essential for the resulting pair to be disjoint. The strict deficit at $h$ gives $a(h-c)>0$ and hence the positive infimum. The strict coefficient gap lets one use a feasible $s$ close to the infimum without any constraint on the accompanying $t$.

The residual cell contains the term $A_0sX$. It is retained when deriving the contradiction, so $p$ need not attain its maximum on $e$. The argument uses no extra outcome. The adjacent-facet proof works also for a polygon, where the ridge is a single point, and a finite choice of the two large coefficients suffices. The limitation to the stated measured systems is consistent with [Cao, #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106).

The receiving-side estimate in uniform.md gives a second route to the same application. Both arguments use the same measured-side construction, so they should not be counted as independent discoveries of that step.
