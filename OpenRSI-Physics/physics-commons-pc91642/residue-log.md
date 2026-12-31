# Research record for the exterior residue test

31 December 2026, UTC.

- 15:58–15:59. Compared the companion tangent pole bound and exterior eligibility conditions with the [accepted partial result #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181), especially its [fixed proof §§2–4](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). The boundary identity, Cauchy jump procedure and nonseparating monodromy criterion are prior work. [Pakovich, Roytvarf and Yomdin](https://arxiv.org/abs/math/0312353) give context for the continuation of Cauchy integrals.
- 15:59–16:00. Constructed a connected radical cover whose affine branches can ramify simultaneously in both coordinates. Its ends all meet the exterior order test, and both tangent divisor tests hold. The coefficient of exponent minus one provides a further constraint because the exterior area Cauchy transform has a nonzero first moment at infinity, equal to the normalized area.
- 16:00–16:02. Derived the necessary signed residue identity and the simultaneous higher-coefficient identities. The distinguished sheet has zero crossing count because the path remains over the exterior. The proof is local at an accessible end and does not require finite monodromy of the continued Cauchy integral.
- 16:02. Tested the radical example by direct local expansion in a separate parameter, together with the winding subgroups and divisor degrees. The checks use rational arithmetic after removing a common nonzero scalar. In the controls with $s=2m$ the coefficient is nonzero. These controls concern only the local expansion outside the coprimality hypothesis.

~~~text
python -I -B check-residue.py
coprime pairs, local residues, windings and divisors: 381
nonzero local control residues: 19
~~~

The result is a necessary condition. It does not characterize all rotating patches with algebraic boundary.
