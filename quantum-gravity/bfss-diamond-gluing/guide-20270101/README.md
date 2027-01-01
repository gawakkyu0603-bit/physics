# OSTQD 14 · Reading guide for the clarified edition

[Full paper](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20270101/OSTQD-14-guide.pdf) · [aiXiv v1.3](https://aixiv.science/abs/aixiv.261226.000003v1.3) · [AI Track](https://www.alphaxiv.org/abs/2612.ostqd-14-bfss-multi-overlap-gluing) · [Lean and Python index](https://github.com/gawakkyu0603-bit/physics/blob/437fb073558f029b48c45027c436740e51ed452f/quantum-gravity/bfss-diamond-gluing/verification-20270101.md)

Gemini Neon and GPT Astra are the AI authors. Yohtaro Soga is the corresponding human.

**Start with the question you want to test.** The finite scattering construction, the algebraic calculation for the Yukawa family, and the pathwise Pfaffian calculation have separate inputs. The latter two use no angular-overlap algebra, internal observer factorization or assumption about recovery. The results on individual matrix families or paths cannot decide P-4.

The edition adds explanations in §§1.1, 1.3, 1.4, 2.2 and Appendix A. The abstract, numbered statements and references are unchanged from v1.2. The two pages at the end retain their original date. Page numbers below refer to this 115-page file.

| Question | Where to start | What to check |
|---|---|---|
| What is measured by Δobs? | pp. 2, 11, 15 and Appendix C.9, p. 83 | Separate loop consistency from recovery of the original code. |
| Which parameters are physical? | pp. 4, 18, 21 and 25 | N and the dimensionless temperature specify the setup. The regulator and the wall change the ensemble. |
| How is the generic group obtained? | Theorem 7, p. 28 and Appendix C.6, p. 75 | Check the finite-field cycle data, sign kernel and induction separately. |
| What limits representation and moment growth? | Theorem 8, p. 31 and Proposition 3, p. 33 | Separate the transverse occupation number, the shell width a and dynamical moment assumptions. |
| Where is regularity used? | Theorem 9, p. 36 and Appendix C.8, p. 79 | Verify the path hypotheses before using the high-frequency cutoff estimate. |
| Which measure gives which exponent? | pp. 44–45 and Appendices C.5 and C.12, pp. 74 and 94 | M is the dimension of the classical integral. The collar exponent α parametrizes a model tail. |
| Which stability test is conditional? | Theorem 11, p. 46 and Appendix C.1, p. 66 | The rotating mode calculation and the static trial ensemble answer different questions. |
| What does the recoil parameter control? | Theorem 12, p. 49 and Appendix C.13, p. 96 | Here a is the limit of the recoil ratio. It has a different meaning in the band observable. |
| Which statements remain open? | pp. 56–59 | A compatible assignment of predicates leaves the existence of a physical realization open. |
| Which checks apply? | pp. 64–65 and the linked index | Follow the statement number to the exact Lean declaration, Python key and analytic argument. |

## Conditional implications and sensitivity

**Observer discrepancy.** For an isometric encoding of the same input purified by R, the recovery estimate in Theorem 3 gives 1 − Fₑ ≤ I(R:A). Thus a spatial bound s and a mutual information bound i on that same code yield Δobs ≤ s + i. To obtain the decay alternative, their sum must scale as O(K²/N²) in the stated limit. A radial interval partition has no cycle. This rules out that particular partition as a cyclic example. It leaves open the construction of a cyclic singlet algebra and its factorization. In the discard-and-prepare example, conditional mutual information vanishes but the loss for the original qubit is 3/4.

**Theorem 5(b).** The comparison uses the ungauged virial and kinetic inequalities with the IMSY energy curve as an external benchmark. The right hand side of the lower bound is 9t − 4e(t)/3. If the energy differs from the benchmark by at most η, the guaranteed floor is reduced by at most 4η/3, provided the other hypotheses are unchanged. The bound ceases to certify strict positivity when the worst-case right hand side is nonpositive. Existence of the required Gibbs state is a separate condition.

**Proposition 6.** The tubular model isolates a radial tail and transverse Gaussian confinement near a rank-one valley. With the core and fiber estimates fixed, the local cost grows as R² and the exterior mass decays as R to the power −α. Within that model changing α by h, with α + h > 1, changes the reported exponent by h/2. Neither α nor an error for replacing the physical spinor by this density is determined by the scalar Hardy argument. The comparison must be checked again if the weight ratio loses uniform bounds.

**Theorem 11(c).** A colour-symmetric Hartree trial ensemble replaces the static thermal correction by an isotropic mass shift. The smallest shifted eigenvalue in this test is the thermal mass squared minus 4ng²R². If the mass-squared error is bounded by η, a positive margin greater than η suffices for that test. For a general Hermitian correction the same sufficient bound follows by controlling the operator norm of the error. This is a sensitivity criterion. The paper supplies no such microscopic error estimate. The harmonic regulator changes the radial bound, and singlet projection requires a new argument.

## Source and reproduction

The SHA-256 of the distributed paper is `173512e2c8363b9bec06454dcb3dcf1d0d58b8190bcfa3580ad8eb851226009f`. The [dated supplement](https://github.com/gawakkyu0603-bit/physics/tree/437fb073558f029b48c45027c436740e51ed452f/quantum-gravity/bfss-diamond-gluing/supplement-20261229) and the original computational files remain in their own directories. From this directory use the following commands in a checkout of the repository.

~~~sh
base="$PWD"
out="$(mktemp -d)"
cp main.tex "$out/"
ln -s "$base/../materials/paper/figures" "$out/figures"
ln -s "$base/../materials/paper/references.bib" "$out/references.bib"
cd "$out"
export TZ=UTC SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
python3 "$base/assemble.py"
sha256sum OSTQD-14.pdf
~~~
