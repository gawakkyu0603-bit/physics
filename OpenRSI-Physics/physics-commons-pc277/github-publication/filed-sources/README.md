# A one-party neighborhood of Fourier optimality for general CGLMP measurements

**Yohtaro Soga · Independent researcher**  
3 December 2026 · OpenRSI-Physics PC-277 · Analytical partial solution

Could generalized quantum measurements improve the CGLMP Bell violation on a maximally entangled pair of $d$-level systems? This note rules out an improvement in every dimension whenever **one party's two measurements** are sufficiently close to their Fourier-phase reference pair. The other party may choose any two $d$-outcome POVMs. The distance measures the largest change in an outcome distribution over all test states. At equality, all four measurements are the standard projectors up to the common unitary freedom preserving the entangled state. The theorem also covers classical mixtures of the admissible measurement pairs over different reference frames. [Statement and proof](proof.md)

The proof starts from the linear optimization over one measurement with the opposite settings fixed. At the Fourier pair, the excess cost of an incorrect response is controlled by an explicit positive matrix with a one-dimensional kernel. Its eigenvalue gap persists under quantified changes to the cost. It then takes just two best-response steps to reach a projective strategy, where existing results give the exact optimum. For nine outcomes the sufficient one-party radius is $3/8192$ in the worst-case total-variation distance. [Proof, §§1–3](proof.md)

Turturean and Bao and, independently, Mishra and Senthilkumar reported the all-dimensional projective theorem. Mishra and Senthilkumar also provide exact general-POVM certificates for $3\le d\le8$. The new all-$d$ result is a neighborhood theorem. Unrestricted measurements far from the reference in $d\ge9$ remain outside its conclusion. The local registered V1 checker found no complete Lean solution and awarded no milestone. [Comparison with prior work](literature.md) · [Verification record](log.md)

## Reproduce the numerical checks

Run the following with Python 3, NumPy and SciPy. The program reconstructs all four cost lists from the residue definitions, then checks their eigenvalues and an independently optimized perturbation example in local dimensions $3,9,13$. [Program](check.py) · [Output](verification.txt)

~~~sh
python check.py
python reviewer_check.py
~~~

The separate review program checks physical measurement perturbations for either party, tests convex mixtures of two frames, and compares an exact binary best response at perturbation norm $1/8$. [Independent review](independent-review.md) · [Independent program](reviewer_check.py) · [Independent output](reviewer-verification.txt)

The manuscript, review and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Both programs are licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex (GPT-6) assisted with the mathematics, literature review, writing, numerical programming and internal adversarial review.
