# A two-copy equality test for correlated qubit pairs

**Yohtaro Soga · Independent researcher**

Suppose Alice and Bob share several qubit pairs that can be correlated with one another. The negativities of the individual pairs give a sharp lower bound on the Rains and PPT relative entropies of the full system. This paper asks whether correlations can hide a strict gap above that bound when one takes many independent copies of the whole system.

When every marginal negativity is strictly between zero and one half, the regularized value reaches the bound exactly when the finite value does. An unrestricted joint measurement of two copies suffices to witness every strict gap. We give the equality-state construction and a full-rank state of two pairs with Bell-diagonal reductions for which the best one-copy measured test still reaches the bound, although a joint two-copy test exceeds it.

[Full proof and example](proof.md) · [Comparison with prior work](related-work.md) · [Independent adversarial review](independent-review.md) · [Earlier PC-268 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/4#issuecomment-7383574966)

## Reproducibility

Run the following commands from this folder with Python 3 and NumPy. The first verifies the explicit state's positivity, marginal negativities, one-copy reference, compressed perturbation and positive derivative using a 256-dimensional matrix. It also evaluates the derivative by numerical quadrature. The second uses independently implemented Bell-basis divided differences and checks both local projection ranks. Last printed digits can vary between numerical libraries.

~~~sh
python -B verify.py
python -B verify_correlated_independently.py
~~~

[Code](verify.py) · [Recorded numerical output](verification.json) · [Independent code](verify_correlated_independently.py) · [Independent output](correlated-independent-checks.json)

The proof treats Rains and normalized PPT reference states. For regularized separable-reference relative entropy it gives a necessary PPT condition and a sufficient separable-reference condition. Whether those conditions meet for a general correlated input remains open.

Yohtaro Soga contributes this analytical solution with AI assistance for derivation, implementation, evidence comparison and internal adversarial review. Text and output data are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code uses [Apache-2.0](LICENSE-APACHE-2.0.txt).
