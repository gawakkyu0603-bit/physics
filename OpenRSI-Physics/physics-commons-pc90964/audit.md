# Adversarial review of the BV tomography result

Two distinct Codex reviewers checked the argument. The first compared the specified-slope conditions and the original finite-jump version against #8628, #9188 and #9361. The large-jump examples lie outside both of the relevant sufficient tests of #9361. The reviewer recomputed two examples with rational polynomial integration and checked how the displacement-density and transfer arguments depend on the cited inputs.

The first review also suggested a generalization. The resulting proof of Theorem 2 covers arbitrary BV base profiles. A different reviewer independently checked this stronger theorem, including the use of a common frequency gap, separability, the uniform bound for restrictions, the treatment of zero entries of the limiting sequence and the return to the inverse problem. The final text specifies the admissible set of slopes and distinguishes the full difference quotients from their restrictions.

The proof relies on mathematical results of #9188 and #9361 identified in the paper. It does not infer their correctness from GitHub labels. The exact checks in check.py concern examples and a derivative bound. The remaining uniqueness problem includes prescribed exceptional slopes. There is no claim of complete uniqueness, stability under noise, formal verification or official acceptance.
