# PC-91617 research and verification record

Times below are UTC on 2026-12-31, rounded to minutes.

- **12:22–12:24.** Read the problem statement and source links in the Physics Commons listing and [issue #15871](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871). Checked the issue thread, repository issue searches and [Scacchetti, arXiv:2612.00039](https://arxiv.org/abs/2612.00039), especially §§2.1–2.3, Proposition 4.2, Conjecture 4.3 and §§6.2–6.3. The vertex representation and the binary entropy bound are from that paper. [The Omega Institute catalogue entry](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/scacchetti2026fourbasis.html) concerns Proposition 4.1, a different quadruple.
- **12:24–12:30.** Tested the quadratic binary estimate at both steps of each measurement using numerical minimization. Developed a direct argument by a real orthogonal change of the two rows of amplitudes, preservation of a sum of squared real correlations and a two-variable eigenvalue estimate. The resulting proof applies to the sum of four quadratic chain functionals. The numerical exploration is not a proof input.
- **12:30–12:31.** Read the second listed source, [*Seven Bits for Five Mutually Unbiased Bases in Dimension Four*, commit 156ee2bb6664441c9cda2acfefb94ffc65d6c08e](https://github.com/huangliangmengdie/seven-bits-mubs/tree/156ee2bb6664441c9cda2acfefb94ffc65d6c08e). [Appendices A and C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex#L1-L140) already give the full four-bit Shannon bound at independent angles. The repository reports a Lean proof. That proof was not rerun here. Appendix D concerns the other four-basis setting of Proposition 4.1.
- **12:31–12:34.** Revised the scope to credit the previous result and give the quadratic strengthening, the entire phase locus for equality, and all Shannon equality states. Rechecked #15871 and repository searches for the problem number and IFJK. The issue had intake and acceptance comments only. No claim of exhaustive worldwide precedence is made.
- **12:35–12:36.** Added an explicit mixed-state refinement from a collision bound for orthogonal pairs. Reran the exact checker with this addition.

## Reproduction

Run `python -I -B check.py` with the Python 3 standard library. The recorded run used Python 3.14.11. Compare the output, allowing for platform line endings, with [check_output.txt](check_output.txt).

The finite tests use Gaussian integers and rational probabilities. The first grid uses vertex amplitudes in $\{0,\pm1,\pm i\}$ up to a common unit, with phases chosen from $\{1,i,(3+4i)/5\}$. They check direct matrix products against the pair table, the correlation identity, inequality (2), the quadratic bound, the Shannon equality list and the phase criterion. Shannon equality is checked by saturation of the quadratic bound and all active binary inequalities. Additional deterministic pseudorandom examples use numerators of squared modulus 25 for the phases and include orthogonal mixtures. The checks support the algebra. The proof of the continuous claims is in [proof.md](proof.md).

## Final replay

2026-12-31T12:37:10Z to 2026-12-31T12:37:21Z UTC. The coordinator reran the checker. Its output matched [the saved result](check_output.txt) up to line endings. See [selected tool events](trace/session.jsonl) and [scope](trace/manifest.json). Draft fragments can contain superseded estimates. Use the final proof and script for all claims.

## Extension

After the initial checks I compared [Shen #16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058), [Cao #16068](https://github.com/OpenRSI-Foundation/physics-commons/issues/16068) and the Chinese equality classification. The new question fixes the spectrum rather than optimizing over all states. An attempted coefficient four for a mixed quadratic estimate failed in a numerical test and is not used. The proof instead bounds the entropy by conditioning on proposed supports and minimizing total leakage by spectral rearrangement. On 31 December 2026 at about 12:52 UTC the separate NumPy check examined 3,194,880 matrices and 32 eigenvector comparisons. An independent reviewer identified the connection to equation (11) in #16068, now explicitly credited. The partial tool record covers the earlier work. This section records the extension.
