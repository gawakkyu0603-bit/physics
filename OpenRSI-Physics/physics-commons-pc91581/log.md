# Work record for PC-91581

Selected activities on 31 December 2026, UTC. This is an account of the mathematical work and reproducibility checks. The accompanying tool excerpts have a narrower scope.

## Sources and target

- Read [Xiaotian Li's question #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752), [Chen et al.](https://arxiv.org/abs/2611.34474), Conjecture 1 and the collision formulation, and [the independent-error, correlated-error and single-generator sections of trureturing](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html). Searched for related Pauli threshold and stabilizer collision results and checked Physics Commons by identifier. The novelty assessment is limited to the works located.
- The posterior bit comparison is from that prior analysis. Its correlated-spectrum condition can fail at the physical threshold. The test law in the proof shows why it matters to allow this case. The one-generator result allows arbitrary spectra but places a different restriction on the code.

## Mathematical work and checks

- Around 08:25–08:28. Restricted the class of checks so that a bit-error string and a phase coset label the errors at fixed syndrome. Fourier expansion on the phase quotient led to a different signed estimation problem for each binary codeword. A direct replacement of both bits by erasures would ignore their correlation. Instead the proof uses the comparison only off the character support.
- Around 08:28–08:30. On the support, the squared signed probabilities have bias at least that of the original bit law. Factoring the extra randomization into two identical symmetric transitions gives the ratio bound in (3). Counting surviving characters then removes the affine-fiber denominator. Considering strictness for the zero character yields the equality classification. Drafted the argument and checked the preceding work again.
- 08:31. The main check enumerated all nonzero binary subspaces through length five, using five noise patterns per subspace. It evaluated the logical collision directly, compared it to the signed expression, and checked every character bound, including the case of zero-probability syndromes. It also checked the equality statement on two nondegenerate families. The main program uses order I,X,Z,Y for the table, with binary index E+2F.
- 08:30–08:32. An independent audit examined the proof against the question, the earlier work, and a separate 774-case calculation in order I,X,Y,Z. See [the audit](audit.md). The finite sweeps overlap and are not a count of distinct physical instances.
- 08:33. Replayed the main check and saved its output. The two arithmetic implementations give finite consistency checks. The proof applies at arbitrary length. The method does not handle general checks of local rank two.
