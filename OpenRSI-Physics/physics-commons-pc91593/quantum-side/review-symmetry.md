# Independent check of the symmetric source

I used the comparator definition in `commuting.md` (SHA-256 `A49005B37BCD8F18B5EEDF751DBA8708161BCFAA9FDFFA67C523CAF73B1CCEDE`) and the hypotheses of `half.md` and `decoder.md`. This check concerns the symmetry step and the scope of the example.

**Verdict.** For every finite block length and budget the twirl gives $f_{\rm com}=f_{\rm NS}$. The source falls outside both earlier sets of hypotheses, even after basis changes.

Write $\chi_{gh}=\sqrt{a_g}|00\rangle+(-1)^h\sqrt{1-a_g}|11\rangle$ with $a_0=2/3$, $a_1=3/4$, and take $\Psi=\frac12\sum_{g,h}|g,h\rangle_R|g,h\rangle_A\chi_{gh}$. Tracing Alice gives classical reference labels, and the further trace over $C$ leaves Bob diagonal. Thus (1) holds.

For independent uniform strings $u,v\in\mathbb F_2^n$, precompose the protocol and its comparator with $X_A^u Z_C^u$, where $X$ flips the $h$ bit only. Postcompose both with $V=X_A^u Z_B^v Z_C^{u+v}$. The input operation acts on Alice alone and on the source vector has exactly the effect of $X_R^u$. As $X_R^u V$ fixes the pure target, every branch preserves its squared fidelity. This argument uses a reference identity only in the calculation. No party needs access to $R$. Mixing with shared randomness is admissible and preserves the fidelity by linearity for a pure target. Complete-positive domination survives conjugation and averaging with the same factor $M$.

The comparator's Bob marginal ignores the input operation. Its output is therefore averaged over all $Z_B^v Z_C^{u+v}$ since $(u,v)\mapsto(v,u+v)$ is bijective. This dephases the full output, including coherences between different copies. Every comparator output $T_{b^n}$ is diagonal in the same basis. This works for arbitrary joint protocols and needs no optimizer. As a finite check I summed the characters $(-1)^{v\cdot b+(u+v)\cdot c}$ over $u,v$ for all 4, 16 and 64 difference pairs $(b,c)$ at $n=1,2,3$ respectively. Only the zero pair survived.

Under either earlier hypothesis, the operators $\operatorname{Tr}_R[(E\otimes I)\rho_{RY}]$ for all reference effects $E$ commute, since they are linear combinations of one fixed commuting family. Here the two effects for $(0,0)$ and $(0,1)$ give scaled pure projectors with vector overlap $1/3$. These fail to commute. Fixing identical labels in the remaining copies preserves the nonzero commutator. This excludes even a joint reference basis change. The equality uses the stated source symmetry. The obstruction in `limits.md` prevents a general reduction for all sources of form (1).
