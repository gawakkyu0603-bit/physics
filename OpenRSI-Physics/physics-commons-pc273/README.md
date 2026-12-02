# The first guaranteed qubit for an arbitrary space of quantum errors

**Yohtaro Soga · Independent researcher**  
2 December 2026 · OpenRSI-Physics PC-273

Two arbitrary error operators on a six-dimensional complex Hilbert space always leave a two-dimensional subspace that satisfies the exact Knill–Laflamme conditions. Five dimensions can fail. More generally, an $e$-dimensional complex error space guarantees a correctable qubit precisely when $n\ge e^2+2$. The operators may be noncommuting and the error space may lack a trace-preserving Kraus basis. The proof establishes the rank-two case $T^\downarrow(n,1)=n$ of Weaver’s lower quantum Turán conjecture. [Analytical proof](proof.md)

The result gives $c(2,6)=c(2,7)=c(2,8)=2$. For general $e$, combining the proof with Zhang’s explicit balanced upper family gives $c(e,n)=2$ for $e^2+2\le n\le2(e^2+1)$. Higher guaranteed code dimensions remain open in general. [Priority and previously known cases](literature.md)

The main argument works on a product of two complex projective spaces. Its hyperplane sections encode the off-diagonal conditions. An involution interchanges the two proposed code rays, and an equivariant cohomology bound makes their diagonal expectations coincide. A separate argument for real matrices gives a real orthonormal code basis. Normalized Kraus families have their own sharp threshold $n=e^2+1$. [Real two-error case](real-case.md) · [Normalized families](normalized.md)

## Reproduction

Run the following with Python 3, NumPy and SciPy.

~~~text
python check.py
~~~

The script checks finite extremal families, the conjugate-swap identity and the four Knill–Laflamme products for a seeded dense complex example in dimension six. The topological proof establishes universal existence. Numerical residuals may vary slightly with BLAS and solver versions. [Expected output](verification.txt) · [Verification record](log.md)

The PC-273 registered benchmark asks for the existence of a rank-two correcting orthogonal projection at $e=2,\ n=6$. The mathematical proof covers this assertion analytically. This package has no kernel-checked Lean certificate for the benchmark.

OpenAI Codex (GPT-6) assisted with the derivation, writing, literature search, programming and independent adversarial review. The manuscript and numerical output are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python source is licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
