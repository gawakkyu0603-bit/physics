# Independent audit of PC-91560

**Assessment.** The proof establishes global balanced optimality for every input specified in [issue 15708](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708). I also checked the stronger concavity assertion and the finite-support strictness claim. I found no unresolved mathematical defect.

## Scope and sources

I compared [catalogue entry 91560](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) with the issue and [Lupu-Gladstein et al. v2, p. 4](https://arxiv.org/pdf/2411.03423#page=4). The order here is $1/2$ and the physical input is fixed, pure on one port and vacuum on the other. The normalization gives the square of the Hilbert–Schmidt norm equal to $\sum |c_n|^2=1$. This proves positivity of the Schmidt sum and validates the use of the increasing concave map $2\log_2$ on its range. The theorem does not require finite mean photon number. It leaves other Rényi orders outside its scope.

## Matrix inequality

[Watrous, Theorem 3.19, Eq. (3.115)](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf#page=25) uses the unsquared fidelity with the factor $1/2$. For definite $P,Q$ the proof's identity for the excess over the minimum gives a trace of a positive semidefinite matrix and requires no commutation of the two factors. In particular $Q=MPM$ has the indicated order. The trial matrices $U$ and $V$ are strictly positive. With $X=M^{1/2}ZM^{-1/2}$ one has
$$
 U=M^{1/2}(I+X^*X)M^{1/2},
 \qquad V=M^{1/2}(I+XX^*)^{-1}M^{1/2}.
$$
These formulas give precisely the two resolvent sums in Eq. (3). The identity reduces their combined trace contribution to $2\operatorname{Tr}(PM)$ after using $Q=MPM$. The other two trace terms equal $2F(P,Q)$ together. Dividing by two yields Eq. (2) in the correct direction. Adding $\epsilon I$ to the initial pair before applying any maps and then using continuity proves the claim for singular inputs, without assuming a nonsingular minimizing matrix in that case.

As an independent reformulation, factor $A=RR^*$, $B=SS^*$. For rectangular factors $F(A,B)=\|R^*S\|_1$ by equality of nonzero singular values. Set $U=R^*S$, $V=R^*Z^*S$, $W=R^*(Z^*)^2 S$ here, using new letters local to this paragraph. Concatenating the factors of the positive terms gives Eq. (2) in the form
$$
 \left\|\begin{bmatrix}U&V&V&W\end{bmatrix}\right\|_1+
 \left\|\begin{bmatrix}U\\V\\V\\W\end{bmatrix}\right\|_1
 \le 2\left\|\begin{bmatrix}U&V\\V&W\end{bmatrix}\right\|_1 .
$$
All rectangular complex triples of the same size arise in this way. Take $R$ to be the inclusion into the first block of three equal row blocks, $S$ the stack of $U,V,W$ and $Z^*$ the backward block shift. This checks the factor placements and the repeated middle contribution independently of the resolvent notation.

## Splitter and limiting statements

* The truncated Hankel identity is $L^*H=HL$ because both sides increment the total index. When one increment would leave the matrix, the entry on the other side is zero by the photon cutoff. Its adjoint gives $H^*L=L^*H^*$ for complex amplitudes. Thus each iterate of the trace-adjoint map applied to $HAH^*$ is the corresponding iterate on $A$ conjugated by $H$. No reality assumption on the amplitudes is needed.
* The factors $1/\sqrt m$ enter twice in each term $ZXZ^*$, so the diagonal coefficients are $\binom ja m^{-a}$. For each fixed $a$ these converge to $T^a/a!$ when $j/m\to T$, including $T=0$ and $a=0$. The other side has the complementary limit even at $T=1$. Consequently both endpoints and both neighboring interpolation values converge. Pointwise limits of the concavity inequalities suffice.
* At fixed finite cutoff $N>0$ chosen to be the highest occupied number, column reversal yields a triangular matrix with nonzero diagonal. Thus the Gram matrix is positive definite throughout the open interval and the trace of its square root is real analytic even through eigenvalue coincidences. An affine segment in the interior would extend throughout that interval. Continuity, equal endpoint values one, and rank at least two in the interior rule this out. The vacuum is constant. Infinite coherent states provide another reason to restrict the strictness claim to the stated finite-support case.
* Damping makes the sum of anti-diagonal trace norms finite uniformly in $T$, since $\sum_n(n+1)r^{2n}<\infty$. The Hilbert–Schmidt convergence as $r\uparrow1$ follows from dominated convergence of $\sum_n(1-r^n)^2|c_n|^2$. It implies operator norm convergence, hence convergence of each ordered singular value. Partial sums give the required lower semicontinuity, while multiplication by two contractions gives the reverse inequality at every finite value. This also handles trace norm $+\infty$. If an interior point has infinite value, every other interior point lies between that point and one endpoint, so concavity forces infinity there as well. Transposition preserves singular values, giving the claimed symmetry.

## Added Section 4 on symmetric qubits

I checked the revised manuscript with SHA-256 prefix 2266c3b1e0bc4705. In a Dicke component of weight $a+b$ there are exactly $\binom ja\binom{m-j}b$ strings with the indicated split. The coefficient in normalized block Dicke bases therefore has the stated square-root factor. The factor $m^{(a+b)/2}$ in the Hankel matrix cancels both diagonal grid factors exactly. Padding introduces zero singular values and the boundary shift identity still holds. The midpoint inequality applies for $m\ge2$, and the two values at $m=1$ are equal. Exchanging the two blocks transposes the coefficient matrix, so discrete concavity gives a maximum at the most even split. I independently enumerated all bit strings for $1\le m\le10$ and all splits, confirming the 1,000 resulting multiplicities and the total count for each weight. The statement here concerns permutation-invariant pure vectors.

## Reproduction and independent diagnostic

On 2026-12-31 I checked the manuscript with SHA-256 prefix `8dd4fcb85c6b0552` and the supplied checker with prefix `5ea3e335c4ded030`. Running `python -I -B check.py` in its directory reproduced all four recorded lines. The following separate diagnostic used NumPy 2.4.2. It tested 640 rectangular triples and 19,800 second differences for complex superpositions. The smallest sampled relative block gap was approximately $0.07494$, and the smallest positive second-difference gap was approximately $4.54\times10^{-6}$. These floating-point checks are supplementary to the analytic argument.

```python
import numpy as np, math
rnd=np.random.default_rng(91560)
def z(*shape):
    return rnd.standard_normal(shape)+1j*rnd.standard_normal(shape)
def norm(x): return np.linalg.svd(x,compute_uv=False).sum()
count=0; worst=1
for m in range(1,9):
    for n in range(1,9):
        for _ in range(10):
            u,v,w=z(3,m,n)
            mid=norm(np.block([[u,v],[v,w]]))
            sides=norm(np.hstack([u,v,v,w]))+norm(np.vstack([u,v,v,w]))
            gap=2-sides/mid
            assert gap>=-1e-11
            count+=1
            worst=min(worst,gap)
print(count, 'rectangular block trials, minimal scaled gap',worst)
count=0; worst=1
for n in (1,2,3,5,8,12,18,24):
    i,j=np.indices((n+1,n+1)); idx=i+j
    coefficients=np.array([[math.sqrt(math.comb(x+y,x)) for y in range(n+1)] for x in range(n+1)])
    for _ in range(25):
        c=z(n+1)
        c=np.pad(c/np.linalg.norm(c),(0,n))
        base=c[idx]*coefficients
        s=np.array([norm(base*t**(i/2)*(1-t)**(j/2)) for t in np.linspace(0,1,101)])
        gaps=-np.diff(s,n=2)
        assert max(abs(s-s[::-1]))<1e-11 and min(gaps)>0
        if n==1:
            assert max(abs(s**2-(1+2*abs(c[1])**2*np.sqrt(np.linspace(0,1,101)*np.linspace(1,0,101)))))<1e-11
        worst=min(worst,min(gaps))
        count+=len(gaps)
print(count, 'complex-input second differences, minimal strict gap',worst)
```
