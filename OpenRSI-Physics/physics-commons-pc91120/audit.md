The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent check of the two-hole construction

Reviewed on 2026-12-27 at 07:55 UTC against the [accepted text](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329), including the requests on [uniformity and the exact algorithm](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8107774505) and [the fixed sampler](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8110396843).

I read the initial proof 138AC914… and ran the initial check 1ABB6AAB…. I suggested specifying the convention for contraction normalization since the coordinates of a Löwdin projector can change under AO rescaling. The revision accounts for this. I found no remaining required correction in the reviewed proof.

* Revised proof SHA256 63216780B16E7923DDCAC5E401D38E3CCB826FBE90FFCA5E7A6BFC0292C1CFB4
* Revised check SHA256 4C1F0C0384682C07ACC3EDE1710C6F341D2C52CFE3656D87A1CDB80655C25DEC

## Quantifiers and algorithm

1. The issue explicitly permits the whole fragment, empty environment and $N=\min(q(M),D)$. Here $D=M^2$ and $N=D$. The question places no lower growth restriction on $D$ beyond $D\ge 2$. The nontrivial compactness requirement is the vanishing maximum weight. This follows by convergence in norm to a vector on the H pair with each coordinate bounded by $1/m$ after the two independent hole transformations. In particular the example yields no lower bound on classical diagonalization in general.
2. A fixed nonzero rational witness value of $d$ in each remote open interval eventually passes the arithmetic test at **all** larger sizes. For each threshold one may use a single such interval above it. This proves eventual main-branch operation and escape to infinity, without computing an onset. The fallback has all the required all-index properties. In either case the minimum spacing is $1/2$. In the main branch $R\le M$ keeps the remaining blocks far away. For $M\ge2050$ the four Hadamard groups fit since $4(m-1)\le M-6$ and $m\ge256$. The largest possible loss in (2) is below $.04^{-7}5^7 20^{21}<10^{43}$. The resulting (4) implies (6) with slack even at the minimum $M$.
3. At the closed-shell initializer only the two equal largest one-electron diagonal entries can be omitted. After the single swap the opposite hole assignment cannot itself be reached by a single swap. The strict diagonal improvement uses the Coulomb energy of the nonzero product $XY$, which would be lost under numerical cutoffs. The opposite assignment has positive coupling in the signed hole convention and the unique infinite score. Its addition costs one budget unit. The smaller eigenvector is simple and spans the joint odd-odd antisymmetric line, so **every** external coupling from this vector vanishes exactly. A diagonal change of determinant signs has no effect on this fact or the scores. Budget two stops by size, every larger budget including $D$ stops by the active-set rule. The selected space is orthogonal to the isolated low-energy trial. The minimum on that orthogonal complement is bounded below by $-3.016$ before adding the full-shell constant, whereas the trial is below $-3.67$. The common physical shift also keeps all these values below the ambient zero.
4. The prescribed time step gives $0<\omega\Delta t\le\pi$ on excited energies above the ground. The rephased average is a proof device. Its excited norm is bounded by $1/(4q^2\Delta)$ by the geometric sum and $\sin(x/2)\ge x/\pi$ on $[0,\pi]$. Every coordinate of magnitude at least $M^{-3}$ is detected at some fixed grid point with probability per shot at least $M^{-46}/4$ for large $M$. The miss probability is at most $M^2\exp(-S^{\rm shot}M^{-46}/4)$. Orthogonal projection drops weight at most $M^2 M^{-6}$ and the energy loss is at most $20 M^{-4}$. No replacement sampler or ranking step is used.

## Uniformity and arithmetic

The full-shell contractions have the signs in (1). Replacing one occupied orbital by the empty direction in the Fock equation gives $Fv-\mathcal J_vv$. At the isolated solution differentiation in the H even direction yields $F_g-J_{gu}-2K_{gu}$. Other dimers have zero cross contraction. The derivative norm is below $.84$, including the largest positive competing Fock value below $.780$ and the negative eigenvalues above $-1.925$. The stated second-derivative and interblock bounds leave the contraction factor below $.9$. The physical Fock complement lies below $.780$ at isolation and the desired empty direction above $1.44$. The fixed point thus selects the highest eigenvector, as required for an aufbau projector with one missing orbital. A global RHF minimum is not required by the issue.

The geometry decision uses the same dyadic precision on both calls and no comparison to an exact irrational. Integer square-root bisection may take the lower endpoint. The elementary sums up to $n^{12000}$ permit exact common denominators of bit length $O(n^{12003}+n^{12000}\log n)$, even with the argument bit-length allowance of $n^3$. A dyadic matrix series needs $O(n^{22000})$ bits by repeated multiplication. Common powers of two and one shared rational normalization per fixed-point iterate suffice. The bounds in §7 leave slack for scans and the single-tape conversion, since $2(30000+3\cdot70000)=480000<600000$ and $2052^{600000}<2^{10^9}$. Thus one explicit polynomial covers all sizes and precisions. These are mathematical bit bounds. The full generator at such precisions has not been executed.

## Independent finite checks

I compared the H and He coefficients against [BSE](https://github.com/MolSSI-BSE/basis_set_exchange/blob/master/basis_set_exchange/data/sto/STO-3G.1.json) blob c8fd5127d22dccf727c44e983d493bc88c77721b and [PySCF](https://github.com/pyscf/pyscf/blob/master/pyscf/gto/basis/sto-3g.dat) blob 3872f2b96504636679a6f3ad79bb15697ec6dbae. The original and revised checkers both passed at 220 bits. The extra tests below can be run in the checker directory with Python and python-flint.

The first check expands the electron Hamiltonian on signed hole determinants for integer examples with all integral symmetries. It passed all 978 entries at sizes 2 through 5. The second reuses the primitive contraction loops with an alternative error-function Boys formula at 310 bits. It computes Krylov moments $m_j$ directly in the full 16-dimensional space. Their Hankel determinant equals $d(1)^2\det G_7$ since it is the Gram determinant of the physical Krylov vectors. Writing $K$ for the three-vector even Gram matrix gives $\det G_7=8\|v_0\|^4(\det K)^4$ by the symmetric-square basis change. I obtained the following magnitudes to the displayed precision.

| Table | $\lvert d(1)\rvert$ from moments |
|---|---|
| BSE | 0.000114461941368691987994214 |
| PySCF | 0.000114461974256419083972468 |

```python
from itertools import product
from random import Random
rand=Random(120)
for M in range(2,6):
    J=range(M)
    pair=lambda i,j: tuple(sorted((i,j)))
    idx=lambda i,j,k,l: pair(pair(i,j),pair(k,l))
    h0={pair(i,j):rand.randrange(-20,21) for i,j in product(J,repeat=2)}
    v0={idx(i,j,k,l):rand.randrange(-20,21) for i,j,k,l in product(J,repeat=4)}
    h=lambda i,j:h0[pair(i,j)]
    V=lambda i,j,k,l:v0[idx(i,j,k,l)]
    F=lambda i,j:h(i,j)+sum(2*V(i,j,l,l)-V(i,l,l,j) for l in J)
    shift=sum(h(i,i)+F(i,i) for i in J)
    def apply(b,*seq):
        s=1
        for x in seq:
            mode=abs(x)-1
            if ((b>>mode)&1) == (x>0):return 0,0
            s*=(-1)**((b%(1<<mode)).bit_count())
            b^=1<<mode
        return b,s
    legs=[(2*h(i,j),(-j-a-1,i+a+1)) for i,j in product(J,repeat=2) for a in (0,M)]
    legs+=[(V(i,j,k,l),(-j-a-1,-l-c-1,k+c+1,i+a+1)) for i,j,k,l in product(J,repeat=4) for a,c in product((0,M),repeat=2)]
    bd={apply((1<<(2*M))-1,-j-M-1,-i-1)[0]:(i,j,apply((1<<(2*M))-1,-j-M-1,-i-1)[1]) for i,j in product(J,repeat=2)}
    for b,(k,l,q) in bd.items():
        acc={d:0 for d in bd}
        for coeff,seq in legs:
            out,s=apply(b,*seq)
            if s:acc[out]+=s*coeff
        for d,(i,j,p) in bd.items():
            assert acc[d]*q*p==2*((shift*(i==k and j==l)-F(i,k)*(j==l)-F(j,l)*(i==k))+V(i,k,j,l))
    print('M',M,'all',len(bd)**2,'entries pass')

from itertools import product
from flint import arb as A, arb_mat as Mat, ctx
import check
ctx.prec=310
def erf_boys(z):
    if z < A("1e-60"): return A("1 +/- 1e-58")
    return (A.pi()/z).sqrt()*z.sqrt().erf()/2
check.boys=erf_boys
for tab in check.tables:
    S,h,V,F=check.integrals(tab,[2,2,1,1],[("-.25",0,0),(".25",0,0),(0,0,1),(0,0,"1.5")])
    print('Sii',S[0,0].str(22),S[2,2].str(22))
    I=list(product(range(4),repeat=2))
    G=Mat([[S[i,k]*S[j,l] for k,l in I] for i,j in I])
    H=Mat([[V[i,k,j,l]-F[i,k]*S[j,l]-S[i,k]*F[j,l] for k,l in I] for i,j in I])
    T=G.inv()*H
    d=[1,-1,0,0]
    seed=Mat([[d[i]*d[j]] for i,j in I])
    vals=[]
    curr=seed
    for k in range(13):
        vals.append((seed.transpose()*G*curr)[0,0])
        curr=T*curr
    U=Mat([[0,1,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    g=(U.transpose()*S*U)
    K=Mat([[g[i,j] for j in range(1,4)] for i in range(1,4)])
    detG=8*(2*S[0,0]-2*S[0,1])**2*K.det()**4
    ratio=Mat([[vals[i+j] for j in range(7)] for i in range(7)]).det()/detG
    print("Hankel sqrt ratio",ratio.sqrt().str(24))
    # Also test the change in determinant if every contraction is normalized.
    a,b=S[0,0].rsqrt(),S[2,2].rsqrt()
    # scaling raw coordinates: a²,a²,b²,b²,ab,ab,b². Seed scaled by a².
    print("Normalized", (ratio.sqrt()*a**14/(a**6*b**8)).str(24))
    check.dimers(tab)
```
