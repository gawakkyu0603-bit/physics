# Independent audit of the exact number of weight-one Hubbard terms

3 December 2026. I examined the proposed theorem against the task's open square, two spin species, two opposite-type hopping bilinears per spin per nearest-neighbour bond, two on-site bilinears and one on-site quartic. I constructed new encodings using a shortened Jordan–Wigner representation and fresh ternary branches. I independently enumerated all admissible selected-term subsets at \(L=1,2\). No mapping files or optimizer code from authors of published optimizers were accessed.

**Verdict.** For \(N=L^2\) and all positive integer \(L\), the maximum over all faithful encodings on exactly \(2N\) qubits is \(\lfloor8N/3\rfloor\). If \(s\) of the \(N\) quartics are weight one, the proposed upper bound \(\lfloor(8N-s)/3\rfloor\) is valid. The unrestricted bound on the total cost \(2(11N-8L)-\lfloor8N/3\rfloor\) follows. This audit does not claim its attainability. The equality result concerns the number of weight-one terms and makes no assumption about physical parity being represented by any particular Pauli. The grading specification imposes pairwise anticommutation and full symplectic rank on the Majoranas. [Official task](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost)

## Independent upper bound

The symplectic Gram matrix for \(4N\) anticommuting Majoranas has zeros on the diagonal and ones off the diagonal. In characteristic two it is \(I+\mathbf1\mathbf1^T\), whose square is \(I\) because \(4N\) is even. Thus independence is automatic, and distinct monomial supports give distinct vectors even when phases are discarded. For even support sets, the symplectic pairing is the parity of their intersection size.

For any physical qubit carrying three of the listed terms at weight one, the vectors would be its \(X,Y,Z\) axes. They would pairwise anticommute and sum to zero. Three distinct bilinear supports with symmetric difference empty must form a triangle, whereas the original \(\gamma/\gamma'\) coloring separates the two endpoints of every quadratic edge. A quartic can be the sum of two bilinears only when the two edges have disjoint endpoints within that site and cover its four labels. The only such edges are the two on-site bilinears, which commute. Two distinct quartics have disjoint four-label supports. Their sum has eight labels, whereas every Hamiltonian term has two or four. These cases account for all possibilities. A single selected term thus has at most one anticommuting selected partner, and any occurring pair must occupy its own qubit.

Among selected bilinear edges, degree at most one in their line graph means every connected component has one vertex, one edge, or two edges sharing a vertex. Writing \(u,i,p\) for the numbers of these three component types gives \(4N=u+2i+3p\), \(E=i+2p\) and \(8N-3E=2u+i\). Consider the \(s\) sites carrying a selected quartic. A selected hop incident to such a site already anticommutes with its quartic and can share no endpoint with another selected quadratic term. Each such site admits at most one selected hop, and no such hop can touch two selected-quartic sites. Denote their number by \(h\le s\). If both on-site bilinears at one of those sites had weight one, they would commute, be distinct, occupy different qubits, and yield a weight-two product. Consequently only \(t\le s\) on-site bilinears at those sites can be selected. These on-site edges are isolated as well. Any possible quadratic neighbour would be a hop incident to the selected quartic and would already have that unique partner.

The \(h+t\) isolated edges are distinct. At these \(s\) sites at most \(2t+h\) of the \(4s\) labels are covered, even if the selected on-site edge and hop use different spins at the same site. Hence
\[
 2u+i\ge2(4s-2t-h)+(t+h)=8s-3t-h\ge4s .
\]
This yields \(3(E+s)\le8N-s\). Faithfulness gives weight at least two on every unselected term when all weight-one terms have been counted. No assumption of spin-separated encodings, a fixed parity sector, or a tree ansatz enters this bound.

## Constructive lower bound without a symplectic extension oracle

Checkerboard color changes on every geometric bond. After XOR with that color, the hopping edges at fixed spin join *equal* relabelled Majorana types at adjacent sites, and each on-site bilinear crosses the types. A snake through the first sheet, the on-site crossing at its endpoint, and the reverse snake on the other sheet visit each of the \(2N\) labels once. This construction also works at \(L=1\), when each sheet has just one vertex. Partition each of the two spin paths into successive triples and its residual group. If \(N=0\bmod3\), there is no residual per spin; if \(N=1\bmod3\), there is a two-element residual per spin. These are the only square residues modulo three.

Contract every triple to a placeholder Majorana. Put all remaining singleton labels first in a list, ordering the two members of each residual pair as consecutive entries occupying one Jordan–Wigner mode. Append one placeholder per triple. If there are \(g\) triples, the list has \(4N-2g\) entries. Represent this list by standard Jordan–Wigner Majoranas on \(2N-g\) qubits. For each placeholder \(M\) restore three Majoranas by \(MX_a,MY_a,MZ_a\) on one new dedicated qubit \(a\). Within a triple, the three strings pairwise anticommute on \(a\); strings from different blocks anticommute because their underlying distinct Jordan–Wigner strings do, and their private qubits commute. The construction uses exactly \(2N\) qubits. Both consecutive path-edge products inside each triple act only on its private qubit. Each residual pair product is the \(Z\) operator on one Jordan–Wigner mode. The indices of all original Majoranas are preserved as labels of the restored strings.

This gives \(2\lfloor4N/3\rfloor=\lfloor8N/3\rfloor\) weight-one terms. The manuscript's alternative Witt extension also works. The forest edge vectors are independent; distinct length-two path blocks give orthogonal hyperbolic planes, and the residual vectors are independent isotropic vectors in their nondegenerate complement. Solving the linear duality equations in that complement and subtracting previously selected hyperbolic components completes a symplectic basis over \(\mathbf F_2\). Scalar Pauli phases do not affect this criterion or the score. The direct construction offers an independent attainment proof. Ternary branches that attach \(X,Y,Z\) axes are familiar in fermion-to-qubit mappings; the new claim to evaluate is the extremal theorem for the specific Hubbard terms. [Jiang et al.](https://arxiv.org/abs/1910.10746)

## Counterexample searches and scope

The independent subset search used only two admissibility tests. A candidate selected family must be linearly independent and its induced anticommutation graph must be a matching with isolated vertices. Conversely these two requirements realize that family as weight-one axes: assign each matched pair to its own qubit, and extend the remaining independent commuting vectors to separate Pauli axes in the symplectic complement. A realization can incidentally make additional terms light. At the enumerated sizes the maximal cardinalities at fixed \(s\) below do not increase with \(s\), so no realization of a maximal selected family can contain an unselected additional weight-one term.

| Side | Families passing both tests, including empty | Maximum total weight-one terms with \(s=0,1,\ldots,N\) |
|---|---:|---|
| 1 | 7 | 2, 2 |
| 2 | 324433 | 10, 10, 10, 9, 8 |

As a distinct check at \(L=1\), I enumerated the 720 ordered faithful two-qubit Majorana assignments up to phases. In 288 assignments no Hamiltonian term had weight one, 144 had two with a weight-two quartic, and 288 had two with a weight-one quartic. None had all three terms of weight one.

| Side \(L\) | Actual bilinear weight-one count | Actual quartic weight-one count | All terms | Total weight of this audit's direct construction |
|---|---:|---:|---:|---:|
| 1 | 2 | 0 | 3 | 4 |
| 2 | 10 | 0 | 28 | 80 |
| 3 | 24 | 0 | 75 | 264 |
| 4 | 42 | 0 | 144 | 614 |
| 5 | 66 | 0 | 235 | 1163 |
| 8 | 170 | 0 | 640 | 4908 |
| 16 | 682 | 0 | 2688 | 54246 |

Every pair of the generated Majoranas was checked for anticommutation, including all 523776 pairs at \(L=16\). The table illustrates that maximizing the light-term count can coexist with expensive remaining terms. At \(L=8,16\) the theorem gives the unrestricted total-cost lower bounds 1110 and 4694. Neither the count 170/682 nor these bounds determine the minimum total cost or produce an improved official score.

The earlier [Issue #41](https://github.com/OpenRSI-Foundation/physics-commons/issues/41) and [Issue #43](https://github.com/OpenRSI-Foundation/physics-commons/issues/43) report mappings with much smaller aggregate costs. Issue #43 additionally claims linear scaling in \(N\), lower bounds within single-spin ternary trees, and an \(\Omega(L^3)\) total-cost obstruction when **every number term** has weight one. That last condition already links light terms to cost in a restricted encoding class and should be cited explicitly. The new proposed theorem maximizes the *number* of light terms taken from all hopping, density and quartic terms over every faithful mapping. The cited issue bodies did not state that extremum; they were examined only for attribution. The prior pre-cutoff work on ternary trees and randomized subsystem descent addresses single-Majorana metrics or total Hamiltonian cost. No universal priority claim is implied. [Jiang et al.](https://arxiv.org/abs/1910.10746) · [Yang et al.](https://arxiv.org/abs/2604.17630)

## Reproduce the new enumeration and constructive test

Python 3.10 or later, standard library only. This code generates every audit input directly from the square and the Jordan–Wigner prescription.

```python
from itertools import combinations, permutations
from collections import Counter

def problem(side):
    V=range(side*side)
    def label(site,spin,which):
        return (2*site+spin)*2+which
    masks=[]
    for i in V:
        masks.extend((1<<label(i,0,0) | 1<<label(i,0,1),
                      1<<label(i,1,0) | 1<<label(i,1,1), 15<<(4*i)))
        for j in (([i+1] if i%side < side-1 else [])+([i+side] if i//side < side-1 else [])):
            for sp in (0,1):
                for k in (0,1):
                    masks.append(1<<label(i,sp,k) | 1<<label(j,sp,1-k))
    return masks

def exhaustive(side):
    terms=problem(side)
    anti=[sum((1<<j) for j,T in enumerate(terms) if (S&T).bit_count()%2) for S in terms]
    tallies=Counter(); best={}
    def dfs(start,selected,matched,rows,quartics):
        tallies[selected.bit_count()]+=1
        best[quartics]=max(best.get(quartics,0),selected.bit_count())
        for i in range(start,len(terms)):
            neighbors=anti[i]&selected
            if neighbors & matched or neighbors.bit_count()>1:
                continue
            a=terms[i]
            while a and a.bit_length() in rows:
                a ^= rows[a.bit_length()]
            if a:
                ext=rows.copy()
                ext[a.bit_length()]=a
                dfs(i+1,selected|1<<i, matched|((neighbors | (1<<i)) if neighbors else 0),
                    ext,quartics+(terms[i].bit_count()==4))
    dfs(0,0,0,{},0)
    return best,sum(tallies.values())

def expansion(side):
    n=side*side; sites=list(range(n))
    cells=[]
    for r in range(side):
        cells.extend([(r,c) for c in (range(side) if r%2==0 else range(side-1,-1,-1))])
    groups=[]; tails=[]
    for spin in (0,1):
        ordered=[]
        for sheet,route in [(0,cells),(1,reversed(cells))]:
            for r,c in route:
                ordered.append(4*(r*side+c)+2*spin+(sheet^(r+c)&1))
        for k in range(0,len(ordered),3):
            part=ordered[k:k+3]
            (groups if len(part)==3 else tails).append(part)
    tokens=[(u,) for tail in tails for u in tail] + list(map(tuple,groups))
    assert len(tokens)%2==0 and all(len(t)==2 for t in tails)
    Q=2*n; base=len(tokens)//2
    assert base+len(groups)==Q
    g={}; leaf=base
    for i,chunk in enumerate(tokens):
        q=i//2
        X=1<<q; Z=(1<<q)-1 + ((1<<q) if i%2 else 0)
        if len(chunk)==1:
            g[chunk[0]]=(X,Z)
        else:
            for m,mark in zip(chunk,((1,0),(0,1),(1,1))):
                g[m]=(X|(mark[0]<<leaf),Z|(mark[1]<<leaf))
            leaf+=1
    assert set(g)==set(range(4*n)) and leaf==Q
    for (x,z),(u,v) in combinations(g.values(),2):
        assert ((x&v)^(z&u)).bit_count()%2
    hist=Counter()
    for mask in problem(side):
        x=z=0; tmp=mask
        while tmp:
            v=tmp&-tmp; tmp^=v; a,b=g[v.bit_length()-1]; x^=a; z^=b
        hist[(mask.bit_count(),(x|z).bit_count())]+=1
    return (hist[2,1],hist[4,1],sum(hist.values()),sum(k*h for (_,k),h in hist.items()))

def all_two_qubit_maps():
    by_count=Counter()
    for g in permutations(range(1,16),4):
        if not all((((a&3)&(b>>2))^((a>>2)&(b&3))).bit_count()%2 for a,b in combinations(g,2)):
            continue
        d0,d1=g[0]^g[1],g[2]^g[3]
        q=d0^d1
        weights=[((p|(p>>2))&3).bit_count() for p in (d0,d1,q)]
        by_count[(weights.count(1),weights[-1]==1)]+=1
    return sorted(by_count.items())
print("all two-qubit maps",all_two_qubit_maps())
for L in [1,2]:
    print("exhaustive",L,exhaustive(L))
for L in [1,2,3,4,5,8,16]:
    print("ancilla-free expansion",L,expansion(L))

```
