# PC-91572 · Prior work and a sharper absolute remainder

Supplement to [#15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861). Equation numbers refer to the [fixed proof](https://github.com/gawakkyu0603-bit/physics/blob/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91572/proof.md).

## Attribution and scope

The reduction of a transformed local tensor to a hard-core gas of connected edge sets is standard. See [Casel et al., §4, Lemma 4.1](https://arxiv.org/pdf/1905.03194#page=14) for the Holant-to-polymer identity. The tree estimate in §4 of the proof uses the **Kotecký–Preiss criterion** with size function $a\,n(P)$ and the **generalized Penrose identity with a minimum-spanning-tree partition**. See [Fernández and Procacci, (2.15)](https://arxiv.org/pdf/math-ph/0605041#page=4) and [§4.1, Proposition 5](https://arxiv.org/pdf/math-ph/0605041#page=10). The sum over incompatible polymers includes the polymer itself.

[NickPlaysCrypto, PR 251469](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L155) already gives the rotation, a convergent series grouped by edge degree, and coefficientwise integration of the branch marker. [Qian, #15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854) also gives an explicit series with a geometric tail. The specific estimate in #15861 takes absolute values **after** summing the finitely many spanning subgraphs inside each overlap coefficient $U$, **before** summing distinct polymer tuples. It tolerates arbitrary independent polymer phases and a complex branch marker $|S|\le\sqrt{3/2}$. It gives neither a closed form nor a fixed-dimensional elementary integral.

## A smaller bound from the same exploration

Let $N$ count tuple vertices with multiplicity and $B$ the degree-three vertices with multiplicity. At a vertex $v$ let $C_{n,b}$ count polymers through $v$ having $n$ vertices and $b$ of degree three. Use the deterministic exploration of §3 up to size 17. On tori take both circumferences greater than 36 so this neighborhood embeds. The infinite-plane estimates follow by stabilization.

First, in the full weighted result the constant $3/50$ can be replaced by **$1/125$**. Put $a=1/125$ and $w=1/[4(1-a-1/100)]$. The same terminating-path probability bound, now retaining all sizes below 18, gives
$$
 \sum_{n<18,b} C_{n,b}w^n(3/2)^{b/2}
       +\tfrac89(3w)^{18}<a .
$$
Since $e^{a+1/100}/4\le w$, §4 gives the asserted bound with the original weight $N e^{N/100}(3/2)^{B/2}$.

For the **absolute tail at $N>12$** with $|S|,|t|\le1$ one can do better. Set $x=4/5$. At each processed vertex choose among allowed continuations with probabilities proportional to $x^{l-k}$, where $k$ counts occupied edges from earlier vertices and $l$ counts occupied edges to later ones. The root normalizer is $Z=3x^2+x^3$. For $k=1,2,3$ the normalizers are at most $2+x,\ x^{-2}+x^{-1},\ x^{-3}$ respectively, all at most $c=45/16$. Fewer free edges only decrease these sums. On any terminating path $\sum(l-k)=0$ since each occupied edge contributes once at each end. Its probability is therefore at least $1/(Zc^{n-1})$. Terminating events are disjoint.

Now put $a=3/1250$, $q=1/[4(1-a)]$. The rooted polymer majorant splits into
$$
 L=\sum_{n<18,b} C_{n,b}q^n,\qquad H=(Z/c)(cq)^{18},\qquad L+H<a.
$$
Here $H$ bounds the sizes at least 18 by the probability estimate and $cq<1$. As $e^a/4\le q$, the tree argument bounds the **$N$-weighted** tuple sums by $L,H$ separately according to the size of the marked polymer. Count every possible marking at the root and use permutation symmetry to put the marked occurrence in the first slot, as in §4.

Use the majorizing moduli $4^{-n}$ throughout. At $N\le12$ the exact weighted absolute subtotal is
$$
 J=3/4^6+30/4^{10}+51/4^{12}.
$$
The 51 consists of 30 individual rooted polymers and $3\cdot7$ ordered pairs of intersecting hexagons with the first marked at the root, repetitions included. These terms all belong to the short marked class. Dividing the remaining classes by their minimum possible $N$ yields
$$
 \sum_{N>12}|\text{rooted tuple terms of (1)}|
 \le (L-J)/13+H/18 < 9\cdot10^{-5}.
$$
The bound remains valid for independent phases. The [rigorous entropy estimate of Abért, Csikvári and Hubai, Table 1, hex](https://arxiv.org/pdf/1405.6740#page=15) is much more precise at the physical point. The improvement here concerns absolute summability under phase changes.

## Exact checks

Run this Python fragment beside the submitted [words.py](https://github.com/gawakkyu0603-bit/physics/blob/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91572/words.py), with assertions enabled. It checks the finite inequalities above. The large-polymer and tree arguments are analytic.

~~~python
from fractions import Fraction as F
from words import words

C = words(17)
assert sum(C.values()) == 4288 and all(b % 2 == 0 for n, b in C)
a = F(1, 125)
w = 1 / (4*(1-a-F(1,100)))
assert sum(v*w**n*F(3,2)**(b//2) for (n,b),v in C.items()) + F(8,9)*(3*w)**18 < a
x, c, a = F(4,5), F(45,16), F(3,1250)
Z, q = 3*x*x+x**3, 1/(4*(1-a))
assert max(2+x, x**(-2)+x**(-1), x**(-3)) <= c and c*q < 1
L = sum(v*q**n for (n,b),v in C.items())
H = Z/c*(c*q)**18
J = F(3,4**6)+F(30,4**10)+F(51,4**12)
assert L+H < a and (L-J)/13 + H/18 < F(9,100000)
~~~
