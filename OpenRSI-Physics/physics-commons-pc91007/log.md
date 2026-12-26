# Development record for PC-91007

26 December 2026 UTC. Technical record of the solution of the cubic-memory rotor problem. The main [proof](solution.md) uses [check.py](check.py) for an exact comparison of two scalar lines.

## Scope and sources

The statement was checked against [issue 9008](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008) and the designation [PC-91007](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008#issuecomment-8102533399). I read the [pinned proof](https://github.com/DelicateNorman/cosine-memory/blob/55f47506de51e5547331fc7386e9a2f6ab39ddb5/proof.md) and [development log](https://github.com/DelicateNorman/cosine-memory/blob/55f47506de51e5547331fc7386e9a2f6ab39ddb5/log.md) by Xinglang Zhang and Zhiqing Cui. Their fixed-ray, traveling-wave and small-amplitude arguments identify the remaining difficulty with unrestricted time-dependent fields. The present proof covers reversals and moving directions without dividing by the memory amplitude, imposing a symmetry or passing to a truncated evolution. This source check does not establish priority beyond the material examined.

## Work and corrections

- Around 20:48–20:50. Starting from the exact moment and entropy derivatives, tested a linear combination of their primitives. Eliminating the field leaves a spatial inequality involving Fisher information and the inverse second-moment matrix. Oppositely directed narrow peaks can make the cubic moment negative. A finite Fourier search over squared trigonometric polynomials tested this failure mode for the preliminary functional $A\cdot p-\alpha H$. It used CPython 3.14.11, NumPy 2.4.2, SciPy 1.17.1 and seed 27. The exploratory computations do not certify a continuum inequality.
- Around 20:51–20:52. The weight $h=1-\cos x$ gives $E[(hu)_x^2/(hu)]=E[h u_x^2/u]+1-r$. The change of mass variable for $hu$ turns its cubic term into a Dirichlet estimate. The residual polynomial factors, giving the positive part via Hölder and antipodal pairing. For the original density an antiperiodic test function retains the constant-state value in the cubic bound.
- Around 20:52–20:54. A preliminary scalar lower bound failed for intermediate $r$ and weakly anisotropic second moments. The correction $+(5/2)|p|^2$ in $L$ reduces the loss from completing the square by $(25/4)s(1-s)B$. Comparing the two affine bounds together covers the transition. One exploratory estimate used a coefficient near 2.34 in front of $b^4/s$ outside the range justified by its integral estimate. The proof instead treats $0<a\le1$ and $a\ge1$ separately and uses $4/3$ throughout. The exact certificate passed on 1,831 closed boxes.
- Around 20:55–20:57. Wrote the proof, checked the normalization of the memory term against the issue, and verified the endpoints on the full time axis using monotonicity and sequences with vanishing derivative. A second rational computation in the variables $w=1-2s$ and $y=Y/r^2$ checked the range $1/10\le r\le1$ with the explicit margin $1/50$ on 931 closed boxes.

## Reproduction

Run `python -B check.py` in this directory. It needs only the Python standard library. The expected output is

```text
PC-91007 exact scalar Lyapunov certificate passed
Closed boxes by depth: [(2, 1), (3, 18), (4, 64), (5, 262), (6, 512), (7, 311), (8, 339), (9, 324)]
Total: 1831
```

For the optional cross-check below the first interval is $[l,h]$ for $r$ and the second is $[u,v]$ for $w$. Divide the left side of (7) by $r^2$, subtract $1/50$ and bound the two lines from below by $a+by$ and $c+ey$. Minimize their maximum on $y\ge\max\{1,2u^2/((1+u)h^2)\}$ by evaluating at the left endpoint or at the crossing. This version bisects the longest side. The main proof uses only positivity, with no prescribed margin.

```python
from fractions import Fraction as F
from collections import Counter
census=Counter()
q=F(209,100)
p=F(21,10)
margin=F(1,50)
def verify(l,h,u,v,d):
    cost=F(3,2)+F(25,16)*v*v+margin
    a=3*q*(1-v)/2-cost
    b=1-4*p*h
    c=q*max((1+2*l)**3*(1-v)/12,4*(1+2*l)**4/243)/h-8*p*(1-l)**3*(1-u)/(27*l)-cost
    e=1-32*p*h*(1-l)**2/27
    y=max(F(1),2*u*u/((1+u)*h*h))
    if e>0:
        if b<0: y=max(y,(a-c)/(e-b))
        if max(a+b*y,c+e*y)>0:
            census[d]+=1
            return
    assert d<30
    if h-l>v-u:
        verify(l,(h+l)/2,u,v,d+1)
        verify((h+l)/2,h,u,v,d+1)
    else:
        verify(l,h,u,(u+v)/2,d+1)
        verify(l,h,(u+v)/2,v,d+1)
verify(F(1,10),F(1),F(0),F(1),0)
assert sum(F(n,2**d) for d,n in census.items())==1
print(margin, sorted(census.items()),sum(census.values()))
```

## Publication check

On 26 December 2026 at 21:07 UTC, searches within Physics Commons for both spellings of the problem number, the source repository name and the main subject phrase returned the proposal #9008 only. This is a dated check of indexed material. The source model is from [Salmaniw and Potts](https://arxiv.org/abs/2612.39293v1), Eq. (7.1), as identified in the proposal. Related work by [Salmaniw et al.](https://arxiv.org/abs/2503.11550v1) addresses well-posedness, stability and bifurcation. Here the claim concerns all bounded complete trajectories under the specific normalization of the question.
