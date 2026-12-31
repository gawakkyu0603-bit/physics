# Independent audit of the depth and time-grid comparison

Reviewed [proof.md](proof.md), SHA-256 **58524802790242781F050C126DC0BCA2FCCCCDC3B2F69DC4A25B5207DC384CE3**.

**Verdict.** I found no gap in the existence proof or in the uniform relative comparisons (2)–(3). The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) explicitly permits matching bounds up to fixed positive factors as a function of $T$. Here the comparison function is a finite expression in $T$ with a growing number of terms. It can even give relative error tending to zero. Its computational cost grows rapidly and it does not identify an elementary decay law. These qualifications should accompany any statement of the scope of the result.

## Prior scope

I checked [Alves, Baldasso, Moreira and Teixeira, Theorem 4.1, p. 14](https://arxiv.org/pdf/2606.11503v1#page=14) and [Problem 7, p. 39](https://arxiv.org/pdf/2606.11503v1#page=39). The former supplies a joint probability at two times. The latter asks about every time in the interval and the large-time behavior. The solution uses the diamond structure and gives no claim for arbitrary seeds. The stationary expected loss intensity is already in the proposal. The key new comparisons control the depth and the missed losses relative to a many-time event, so they stay useful when the target probability is small.

## Checks on the argument

* A killed generator must keep the diagonal of the unrestricted generator. With this convention the normalized conducting indicator has spectral weights summing to one and first spectral moment $r$, since the scaled stationary loss intensity is $pr$. Hence the logarithmic slope bound follows with exactly the stated constant. The mean offspring is the sum of pivotal probabilities by the conditional variance identity. Even the crude estimate on the offspring variance gives $1+(4-\zeta)/(\zeta-1)<10$ for the normalized second moment.
* At span $u\le s\le1/10$, a faster single bit has two-endpoint success at most $p(1-ru)$. A slower bit's continuous success has probability at least $p(1-ru+5ru^2)$. These are the correct sides of the comparison with an arbitrary deterministic observation subset. Conditioning on the other independent paths, one Boolean input at one time is either unnecessary, required, or incapable of giving success. This gives the successive product-space replacements. Nested meshes detect every interval of failure in each finite chain and include the right endpoint. One may take this limit before the depth limit.
* Under a nonnegative increasing tilt and conduction, conditioning on success of one branch preserves the lower bound $p^2$ on success of the other branch by product association. Thus the probability that just one branch succeeds is at most $2p^2$ and the expected required-child count at most $4p^2$. Conditioning on the exterior of a child preserves an increasing tilt on its bits whenever that child is required. This gives the stated final-bit bound without assuming independence of the two tilted branches.
* Under a finite requirement event, the density associated with a loss jump has the past weight at the pre-jump state and future weight at the post-jump state. Monotonicity permits replacing the latter by its value at the pre-jump state for an upper bound. This gives at most $r$ after applying the tilted pivotal bound and multiplying by the conditional probability of conduction, at most one. Reversibility gives the gain bound. At a prescribed time the past and future factors excluding that time are again increasing and conditioning adds just the conducting indicator.
* In the two-child estimate the conditional law of one child given all other paths and the requirement event is its original law subject only to its required times. The other child's change event is measurable with respect to those paths. Applying the one-child bound twice is therefore valid even though the two children are conditionally dependent. With only one changing child, the gate must act as the identity throughout the window for two root changes to occur. That identity property is determined by the other paths. The chosen observation in the window is then a required child time. The induction closes since $3/2+5/\zeta<5$. At depth zero extra refreshes can only increase the number of holding intervals carrying requirements, so the Poisson comparison has the correct direction.
* The two successive inclusion-exclusion transforms first form the all-closed event of one series pair, then the all-open event of the whole diamond. The missed-event estimate is conditional on the entire successful grid. Summing over the $m$ intervals costs $5T^2/m$. Since $T\ge1$, $m\ge10T^2$ implies $T/\zeta^h\le1/10$, so the depth estimate applies simultaneously.

## Independent finite diagnostic

The supplied [check.py](check.py) reproduced [its saved output](check_output.txt). I separately tested the conditional number of changes using a marked 16-state generator at depth one. For the matrix $J$ of output-changing transitions, the upper-right block of the exponential with diagonal generators $G,G$ and upper-right generator $J$ gives the expected change count times the transition probability. Replacing both diagonal blocks by $G-J$ gives the contribution with exactly one change. The following floating-point diagnostic checks every subset of six irregularly spaced observation times over five windows. It returned **320 240 0.47213595 0.13350813**, giving the counts and the maximum ratios to window length and squared window length. These examples do not substitute for the general estimates.

```python
from math import sqrt
import numpy as np
from scipy.linalg import expm
p=(sqrt(5)-1)/2
r=1-p
zeta=4*r
ok=np.array([i&3==3 or i&12==12 for i in range(16)])
pi=np.array([p**i.bit_count()*r**(4-i.bit_count()) for i in range(16)])
G=np.zeros((16,16))
for i in range(16):
    for b in (1,2,4,8):
        G[i,i^b]=(r if i&b else p)/zeta
G-=np.diag(G.sum(axis=1))
J=G*(ok[:,None]!=ok[None,:])
times=[0,.08,.2,.39,.54,.84]
blocks=[]
for a,b in zip(times,times[1:]):
    def pair(Q):
        W=expm((b-a)*np.block([[Q,J],[np.zeros_like(Q),Q]]))
        return W[:16,:16],W[:16,16:]
    P,C=pair(G)
    Z,O=pair(G-J)
    blocks.append((P,C,P-Z-O))
count=twos=0
xmax=ymax=0
for H in range(64):
    mask=[ok.astype(float) if H>>i&1 else np.ones(16) for i in range(6)]
    for i,(P,C,T) in enumerate(blocks):
        left=pi*mask[0]
        right=mask[-1]
        for j in range(i):
            left=(left@blocks[j][0])*mask[j+1]
        for j in range(4,i,-1):
            right=mask[j]*(blocks[j][0]@right)
        u=times[i+1]-times[i]
        mass=left@P@right
        xmax=max(xmax,(left@C@right)/(mass*u))
        count+=1
        if (H>>i)&3:
            ymax=max(ymax,(left@T@right)/(mass*u*u))
            twos+=1
assert xmax<2*r and ymax<5
print(count,twos,round(xmax,8),round(ymax,8))
```
