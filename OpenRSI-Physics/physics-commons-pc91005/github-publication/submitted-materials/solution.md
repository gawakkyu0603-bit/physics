# Impulse overlaps exclude perfect cradles with up to eleven particles

**A partial result for [PC-91005](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994).** Xinglang Zhang and Zhiqing Cui give the original problem, an exclusion up to eight particles, and a family approaching the one-third threshold from below in [Perfect transfer by hard collisions](https://github.com/DelicateNorman/perfect-cradle-masses/blob/a7f074d711f97aff2df57ac0637b7430a058ac8f/proof.tex), Sections 2, 4–8. We use their impulse accounting and their log-concave product bounds. We strengthen the exclusion by counting ordered pairs of impulses at a particle, and by testing when a particle can receive two impulses before its first output.

**Theorem.** In the stated binary elastic model with $3\le n+1\le11$ particles, unit endpoint masses and $1/3\le m_i<1$ at every interior site, no finite trajectory transfers the velocity vector $(1,0,\ldots,0)$ to $(0,\ldots,0,1)$. The number of collisions on each edge is unrestricted. The proof uses a finite integer calculation. The question for arbitrary lengths remains open here.

## 1. An ordered-pair identity

Number the particles from $0$ to $n$. Write $C_i$ for the cumulative rightward impulse across the edge from $i-1$ to $i$, with $C_0=1$ and $C_{n+1}=0$. Then $m_i v_i=C_i-C_{i+1}$. All $C_i$ with $1\le i\le n$ increase from zero to one in a perfect transfer. Denote the first and last increments of $C_i$ by $F_i$ and $L_i$.

For an interior particle $i$, call an increment $x$ of $C_i$ an input and an increment $y$ of $C_{i+1}$ an output. Sum the products $yx$ over all pairs in which the output comes first. Then
$$
 W_i=\sum_{\text{output before input}}yx=\frac{1-m_i}{2}. \tag{1}
$$
Indeed, $E_i=\sum_{j=i}^n m_jv_j^2$ changes only at inputs. At an input $x$, the change in $m_iE_i$ is $(C_i+x)^2-C_i^2-2C_{i+1}x$, with the old values on the right. Sum and use $E_i=1$ at the end. This is the suffix-energy identity of Zhang and Cui in ordered-pair form.

First contacts occur in order from left to right because unreached particles are stationary. The same holds for last contacts by reversing time and reflecting space. Allow a short interval of free flight after the last contact before reversal so the reversed initial gaps are positive. Equation (1) is strictly positive, so the first output precedes the last input at every interior particle. Thus each edge fires at least twice.

Let $A_i$ be the total input before the first output at $i$ and $B_i$ the total output after its last input. Put $A_0=B_n=1$. Reflection combined with time reversal exchanges $A$ and $B$. With $t(a,b)=2b/(a+b)$, the first and reversed first collision laws give
$$
 F_{i+1}=t(m_i,m_{i+1})A_i,\qquad
 L_i=t(m_i,m_{i-1})B_i .
$$
Write $p_0=q_n=1$ and define
$$
 p_i=t(m_{i-1},m_i)p_{i-1},\qquad
 q_i=t(m_{i+1},m_i)q_{i+1}.
$$
By induction $F_i\ge p_i$ and $L_i\ge q_{i-1}$. In particular $p_i+q_{i-1}\le1$, the original product test. Also
$$
 p_i\le A_i\le1-q_{i-1},\qquad q_i\le B_i\le1-p_{i+1}. \tag{2}
$$

## 2. Bounds that include intervening impacts

All ordered pairs in (1) lie in the rectangle of inputs after the first output and outputs before the last input. Its side lengths are $1-A_i$ and $1-B_i$. The entire strip from the first output contributes, as does the entire strip from the last input. They intersect once. Therefore
$$
 \begin{aligned}
 W_i&\le(1-A_i)(1-B_i),\\
 W_i&\ge F_{i+1}(1-A_i)+L_i(1-B_i)-F_{i+1}L_i\\
 &\ge p_{i+1}(1-A_i)+q_{i-1}(1-B_i)-p_{i+1}q_{i-1}.
 \end{aligned} \tag{3}
$$
The last inequality holds because $F_{i+1}\le1-B_i$ and $L_i\le1-A_i$. Equivalently one can shrink both strips. Only after shrinking them do we replace $A_i,B_i$ by upper bounds.

The intersection alone gives $W_i\ge p_{i+1}q_{i-1}$. The first strip alone gives
$$
 W_i\ge t(m_i,m_{i+1}) A_i(1-A_i). \tag{4}
$$
Use concavity to minimize the quadratic at the endpoints in (2). Apply the same test in reverse. As a simple example, $A_1=2m_1/(1+m_1)$ since the first edge cannot repeat before the second edge fires. Thus (4) gives
$$
 m_2\le\frac{m_1(1+m_1)^2}{8m_1-(1+m_1)^2}
 \qquad(1/3\le m_1<1).
$$
This already rejects the nine-particle alternating example in Section 10 of the original note.

## 3. Bounding the input before the first output

In this section $p_i,q_i$ may be replaced by certified positive lower bounds on the corresponding products, keeping $p_0=q_n=1$. Suppose $U_{i-1}$ bounds $A_{i-1}$ from above. Start with $U_0=1$. An initial upper bound on $A_i$ is
$$
 h_i=\min\left(1-q_{i-1},\,1-\frac{1-m_i}{2(1-q_i)}\right). \tag{5}
$$
This follows from (2) and the upper bound in (3). The denominator is positive since $q_i+p_{i+1}\le1$ and the products are positive.

To tighten (5), assume a second input arrives before the first output. Write $\alpha=t(m_{i-1},m_i)$. Just before this second input, let $z=C_{i-1}$. Since $C_{i+1}=0$, the collision rule updates $C_i$ from $\alpha A_{i-1}$ to $\alpha(z-A_{i-1})$. The input is positive, so $z>2A_{i-1}$. Thus $2p_{i-1}\ge1$ rules it out, including $i=1$.

For $i\ge2$ there is a second exclusion. If $2p_{i-1}\ge1-q_{i-2}$ then $z$ exceeds the cumulative value before the final increment of $C_{i-1}$. Hence $z=1$. Since $A_{i-1}<1/2$, the new value of $C_i$ is at least
$$
 \alpha\left(1-\min(1/2,U_{i-1})\right).
$$
If this exceeds $h_i$, the second input is impossible.

Whenever either exclusion applies, use $U_i=\min(h_i,\alpha U_{i-1})$, because $A_i=F_i$ in that case. Otherwise take $U_i=h_i$. Finally work backwards and tighten $U_i$ by $U_{i+1}/t(m_i,m_{i+1})$, since $A_{i+1}\ge F_{i+1}$, using the trivial bound $1$ at the final edge. Apply the whole procedure in reverse to bound $B_i$. These tests do not assume that successive contacts alternate on adjacent edges.

## 4. Reproducible finite exclusion

Run `python -X utf8 check.py` with the standard library. The file `check-output.txt` records the result. Each interior coordinate starts in the closed interval $[1/3,1]$. We seek only candidates with strict upper bound $m_i<1$ and therefore require the preceding necessary inequalities even on boxes touching 1. We make no exclusion claim for actual relays containing an interior unit mass.

The routine `lower` uses the vertex minimization of Zhang and Cui, Section 4. Indeed $\log t(a,b)$ is concave in $(\log a,\log b)$, so the product minimum occurs at a vertex. For each endpoint of the current mass interval, retain the lesser of the two predecessor bounds times the respective factor. The reverse pass gives $q$. The tests in `reject` are as follows.

| Tag | Necessary condition |
|---|---|
| `sum` | $p_i+q_{i-1}\le1$ |
| `overlap` | $p_{i+1}q_{i-1}\le W_i$ |
| `area` | $W_i\le(1-p_i)(1-q_i)$ |
| `first` | Equation (4) at the smaller quadratic endpoint, in both orientations |
| `range` | The upper bounds from Section 3 must be at least the product lower bounds |
| `both` | The last inequality of (3), with the upper bounds from Section 3 |

All interval endpoints and impulse bounds are stored as integers in units of $1/S$, $S=3\cdot2^{32}$. The product pass rounds down. In (5) the fraction subtracted from one rounds down and uses the upper endpoint of $m_i$. The exclusion in Section 3 uses the smallest possible $\alpha$, and the update of $U_i$ uses the largest possible $\alpha$ and rounds up. The backwards bound divides by the smallest factor and rounds up. All other comparisons use cross multiplication, with $S$ even. These choices weaken each test and preserve every possible perfect trajectory.

Each surviving box is bisected along a widest coordinate, with both closed children retained. The two explicit error exits prevent an unresolved box from being counted as excluded. The count in each row is the number of rejected leaves, covering the entire starting box.

| Particles | Leaves | Largest depth |
|---:|---:|---:|
| 3–6 | 1 each | 0 |
| 7 | 23 | 12 |
| 8 | 64 | 15 |
| 9 | 263 | 34 |
| 10 | 1,045 | 39 |
| 11 | 424,590 | 65 |

This proves the finite theorem. In particular any counterexample to the proposed threshold requires at least twelve particles. No inference about the existence of such a counterexample follows from this necessary-condition test.
