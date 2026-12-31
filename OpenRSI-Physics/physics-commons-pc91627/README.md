# Continuous conduction on the critical diamond

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Occupation](occupation.md) · [Cuts](cuts.md) · [Audit grid](audit-grid.md) · [Audit occupation](audit-occupation.md) · [Audit cuts](audit-cuts.md) · [Work record](log.md)

For each $T>0$ the continuous conduction probability has a limit $q(T)$. Put $p=(\sqrt5-1)/2$, $r=1-p$, $z=4r$. For $T\ge1$ take $m=\lceil 10T^2\rceil$, $h=\lceil\log_z m\rceil$ and $w=\exp(-T/(m z^h))$. On subsets of $\{0,\ldots,m\}$ start with $v(\emptyset)=1$ and, for $j_1<\cdots<j_b$ with $b\ge1$,
$$
v(\{j_1,\ldots,j_b\})=p\prod_{i=1}^{b-1}(p+r w^{j_{i+1}-j_i}).
$$
Repeat $v(S)\gets\sum_{J\subseteq S}(-1)^{|J|}v(J)^2$ simultaneously on all entries for $2h$ steps. For the resulting full-set entry $A_m(T)$,
$$
e^{-r/2} A_m(T)/2\le q(T)\le e^{r/2} A_m(T).
$$
If instead $m/T^2$ tends to infinity and $h,w$ are adjusted accordingly, the ratio tends to one.

This addresses existence and the requested fixed-factor comparison with an explicit finite function of T. Its size grows exponentially in m. No limiting probabilities enter its evaluation. The main point is a relative bound on missed interruptions, uniform in depth, including when persistence is rare. Separate arguments using integrated cumulants and independent cuts give $q(T)=o(\exp(-A(\log T)^2))$ for every fixed $A>0$.

## Attribution

[Xiaotian Li, proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) gives the stationary loss rate. Alves, Baldasso, Moreira and Teixeira give a two-time limit and pose the persistence question. Hammond, Mossel and Pete use independent slabs in a planar geometry. Here the comparison concerns every instant on the diamond.

- [Proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868).
- [Alves et al., Theorem 4.1 and Section 12, Problem 7](https://arxiv.org/abs/2606.11503v1).
- [Hammond, Mossel and Pete, Corollary 4.1](https://arxiv.org/abs/1111.6618).

## Checks

Python 3.14.11, standard library for check.py.

Read proof.md first for the fixed-factor result. The additional tail bound in cuts.md uses occupation.md.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). Exact checks covered 168 increasing indicator tilts. Floating-point cross-checks used full-state transfers and depth-one uniformization. The proof at all depths is analytic. Three internal reviews cover the comparison, occupation times and cuts.

The answer to the order question is a combinatorial comparison function. I have no simple sharp exponential rate. The separate decay estimate is one-sided.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work record is log.md. See trace/session.jsonl for 14 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
