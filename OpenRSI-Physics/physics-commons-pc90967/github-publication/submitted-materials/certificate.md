# Interval proof for the finite range

Use the notation of [the proof](proof.md). This document describes every enclosure used by the independent C++ program supplied here. No solver, tabulated root or floating-point library is required.

## Covering time

For each $32\le m\le511$ start at $x=0$ with $F_1=1$, all other tails zero and $e^t=1$. Advance 320 steps of $1/8$ in $x$, bisecting a failed step from its **left** enclosure, propagating the first child into the second. A failure at depth 16 stops certification. Ticks denote $2^{-20}$ in $x$. A depth-$d$ cell advances $t$ by $1/D$, $D=8\cdot2^d(m-1)$. The first eight steps propagate to $x=1$ and use the analytic early result. All other accepted steps certify a closed time interval. A failed trial does not advance the state.

## Endpoint enclosures

Real numbers are stored as lower and upper integer multiples of $1/Q$, $Q=2^{46}$. Positive products and divisions are rounded down for lower bounds and up for upper bounds. Put $L=\lfloor m^2/4\rfloor$. The matrix $T$ for one uniformized step replaces component $j>1$ by

$$
 \frac{d_{j-1} F_{j-1}+(L-d_{j-1})F_j}{L}
$$

and fixes component 1. It is stochastic and $F'=L(T-I)F$. Therefore the exact advance is the Poisson mixture of $T^k F$ at mean $L/D$. For each $k$, the code forms outward bounds by descending in $j$, so the previous index is still untouched. All tails remain in $[0,1]$.

Set $K=128$, $a_k=(L/D)^k/k!$. Each weight retained is the floor in units $1/Q$ of

$$
 \frac{a_k}{\sum_{i=0}^K a_i+a_K}.
$$

The discarded series after $K$ is at most $a_K$ by the geometric bound $L/D<17$. Thus these weights are lower bounds. Every weight from the first zero with $k>32$ onward vanishes by monotonicity. The deficit of the retained weights from one is added to each upper bound. Products of weights with component bounds are accumulated before rounding. All series terms are computed by multiplying by the common denominator $K!D^K$, with arbitrary-precision integers. The same rule with numerator rate 1 gives an interval for $\exp(1/D)$ using the partial sum and that sum plus its last term, rounded outwards.

For the integral in the top coefficient, telescope $F'_{j+1}/d_j=P_j$ to obtain

$$
 B(t)=t-\sum_{j<m} F_{j+1}(t)/d_j.
$$

Clamp its lower bound to zero. All $F_j$, $B$, $e^t$ are increasing or constant. Their endpoint enclosures therefore enclose the entire cell. No monotonicity of $p_*$ is assumed here.

## Isolating all possible roots in a cell

At a dyadic $p$, bound $J/p=Eq(S/p)-p(U/p)$ by (1) with outward-rounded powers starting at $1$. Products with a minus sign use the opposite endpoint. The first binary search raises its lower endpoint only if the lower bound is strictly positive. The second lowers its upper endpoint only if the upper bound is strictly negative. Seventeen rounds per search are a convenience. The tests use the fixed-time sign theorem in section 2, so even an inconclusive test can only reduce the efficiency of the search. A cell is rejected if either strict bracket is absent.

Let $[a,b]$ be the resulting probability bracket. To bound $J_t/p$ from below take $q\ge1-b$, a lower bound for $e^t$ and lower bounds for $S/p,S'/p$ at $a$ using

$$
 P_j\ge\max(0,F_j^{\rm lo}-F_{j+1}^{\rm hi}).
$$

For $U'/p$ take upper bounds $v_j$ for $j^2 b^{j-1}$ and put $v_0=0$. Then

$$
 U'/p\le\sum_j v_j P_j=\sum_j(v_j-v_{j-1})F_j.
$$

Use the upper tail endpoint for nonnegative differences and the lower endpoint for negative ones. This is the signed sum W. The comparison is strictly
$(1-b)[e^t S/p+(e^t-1) S'/p]>b\,(U'/p)$
with the specified directed enclosures on the two sides. Here $b$ is the upper probability bound, unrelated to the matrix entry.

## Integer safety

The step table uses Boost integers. The largest tick is $40\cdot2^{20}$ and $D\le 8\cdot 2^{16}\cdot510$. Other inputs to signed 64-bit arithmetic include $L<2^{16}$, $Q$, individual bounds on powers and probabilities, and single terms $jQ<2^{55}$. The endpoint guard on division by $Q$ enforces $e^t<8$ in represented units before narrowing. The accumulated integral subtraction has absolute magnitude below $4Q$ since $t\le40/31$ and $\sum_{j<m}1/d_j<1$ in this range.

For clarity, the following are conservative bounds before division. The Poisson accumulation is at most $Q^2$. The sums for $S/p$ and $U/p$ in integer units are below $2^{20}Q$ and $2^{21}Q$ respectively, even allowing the top term $m^2 B$ and all outward roundings. For $V$ representing the lower bound for $S'/p$, the lower probabilities sum to at most one, so $V\le m^3 Q$. Since $0\le v_j\le m^2$, each signed summand has magnitude at most $m^2 Q^2$ in code. The signed sum W in units of $Q^{-2}$ and its partial sums are bounded in absolute value by $m^3 Q^2$. The final left product is below $(8\cdot2^{20}+7\cdot 2^{27})Q^2<2^{122}$. Including multiplication by a represented exponential below $8Q$, products and final comparisons fit below $2^{124}$, inside signed 128-bit range. The limited-size products in the step denominator use 64-bit arithmetic. The code requires a compiler with signed 128-bit support.

## Reproduction

Run the commands in README.md. OpenMP changes only scheduling over independent sizes. The program returns failure on an unresolved interval or thrown exception. Compare the successful stdout with verification.txt. This is a computer-assisted argument with a directly inspectable verifier, not a proof checked by a formal proof assistant.
