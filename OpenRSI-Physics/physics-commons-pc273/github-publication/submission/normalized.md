# The normalized Kraus family

Suppose that an $e$-dimensional error space has a basis $A_1,\ldots,A_e$ satisfying $\sum_a A_a^*A_a=I_n$. The product span already contains $I_n$ and has complex dimension at most $e^2$. The rank-two compression theorem therefore gives a two-dimensional correcting code whenever $n\ge e^2+1$. This ancillary threshold is sharp for the class with a normalized basis. [Rank-two theorem](proof.md)

For $e<n\le e^2$, use the following $e^2$ vectors of $\mathbb C^e$, each rescaled to unit norm:

$$
f_i,\qquad (f_i+f_j)/\sqrt{2},\qquad (f_i+\mathrm i f_j)/\sqrt{2}\quad(i<j).
$$

List the standard unit vectors first. The outer products of all $e^2$ vectors are real-linearly independent in the Hermitian matrices. To see this, the off-diagonal real and imaginary entries isolate the coefficient of each pair vector, leaving only the standard diagonal matrix units. Select the first $n$ vectors $v_s$. Make $A_a$ diagonal with $s$-th entry $(v_s)_a$. The standard unit labels ensure independence of the errors. Unit length gives $\sum_a A_a^*A_a=I_n$. Real-linear independence of the selected Hermitian outer products makes the evaluation map $H\mapsto(v_s^*H v_s)_s$ surjective onto $\mathbb R^n$. Its values are real linear combinations of the Hermitian parts of $A_a^*A_b$. Thus their complex span contains all $n$ one-dimensional site projections. These exclude a two-dimensional code.

For $n\le e\le n^2$, start with $e$ distinct matrix units $T_a$, including every diagonal unit. Then $S=\sum_aT_a^*T_a$ is diagonal with strictly positive entries. Put $A_a=T_aS^{-1/2}$. The $A_a$ are independent and normalized, and the products of the rescaled diagonal units with themselves supply positive multiples of every site projection. This covers all remaining admissible values below the threshold. For $e=1$ the single normalized square Kraus operator is unitary and the entire input space corrects. The lower and upper conclusions meet at $n=2$ for a single error.

The upper construction normalizes the nonzero labels of the earlier unrestricted diagonal example and drops its common zero label to enforce trace preservation. [Zhang’s balanced block models, §3](https://yuxuanzhang1995.github.io/assets/pdf/agentic/tough-error-models-v2.pdf)
