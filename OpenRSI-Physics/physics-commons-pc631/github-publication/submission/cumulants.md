# Connected cumulants in the finite chain

Use the [main paper's conditional Gaussian covariance](proof.md). In this supplement $z=(p,s)$, $s=r$, $P=\Pi$, $a=(T_L+T_R)/2$, $d=(T_L-T_R)/2$ and $D_\omega=Q_L-Q_R$. Then $C_\omega=aP+dD_\omega$ and $\|D_\omega\|\le1$. Both bath temperatures and $K,\lambda,\gamma$ are positive. The half-contrast $d$ can have either sign or vanish, and $N\ge2$.

The cumulant generating function of the entire vector is
$$
 \log E e^{u^t z}=\tfrac a2 u^tPu+
 \log E_\omega \exp\big(\tfrac d2 u^tD_\omega u\big).
$$
All odd cumulants vanish. By expanding at zero, all joint connected $2m$-point functions of linear coordinates for $m\ge2$ are homogeneous of degree $m$ in $d$ and independent of $a$. In particular, the genuine fourth-cumulant part of the energy covariance obeys the contrast-squared law already at finite $N$ at any pair of sites. The equal and mixed terms in the covariance decomposition therefore come entirely from the unconditional two-point Wick contraction. The conditional Wick term and the unconditional Wick contraction are different quantities.

The stationary measure is non-Gaussian for every $N\ge2$ and every pair of unequal temperatures and positive $K,\lambda,\gamma$. Indeed, if it were Gaussian then every projection would have zero fourth cumulant, whereas the Gaussian-mixture formula gives $\kappa_4(u^t z)=3\operatorname{Var}_\omega(u^t C_\omega u)$. A finite polarization set then forces $C_\omega$ deterministic. This is also true in ordinary independent $(q,p)$ coordinates. A stationary point mass for the covariance evolution must be fixed both by the no-swap covariance flow and by each allowed swap. For the former take the event of no jumps over a prescribed time interval, of positive probability; for the latter use the stationary càdlàg covariance paths (a deterministic value at every rational time implies a constant path) and the occurrence of each positive-rate jump. Write $Z=E(qp^t)$ in this putative state. Adjacent-swap invariance forces all columns of $Z$ equal, while the stationary position covariance equation forces $Z+Z^t=0$. Its zero diagonal then forces $Z=0$. Swap invariance also makes all site momentum variances equal to some $\theta$. In the no-swap covariance flow the end variances then have derivatives $2\lambda(T_L-\theta)$ and $2\lambda(T_R-\theta)$, a contradiction. Thus some linear observation has a strictly positive fourth cumulant. This result does not address the thermodynamic limit of any fixed observation.

## Independent exact computation at two sites

The included standard-library Python script two_site_gramian.py solves the conditional covariance equations using exact rational elimination. It evolves the signed response in ordinary $(q_1,q_2,p_1,p_2)$ coordinates. Its ten symmetric entries have linear deterministic drift $AD+DA^t+2\operatorname{diag}(0,0,1,-1)$ and jump according to $D\mapsto SDS^t$. The ten first moments and 55 second moments of these conditional covariance entries obey closed linear equations. The code substitutes every rational output into its stationary linear system and checks the residuals exactly.

At $K=\lambda=\gamma=1$ the coefficients of $D$ in the $(q,q)$ block average to $\operatorname{diag}(2/7,-2/7)$, while the cross-site averaged $D$ in $(p_i,s_i)$ coordinates has entries $(0,1/7,-1/7,2/7)$ in row order. Thus
$$
 C^e_{12}=a^2/18-2ad/21+(709/17199)d^2 .
$$
The $d^2$ coefficient is the sum of $200/2457$ from conditional Gaussian contractions and $-691/17199$ from the conditional-mean covariance. Replacing the whole distribution by its mean covariance gives $3/49$ and misses the connected correction $-344/17199$. This explicitly realizes both an absolute-temperature contribution and a non-Gaussian correction.
