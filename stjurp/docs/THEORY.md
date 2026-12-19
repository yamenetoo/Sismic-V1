# Mathematical implementation of ST-JURP

Partition a spatial polygon into disjoint projected cells A_j, using a deterministic tie convention at shared boundaries. Mark observations are (t_i, X_i), with X > u. Conditional on a cell's parameter vector, marks have continuous GPD distribution F_j and the event process is Poisson with rate lambda_j (eligible events/year).

## Record kernel

Set r_0=u at the observation origin. Select strict upper records R_k; between them, K_k counts the events up to and including the successful record, and W_k is elapsed years (first gap from observation origin). Write S(r)=1-F(r). Conditional on current r:

- K ~ Geometric(S(r)), E(K)=1/S(r).
- R_next has density f(x)/S(r), x>r.
- W ~ Exp(lambda*S(r)), by thinning; E(W|r)=1/(lambda*S(r)).
- Independent mark and waiting time conditional on fixed r and parameters.
- Joint density lambda*f(x)*exp(-lambda*S(r)*w), x>r and w>=0.
- P(R_next>m, W<=h | r) = S(max(m,r))/S(r) * [1-exp(-lambda*S(r)*h)].
- P(any eligible event>X within h) = 1-exp(-lambda*S(X)*h), X>=u. This is a different estimand.

For GPD S(x)=[1+xi*(x-u)/sigma]^(-1/xi) when xi != 0, and exp(-(x-u)/sigma) for xi=0; support x>=u and 1+xi*(x-u)/sigma>0. The next-record excess R_next-r has GPD scale sigma+xi*(r-u), shape xi. Its conditional mean exists for xi<1. The conditional quantiles are computed by this threshold-stability identity. The unconditional mean wait across random records need not be finite; only conditional expectations are exported.

## Censored likelihood

For records r_1,...,r_k, corresponding gaps w_1,...,w_k and right-censor duration c,
log L_record = k log(lambda)+sum(log f(r_i)) - lambda*(sum(S(r_(i-1))*w_i)+S(r_k)*c).
For empty cells k=0 and r_k=u, this equals -lambda*T.
The profile MLE of lambda given marks parameters is k divided by the weighted exposure. The full catalogue likelihood, separately, is n log(lambda)-lambda*T+sum log f(X_i). The two likelihoods are alternatives.

## Spatial pooling and estimator

Let eta_j=log(lambda_j/area_j) and z_j=log(sigma_j). Minimize negative selected log likelihood plus penalties:
rate_smooth/2 * sum_edges (eta_i-eta_j)^2 + scale_smooth/2 * sum_edges(z_i-z_j)^2 + ridge/2 * sum_j[(eta_j-eta0)^2+(z_j-z0)^2].
Edges are rook (or queen) on grid index; ridge anchors disconnected/empty cells. The area offset is positive and in km². Anchors are empirical, from marks and weighted exposure used by the selected likelihood. Optimization uses L-BFGS-B and analytic gradients; negative shape enforces local support constraints. This is penalized point estimation, not full Bayesian posterior inference. Fixed hyperparameters are user-configurable; a common shape can be estimated from pooled full data only (shape=None).

## Piecewise deterministic time model

For user-supplied piecewise event rates and fixed mark distribution, integrated intensity A(h)=integral_0^h lambda(t) dt. Then P(W<=h|r)=1-exp(-S(r)*A(h)). Conditional next-mark distribution is unchanged. No Hawkes/ETAS or varying mark distribution fitting is implemented.

## Diagnostics and evaluation

For complete transitions Z=-log S(R_next)+log S(r), Q=lambda S(r) W; each is standard exponential under the model. Fixed-horizon truncation, fitted parameters and dependence complicate naive KS p-values, so report descriptive distances only. Chronological training/testing predicts from the cutoff; test observations do not tune model parameters. Right-censored future intervals contribute log survival. Magnitude bins, coverage, spatial scale and adequacy of the catalogue require scientific validation beyond this implementation.

The Poisson-paced record kernel is established theory (Bunge & Nagaraja 1992, DOI 10.2307/3214895); GPD upper-record inference is also established (Zhao et al. 2020, DOI 10.1080/03610918.2020.1855450). The spatial regularization and application are proposed research extensions, not verified claims of novelty.
