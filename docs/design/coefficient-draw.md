# The coefficients given their scales, and back: the statement and its proof

Under a shrinkage prior the parametric sampler moves slowly between the places where a
coefficient's scale is small and those where it is large: one step size has to suit both.
Given the scales the coefficients are jointly normal, however unlike their sds, and given the
coefficients each scale is one number. `CoefficientDraw` (src/coefficient_draw.hpp) draws both
once a sampling iteration, between WALNUTS transitions, with the residual sd, under `hs`,
`hs_plus` and `lasso`. The statement and the proof hold for `normal` and `laplace` too, whose
rows are kept below; section 8 says why these two do not take it.

Each conditional is standard or elementary. Taking them in turn with a frozen WALNUTS
transition, inside a sweep with a BART forest, is ours, so the proof below is owed and is all
that supports it. It was written from the package's model before any code of the draw was
read, and refereed; the line on the residual sd was written again, and refereed again, when
that sd began to take every positive value.

**Statement.** Let pi be the joint posterior of the parametric numbers as stored, the forest,
its `k` and, under probit, the latent response. One call of the draw keeps pi, wherever it
stands before the last WALNUTS transition of a sweep, provided that transition starts at the
drawn position with that position's log density and gradient, and that what dbarts is given
(the parametric mean, the residual sd) is read from the final position.

## 1. The model in its stored coordinates

Rows i = 1..N, K coefficients, group terms g with p_g columns and l_g levels, q = sum_g p_g l_g
group effects. Within a parametric step the forest's fit is held. Write o_i for the offset
(the forest's fit plus the user's offset, or the user's alone where it replaces the forest),
y_i for the response the step reads (the data, or a probit fit's latents), w_i for the weights
(1 without them), and

    eta = o + X beta + Z b,   n_in = number of rows with w_i > 0,   S = sum_i w_i (y_i - eta_i)^2.

The unconstrained numbers are independent under the prior; each line gives one.

| stored | is | prior density in the stored number (constants dropped) |
|---|---|---|
| u_k | z_k = d_k u_k - h_k, d_k > 0 and h_k constants | exp(-z_k^2/2); under laplace and lasso exp(-abs(z_k)) |
| log g1, log g2 (hs, hs_plus) | the common scale's two parts | half-normal(0,1): g1 exp(-g1^2/2); inverse-gamma(nu/2, nu/2): g2^(-nu/2) exp(-nu/(2 g2)), nu = global_df |
| log l1_k, log l2_k; hs_plus also log l3_k, log l4_k | each local scale's parts | as g1 and g2, at nu = df_k, and df2_k for the second pair |
| log a_c (`caux`) | the slab's part | as g2 at nu = slab_df |
| log v (`one_over_lambda`, lasso) | common scale | v^(df/2) exp(-v/2) |
| z_b (q) | standardized group effects | exp(-z_b'z_b/2) |
| z_T, rho, zeta, log tau_g | the shape and the unitless scale of each term's covariance | N(0,1), Beta, Gamma, Gamma, each with its log or logit Jacobian |
| u (continuous response) | sigma = c e^(kappa u) / kappa, every real u, kappa = 1/(1 + max(m/c, 0)) | e^(kappa u) pi_a((sigma - m)/c) |

pi_a is the prior of the residual sd in scales from its location, m its location and c its
scale: 1 under a flat prior (then c = 1, m = 0), exp(-a^2/2) under a normal,
(1 + a^2/nu)^(-(nu+1)/2) under a student_t, exp(-a) under an exponential (m = 0). In the source
c, m/c and kappa are `aux_prior_scale_`, `aux_prior_shift_` and `aux_rate_`. log sigma is linear in
u, of slope kappa, so sigma's prior is the density pi_a((sigma - m)/c) on all of sigma > 0.

What the stored numbers make:

    beta_k = m_k + s_k z_k
    normal, laplace   s_k = scale_k                                        (a constant)
    lasso             s_k = v scale_k
    hs, hs_plus       s_k = scale_k t L_k sqrt(C / (C + t^2 L_k^2)),  m_k = 0,
                      t = sigma g0 G,   G = g1 sqrt(g2),   g0 = global_scale,
                      L_k = l1_k sqrt(l2_k)  [hs_plus: times l3_k sqrt(l4_k)],   C = slab_scale^2 a_c;
                      an infinite slab_scale gives s_k = scale_k t L_k
    b_(g,level)  = A_g T_g z_(b; g,level),   T_g = sigma tau_g re_scale_g R_g(rho, zeta, z_T).

A_g is a constant map (group-slope-units.md). T_g is a multiple of sigma for every shape of
term, so all group effects scale with sigma. For a binary response sigma is 1 and is not a
coordinate.

The likelihood is sigma^(-n_in) exp(-S/(2 sigma^2)) for a continuous response, exp(-S/2) for
probit given the latents, and prod_i exp(w_i [y_i eta_i - log(1 + e^eta_i)]) for logit. The
joint density pi_N in the stored numbers is the likelihood times the table's column.

## 2. The chart the draws use

Hold everything but (z, z_b) and replace z by beta and z_b by b. The Jacobian of
(z, z_b) -> (beta, b) is prod_k s_k times prod_g det(A_g T_g)^(l_g), and the second is a
constant times sigma^q prod_g tau_g^(p_g l_g) times a function of rho, zeta and z_T. The density
in the new coordinates is therefore

    pi_C = likelihood(beta, b, sigma)
           x prod_k (1/s_k) f((beta_k - m_k)/s_k)      f(z) = exp(-z^2/2), or exp(-abs z) for laplace and lasso
           x sigma^(-q) prod_g tau_g^(-p_g l_g) (...) exp(-z_b'z_b/2),   z_b = (A T(sigma, ...))^-1 b
           x the priors of the scales, sigma, tau, rho, zeta and z_T as in the table.

The factors 1/s_k and sigma^(-q) are the whole difference from pi_N, and leaving out either is
the error to look for.

## 3. The conditionals

### (a) All coefficients

Given the scales, sigma, b and o, with f normal, S = diag(s_k/sigma), W = diag(w) and
r = y - o - Z b - X m, in the standardized values:

    z | rest ~ N(Q^-1 S X'W r / sigma, Q^-1),   Q = I + S X'WX S.

laplace and lasso: exp(-abs(z)) is the mixture over V ~ Exp(rate 1/2) of N(0, V) (Park and
Casella 2008, equation 4). So first draw, independently for each k,

    p(V | z) proportional to V^(-1/2) exp(-z^2/(2V) - V/2):   1/V ~ inverse-Gaussian(mean 1/abs(z), shape 1),
    and V ~ chi-square(1) at z = 0,

then draw (a) with s_k^2 V_k for s_k^2, and drop V.

To draw V, put c = abs(z) and y = (V - c)^2/V, so that the density is, up to a constant,
V^(-1/2) e^(-y/2). Two values of V give one y, V1 = c + (y + sqrt(y^2 + 4 c y))/2 >= c and
V2 = c^2/V1. As abs(dy/dV) = abs(V^2 - c^2)/V^2 and abs(V - c) = sqrt(y V), each adds
V/(V + c) y^(-1/2) e^(-y/2) to y's density, and V1/(V1 + c) + V2/(V2 + c) = 1. So y is the square of a
standard normal, and given y, V is V1 with probability V1/(V1 + c) and V2 else. At c = 0 this is
V = y.

With more coefficients than rows the same distribution is drawn by a matrix of N x N
(Bhattacharya, Chakraborty and Mallick 2016, Algorithm 1).

### (b) The scales

No likelihood enters: given beta, b and sigma it holds no scale. With x the log of the scale
moved and the others held, the part common to all is

    E = sum_k [ -log s_k - (beta_k - m_k)^2 / (2 s_k^2) ].

**Two parts to one half-t.** G = g1 sqrt(g2) with g1 half-normal(0,1) and g2
inverse-gamma(nu/2, nu/2) is half-t with nu degrees of freedom and scale 1. s_k reads the parts
only through G, so the pair can be drawn as a block, G with g2 summed out, then g2 given G alone:

    G:      log density in x = log G:   x - (nu+1)/2 log(1 + e^(2x)/nu) + E(x)
    g2 | G: inverse-gamma((nu+1)/2, (nu + G^2)/2),     then g1 = G / sqrt(g2).

The same holds for each local pair at its own nu, with only coefficient k's term in E: given t
and C the L_k are independent. Under hs_plus L_k is a product of two half-t's, each drawn given
the other.

**Slab.** x = log a_c: -(nu/2)(x + e^-x) + E(x), nu = slab_df, through C = slab_scale^2 e^x. At an
infinite slab_scale E does not depend on it, and it is left to WALNUTS.

**lasso.** x = log v, with the V_k summed out:

    (df/2) x - e^x/2 - K x - e^(-x) sum_k abs(beta_k - m_k)/scale_k.

**normal, laplace.** No scale is drawn.

### (c) sigma, for a continuous response

Given beta, b, tau, rho, zeta, z_T, G, L_k and C, which is in units of the response and held,
with x = log sigma and sigma_0, z_b0 the values before the draw,

    log pi(x) = x + log pi_a((e^x - m)/c)
                - (n_in + q) x - [S + sigma_0^2 z_b0'z_b0] e^(-2x)/2
                + [hs, hs_plus only]  sum_k [ -log s_k(e^x) - beta_k^2/(2 s_k(e^x)^2) ].

*Proof.* The factors of pi_C that hold sigma are the likelihood; the chart's sigma^(-q);
exp(-z_b'z_b/2) at z_b = z_b0 sigma_0/sigma; the coefficients' part, under hs and hs_plus alone;
and u's stored density. x = kappa u + log(c/kappa) has a constant slope in u, so the density in
x is the one in u up to a constant, and e^(kappa u) is a constant times e^x. []

It is a density: as x falls the bracket sends it to 0 where S or z_b0 is not 0, which has
probability 1, and as x rises pi_a and the power bound it (under a flat prior that takes
n_in + q > 1). With m > 0 it need not be log-concave, and a narrow prior far from the data can
give it two modes. The slice draw stays exact and may then change modes seldom.

### Reset

z_k = (beta_k - m_k)/s_k at the final scales and sigma, u_k = (z_k + h_k)/d_k, u = (x - log(c/kappa))/kappa and
z_b = z_b0 sigma_0/sigma, exact since T is a multiple of sigma. tau, rho, zeta and z_T do not move.

## 4. Case by case

| case | (a) | (b) | (c) |
|---|---|---|---|
| weights | W in X'WX and X'Wr | unchanged | S weighted; the power is n_in, not N and not sum(w) |
| rows of weight 0 | contribute nothing | - | not counted |
| `QR = TRUE` | X is the rotated design, on whose coefficients the prior is | same | same |
| prior location (laplace, lasso) | r less X m | beta - m in E | s_k does not read sigma |
| hs, hs_plus | m = 0 | as above | the E term is needed |
| the scale from the data | fixed before sampling; the draw reads the numbers alone | same | same |
| probit | y the latents, sigma = 1 | sigma = 1 | does not run |
| logit | does not run: not normal in beta | runs unchanged | does not run |
| a user's offset that replaces a part | o as the target holds it | same | same |
| no group terms | r = y - o - X m | same | q = 0 |
| student_t, product_normal | beta is not linear in one normal z: does not run | does not run | does not run |
| flat prior, no coefficients | does not run | does not run | does not run |

Under a flat prior, student_t, product_normal and with no coefficients (c) would be as exact.
It is left out there because nothing was slow that it would mend.

## 5. The sweep keeps the posterior

**Lemma 1, the chart.** For fixed other coordinates the map phi: (z, z_b) -> (beta, b) is one to
one and smooth, since every s_k and sigma are positive. pi_C is pi_N's image under phi. If a
kernel K_C keeps pi_C, then "phi, K_C, phi^-1" keeps pi_N. The reset is phi^-1 and no further
move.

**Lemma 2, blocks.** A draw from a full conditional keeps the joint, and so does any kernel that
keeps that conditional, the held values being fixed. Neal's (2003) slice sampler with stepping
out and shrinkage is such a kernel in one dimension, whatever the density's shape, provided its
width does not depend on the value being moved. It may depend on counts and on held values.

**Lemma 3, the split.** Let g be the inverse-gamma parts of the half-t's and theta' the rest, the
half-t's themselves included. A kernel that keeps the margin of theta', with g summed out,
followed by g ~ p(g | theta'), keeps the joint: if (theta', g) has the joint before, theta' has
its margin, keeps it, and the new pair has the joint. Nothing that reads a part alone may run
between the two (van Dyk and Park 2008). (a), (b) and (c) read the half-t's alone, so the split
is drawn once, at the end of a call, after every cycle.

**Lemma 4, drawn and dropped.** If V ~ p(V | theta), then a kernel keeps p(theta, V), then V is
dropped, the margin of theta is kept. This covers V under laplace and lasso.

**Lemma 5, skipping.** A step may be skipped on a condition that reads only what the step holds:
the two outcomes are then both kernels that keep the same conditional. It may not be skipped
because of the value it drew or the value it is about to move.

(a), (b) and (c), each composed with phi and phi^-1, keep pi(theta | forest, latents, y), hence
pi. WALNUTS keeps the same conditional at a fixed tuning and any bound on a step's change in
energy (Bou-Rabee, Carpenter, Kleppe and Liu 2025, Theorem 3). The ridge and level moves keep
pi, as does the forest's sweep. A fixed order of kernels that keep pi keeps pi, any number of
times each, so three cycles a call, or another number set in advance, is exact. A number of
cycles chosen from the state would not be.

**Where the draw may stand.** Anywhere before the last WALNUTS transition of a sweep. dbarts is
given the mean and sigma of the row that transition writes. A draw after it would leave the
forest drawn given the old position while the parameters had moved on, and the pair would not
be pi. The draw reads the position and never the stored row, since the level and ridge moves
change the first and not the second.

**WALNUTS's state.** The frozen sampler holds its position privately, with the log density and
gradient cached there, so a move of the position is a rebuild of it (`Impl::rebuild`), one for
all of a sweep's moves. The momentum is drawn afresh at every transition; the step size, the
mass and the bound are constants; the generator goes on where it was.

**dbarts's state.** Its working response is rebuilt from the offset it is given. The leaves'
prior scale does not read sigma, so sigma's conditional has no term from the forest. The level
move raises o by what it lowers the group intercepts by and runs first, so (a) to (c) read the o
it leaves.

**Sampling only.** Every kernel is then the same at every sweep. Warmup's draws are discarded and
its kernel changes as it adapts, so nothing requires the draw there. The change from one phase
to the other comes at a fixed sweep, not when the state looks right.

**What is not proved.** That the composed chain reaches everywhere from everywhere. As for the
ridge and level moves this is assumed, and checked by comparing runs with the draw on and off.

## 6. Numerics

- The draw holds z_k and log s_k. In (b) and (c) (beta_k - m_k)^2/s_k(x)^2 is
  z_k^2 exp(2 (log s_k(x_0) - log s_k(x))), finite where s_k underflows, and the reset divides by
  no s_k. At a beta_k of exactly 0 the scales' conditional has no finite integral, so a beta_k that
  rounds to 0 is not only 0/0: z_k has to be kept.
- S is the sum of the squared residuals, N K a cycle. As a difference of quadratic forms it loses
  every digit once sigma is about 1e-8 of the fit's sd, and can be negative.
- X'WX is formed once and again only when the weights change (`ParametricModel::crossProduct`).
- Q's smallest eigenvalue is at least 1, so the draw is proper with a singular X'WX. In floating
  point a direction the data say nothing on is lost once s_k^2 (X'WX)_kk/sigma^2 is near 1e16; a
  finite slab keeps far from that, `slab_scale = Inf` or a very wide scale can reach it. Every
  pivot is at least 1, so one that is not large beside epsilon times its diagonal entry is noise,
  and (a) is then skipped (Lemma 5: whether it is depends on what (a) holds).
- A value at which a term overflows counts as density 0 in a slice.
- After the draw the density at the position is evaluated by the rebuild. Where it is not finite,
  which takes a value past the largest double, the position goes back to the one before the
  draw. That is not exact, and is the alternative to stopping the fit.

**Cost.** K^3/3 a cycle, or N^2 K/2 + N^3/3 with more coefficients than rows, and N K for the
residuals. A leapfrog step costs a few N K, so with K far below N the draw is a small part of a
sweep.

## 7. What holds it

- test-55-coefficient-draw.R. The next transition is that of a sampler built at the drawn
  position, to the bit. Parameters drawn from their priors, with data given them, still have
  their priors after a draw and a transition, over the priors, links, weights with zeros,
  locations of sigma's prior, designs with more coefficients than rows and with equal columns.
  New weights are the ones used. Factors that fail and sds that overflow.
- `benchmarks/R/compare-rstanarm-shrinkage.R`: the posterior against rstanarm's, for each prior.

## 8. Why `normal` and `laplace` go without

Their scales are constants, so what the draw adds is (a) and (c) alone. Eleven designs of grouped
data, 24 data sets each, the same data and seeds with the draw and without, defaults throughout
but the prior (4 chains of 1000 kept; dbarts-bench, 2026-12-27); sigma's prior was the default,
`exponential()`, or none for a probit response. The rule, set first: a prior takes the draw if the
worst settled quantity of a fit has more effective draws a second, by two standard errors, and no
kind of quantity loses more than 5 percent. Ratios of effective draws a second, with the draw to
without, geometric means over the designs, with the standard error of the log:

| quantity | normal | laplace |
|---|---|---|
| the worst of a fit | 1.04 (0.03) | 1.03 (0.03) |
| fitted values | 1.04 (0.03) | 1.02 (0.03) |
| group levels | 0.97 (0.02) | 0.95 (0.03) |
| group slopes | 0.96 (0.02) | 1.01 (0.02) |
| coefficients and contrasts | 0.96 (0.02) | 1.01 (0.02) |
| group sds and sigma | 0.94 (0.03) | 1.00 (0.02) |

Neither gains by the rule. In two designs sigma or the coefficients lose an eighth to a quarter.
There WALNUTS alone gives more effective draws than it makes, as 4965 of 4000 for sigma, which an
exact draw between its transitions takes away.

## References

Bhattacharya, Chakraborty and Mallick (2016), Fast sampling with Gaussian scale mixture priors in
high-dimensional regression. Bou-Rabee, Carpenter, Kleppe and Liu (2025), The within-orbit
adaptive leapfrog no-U-turn sampler. Makalic and Schmidt (2016), A simple sampler for the
horseshoe estimator. Neal (2003), Slice sampling. Park and Casella (2008), The
Bayesian lasso. Piironen and Vehtari (2017), Sparsity information and regularization in the
horseshoe and other shrinkage priors. van Dyk and Park (2008), Partially collapsed Gibbs
samplers.
