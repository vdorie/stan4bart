// The model of a stan4bart fit under prior = hs_plus(), with one random
// intercept and the forest's fit known (o): the reference that
// benchmarks/R/compare-rstanarm-shrinkage.R compares stan4bart with.
//
// rstanarm's own hs_plus is no reference. Its programs declare four global
// scales, give a prior to two and read two, so the other two have a flat prior
// on the positive half-line and its posterior is improper. This program has
// the two that are read; every density is otherwise rstanarm 2.32.2's.
data {
  int<lower=1> n;
  int<lower=1> K;
  int<lower=1> J;
  matrix[n, K] X;
  vector[n] o;
  array[n] int<lower=1, upper=J> g;
  // a continuous response (y, with a residual sd) or a binary one (y_binary,
  // under the logit link, with none)
  int<lower=0, upper=1> is_binary;
  vector[n] y;
  array[n] int<lower=0, upper=1> y_binary;
  vector<lower=0>[K] df1;
  vector<lower=0>[K] df2;
  real<lower=0> global_df;
  real<lower=0> global_scale;
  real<lower=0> slab_df;
  real<lower=0> slab_scale;
  real<lower=0> aux_rate;
}
parameters {
  vector[K] z;
  array[2] real<lower=0> global;
  array[4] vector<lower=0>[K] local;
  real<lower=0> caux;
  array[1 - is_binary] real<lower=0> sigma;
  real<lower=0> tau;
  vector[J] z_b;
}
transformed parameters {
  real dispersion = is_binary ? 1.0 : sigma[1];
  real sd_g = tau * dispersion;
  vector[K] beta;
  {
    vector[K] lambda2 = square(local[1] .* local[3]) .* local[2] .* local[4];
    real t = global[1] * sqrt(global[2]) * global_scale * dispersion;
    real c2 = square(slab_scale) * caux;
    beta = z .* sqrt(c2 * lambda2 ./ (c2 + square(t) * lambda2)) * t;
  }
}
model {
  vector[n] eta = X * beta + o + sd_g * z_b[g];
  z ~ std_normal();
  global[1] ~ std_normal();
  global[2] ~ inv_gamma(0.5 * global_df, 0.5 * global_df);
  local[1] ~ std_normal();
  local[2] ~ inv_gamma(0.5 * df1, 0.5 * df1);
  local[3] ~ std_normal();
  local[4] ~ inv_gamma(0.5 * df2, 0.5 * df2);
  caux ~ inv_gamma(0.5 * slab_df, 0.5 * slab_df);
  tau ~ exponential(1);
  z_b ~ std_normal();
  if (is_binary) {
    y_binary ~ bernoulli_logit(eta);
  } else {
    sigma ~ exponential(aux_rate);
    y ~ normal(eta, sigma[1]);
  }
}
