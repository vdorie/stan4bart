/// \file coefficient_draw.cpp
/// \brief Draws of the coefficients given the scales of their prior, and of the
///        scales and the residual sd given the coefficients.

#include "coefficient_draw.hpp"

#include <cmath>    // std::exp, std::fabs, std::isfinite, std::log, std::sqrt
#include <limits>

#include "slice_draw.hpp"

namespace stan4bart {

namespace {

/// \brief The log density, up to a constant, of x = log(G), G a half-t of scale
///        1 on \p df degrees of freedom.
double logHalfT(double x, double df) {
  return x - 0.5 * (df + 1.0) * logOnePlusExp(2.0 * x - std::log(df));
}

/// \brief Draws the two logs a half-t is stored as, given x = log(G): of g1
///        half-normal(0, 1) and g2 inverse-gamma(df / 2, df / 2) with
///        G = g1 sqrt(g2), where g2 given G is
///        inverse-gamma((df + 1) / 2, (df + G^2) / 2).
void splitHalfT(double x, double df, double& log_g1, double& log_g2, std::mt19937_64& rng) {
  std::gamma_distribution<double> gamma(0.5 * (df + 1.0), 1.0);
  const double log_df = std::log(df);
  log_g2 = log_df + logOnePlusExp(2.0 * x - log_df) - std::log(2.0 * gamma(rng));
  log_g1 = x - 0.5 * log_g2;
}

}  // namespace

bool CoefficientDraw::applies(const ParametricModel& model) {
  if (model.K == 0) return false;
  switch (model.prior_dist) {
    case CoefPrior::hs:
    case CoefPrior::hs_plus:
    case CoefPrior::lasso:
      return true;
    case CoefPrior::laplace:
      return model.link != ResponseLink::logit;
    default:
      return false;
  }
}

CoefficientDraw::CoefficientDraw(const ParametricModel& model)
    : model_(model), num_local_scales_(model.num_local / 2), z_(model.K), log_sd_(model.K),
      mean_(model.isHorseshoe() ? Eigen::VectorXd(Eigen::VectorXd::Zero(model.K)) : model.prior_mean),
      log_prior_scale_(model.prior_scale.array().log()), log_local_(model.K, num_local_scales_),
      log_local_sum_(model.K), by_rows_(model.K > model.N) {
  if (model.link == ResponseLink::logit) return;
  partial_.resize(model.N);
  x_partial_.resize(model.K);
  scale_.resize(model.K);
  root_v_.setOnes(model.K);
  draw_.resize(model.K);
  if (!model.is_binary()) {
    beta_.resize(model.K);
    residual_.resize(model.N);
  }
  if (by_rows_) {
    row_draw_.resize(model.N);
    scaled_x_.resize(model.N, model.K);
  }
  const int size = by_rows_ ? model.N : model.K;
  precision_.resize(size, size);
  factor_ = Eigen::LLT<Eigen::MatrixXd>(size);
}

void CoefficientDraw::operator()(Eigen::VectorXd& position, std::mt19937_64& rng) {
  normal_.reset();  // so that a draw is a function of the position and the generator
  load(position);
  for (int cycle = 0; cycle < NUM_CYCLES; ++cycle) {
    if (model_.link != ResponseLink::logit) drawCoefficients(rng);
    if (model_.isHorseshoe()) drawHorseshoeScales(rng);
    else if (model_.prior_dist == CoefPrior::lasso) drawOneOverLambda(rng);
    if (!model_.is_binary()) drawSigma(rng);
  }
  store(position, rng);
}

/// \brief Reads the coefficients and their scales from \p position and forms
///        what (a) needs of the rows, which does not change within a call.
void CoefficientDraw::load(const Eigen::VectorXd& position) {
  const ParametricModel& m = model_;
  sigma_ = sigma_loaded_ = m.buildFactors(position).aux;
  group_sum_sq_ = sigma_ * sigma_ * position.segment(m.off_z_b, m.q).squaredNorm();

  for (int k = 0; k < m.K; ++k)
    z_[k] = position[m.off_u_beta + k] * m.dz_beta_du_[k] - m.z_beta_shift_[k];

  if (m.isHorseshoe()) {
    log_global_ = position[m.off_global] + 0.5 * position[m.off_global + 1];
    log_caux_ = position[m.off_caux];
    const double* local = position.data() + m.off_local;
    for (int j = 0; j < num_local_scales_; ++j)
      for (int k = 0; k < m.K; ++k)
        log_local_(k, j) = local[2 * j * m.K + k] + 0.5 * local[(2 * j + 1) * m.K + k];
    const double log_common = logCommon(), log_c2 = logSlab();
    for (int k = 0; k < m.K; ++k) log_sd_[k] = logSd(k, log_common + log_local_.row(k).sum(), log_c2);
  } else {
    log_one_over_lambda_ = m.prior_dist == CoefPrior::lasso ? position[m.off_one_over_lambda] : 0.0;
    log_sd_ = log_prior_scale_.array() + log_one_over_lambda_;
  }

  if (m.link == ResponseLink::logit) return;
  m.formEffects(position);
  partial_ = m.offset_;
  m.addGroupPart(m.b_.data(), partial_.data());
  partial_.noalias() += m.X * mean_;
  partial_ = m.y_ - partial_;
  if (m.has_weights) x_partial_.noalias() = m.X.transpose() * m.weights.cwiseProduct(partial_);
  else               x_partial_.noalias() = m.X.transpose() * partial_;
}

/// \brief Writes the coefficients and their scales to \p position. The two
///        latents of each half-t are drawn here, given it: nothing before reads
///        either by itself.
void CoefficientDraw::store(Eigen::VectorXd& position, std::mt19937_64& rng) const {
  const ParametricModel& m = model_;
  for (int k = 0; k < m.K; ++k)
    position[m.off_u_beta + k] = (z_[k] + m.z_beta_shift_[k]) / m.dz_beta_du_[k];

  if (m.isHorseshoe()) {
    splitHalfT(log_global_, m.global_prior_df, position[m.off_global], position[m.off_global + 1], rng);
    double* local = position.data() + m.off_local;
    for (int j = 0; j < num_local_scales_; ++j)
      for (int k = 0; k < m.K; ++k)
        splitHalfT(log_local_(k, j), localDf(k, j), local[2 * j * m.K + k], local[(2 * j + 1) * m.K + k], rng);
    position[m.off_caux] = log_caux_;
  } else if (m.prior_dist == CoefPrior::lasso) {
    position[m.off_one_over_lambda] = log_one_over_lambda_;
  }

  if (!m.is_binary()) {
    position[m.off_aux] = m.auxCoordinate(std::log(sigma_));
    position.segment(m.off_z_b, m.q) *= sigma_loaded_ / sigma_;
  }
}

/// \brief (a). With S = diag(sd_k / sigma), times sqrt(V_k) under laplace and
///        lasso, r = y - offset - Z b - X mean and W the weights, the
///        coefficients in units of those sds are
///        N(Q^-1 S X'W r / sigma, Q^-1), Q = I + S X'WX S.
///
/// Q is never singular, and no sd is divided by, so an sd of 0 draws from the
/// prior, as it should. Where the factor fails to rounding, as with two equal
/// columns whose sds are 1e8 times sigma, the coefficients stay as they were:
/// whether it fails depends only on what this draw holds, so that keeps the
/// distribution too.
void CoefficientDraw::drawCoefficients(std::mt19937_64& rng) {
  if (model_.isDoubleExponential()) drawVariances(rng);
  scale_ = root_v_.array() * (log_sd_.array() - std::log(sigma_)).exp();
  if (by_rows_ ? drawByRows(rng) : drawByColumns(rng)) z_ = root_v_.cwiseProduct(draw_);
}

/// \brief Draws V_k given z_k where z_k, of density exp(-|z|) / 2, is
///        N(0, V_k) given V_k and V_k is exponential of mean 2 (Park and
///        Casella 2008).
///
/// y = (V - |z|)^2 / V is then the square of a standard normal, and of the two
/// values of V that give a y, whose product is z^2, the larger has probability
/// V / (V + |z|). At z = 0, V is y.
void CoefficientDraw::drawVariances(std::mt19937_64& rng) {
  std::uniform_real_distribution<double> unif(0.0, 1.0);
  for (int k = 0; k < model_.K; ++k) {
    const double size = std::fabs(z_[k]), x = normal_(rng), y = x * x;
    const double v = size + 0.5 * (y + std::sqrt(y * (y + 4.0 * size)));
    root_v_[k] = unif(rng) * (v + size) <= v ? std::sqrt(v) : size / std::sqrt(v);
  }
}

/// \brief The draw of (a) by Q itself (K x K), into draw_.
/// \return false, with draw_ of no use, where Q's factor fails.
bool CoefficientDraw::drawByColumns(std::mt19937_64& rng) {
  precision_.noalias() = scale_.asDiagonal() * model_.crossProduct() * scale_.asDiagonal();
  precision_.diagonal().array() += 1.0;
  if (!factorPrecision()) return false;

  // Q = L L': L'^-1 (L^-1 a + e) has mean Q^-1 a and variance Q^-1
  draw_ = scale_.cwiseProduct(x_partial_) / sigma_;
  factor_.matrixL().solveInPlace(draw_);
  for (int k = 0; k < model_.K; ++k) draw_[k] += normal_(rng);
  factor_.matrixU().solveInPlace(draw_);
  return draw_.allFinite();
}

/// \brief The same draw where there are more coefficients than rows, by a matrix
///        of N x N (Bhattacharya, Chakraborty and Mallick 2016, Algorithm 1): with
///        A = W^(1/2) X S, u ~ N(0, I) and d ~ N(0, I), it is
///        u + A' (A A' + I)^-1 (W^(1/2) r / sigma - A u - d).
bool CoefficientDraw::drawByRows(std::mt19937_64& rng) {
  const ParametricModel& m = model_;
  scaled_x_.noalias() = m.X * scale_.asDiagonal();
  if (m.has_weights) scaled_x_.array().colwise() *= m.weights.array().sqrt();
  precision_.setIdentity();
  precision_.selfadjointView<Eigen::Lower>().rankUpdate(scaled_x_);
  if (!factorPrecision()) return false;

  for (int k = 0; k < m.K; ++k) draw_[k] = normal_(rng);
  row_draw_ = partial_ / sigma_;
  if (m.has_weights) row_draw_.array() *= m.weights.array().sqrt();
  row_draw_.noalias() -= scaled_x_ * draw_;
  for (int i = 0; i < m.N; ++i) row_draw_[i] -= normal_(rng);
  factor_.solveInPlace(row_draw_);
  draw_.noalias() += scaled_x_.transpose() * row_draw_;
  return draw_.allFinite();
}

/// \brief Factors precision_, the identity plus a matrix with no negative
///        eigenvalue, by its lower triangle.
///
/// Each pivot is then at least 1, and rounding puts an error of the order of
/// epsilon times the diagonal's entry on it, so a pivot that small beside its
/// entry is noise, positive or not.
/// \return whether every pivot is good to about three digits.
bool CoefficientDraw::factorPrecision() {
  constexpr double SMALLEST = 1e3 * std::numeric_limits<double>::epsilon();
  factor_.compute(precision_);
  if (factor_.info() != Eigen::Success) return false;
  const auto& L = factor_.matrixLLT();
  for (Eigen::Index k = 0; k < L.rows(); ++k)
    if (!(L(k, k) * L(k, k) >= SMALLEST * precision_(k, k))) return false;
  return true;
}

/// \brief (b) for hs and hs_plus: the local scales one by one, the global one
///        and the slab's, each half-t with its two latents summed out.
///
/// Every density below is the scale's prior times the coefficients' given it.
/// The widths are constants, as sliceDraw() asks.
void CoefficientDraw::drawHorseshoeScales(std::mt19937_64& rng) {
  const ParametricModel& m = model_;
  const double log_c2 = logSlab();
  double log_common = logCommon();

  for (int k = 0; k < m.K; ++k) {
    for (int j = 0; j < num_local_scales_; ++j) {
      const double df = localDf(k, j), x0 = log_local_(k, j);
      const double rest = log_common + log_local_.row(k).sum() - x0;
      const auto logDensity = [&](double x) {
        return logHalfT(x, df) + logCoefficient(k, logSd(k, rest + x, log_c2));
      };
      const double x = sliceDraw(logDensity, x0, 2.0, rng);
      log_local_(k, j) = x;
      moveSd(k, logSd(k, rest + x, log_c2));
    }
  }

  // for this scale, the slab's and the residual sd, which all of them share
  log_local_sum_ = log_local_.rowwise().sum();
  const double log_unit = log_common - log_global_;
  const auto logDensityGlobal = [&](double x) {
    return logHalfT(x, m.global_prior_df) + logCoefficients(log_unit + x, log_c2);
  };
  log_global_ = sliceDraw(logDensityGlobal, log_global_, 1.0, rng);
  log_common = log_unit + log_global_;
  moveSds(log_common, log_c2);

  // without a slab its scale enters nothing and is left to the target's sampler
  if (!std::isfinite(m.slab_scale)) return;
  const double log_slab_unit = log_c2 - log_caux_;
  const auto logDensitySlab = [&](double x) {
    return -0.5 * m.slab_df * (x + std::exp(-x)) + logCoefficients(log_common, log_slab_unit + x);
  };
  log_caux_ = sliceDraw(logDensitySlab, log_caux_, 1.0, rng);
  moveSds(log_common, logSlab());
}

/// \brief (b) for lasso: the scale all coefficients share, the V_k summed out.
///        Its log's density is log-concave.
void CoefficientDraw::drawOneOverLambda(std::mt19937_64& rng) {
  const ParametricModel& m = model_;
  const double df = m.prior_df[0], x0 = log_one_over_lambda_, size = z_.lpNorm<1>();
  const auto logDensity = [&](double x) {
    return (0.5 * df - m.K) * x - 0.5 * std::exp(x) - size * std::exp(x0 - x);
  };
  log_one_over_lambda_ = sliceDraw(logDensity, x0, 2.0 / std::sqrt(static_cast<double>(m.K)), rng);
  for (int k = 0; k < m.K; ++k) moveSd(k, log_prior_scale_[k] + log_one_over_lambda_);
}

/// \brief (c), for a continuous response, x = log(sigma).
///
/// What is held is the group effects, not their standardized values: these are
/// proportional to 1 / sigma, so their prior counts q more rows, of a sum of
/// squares of its own. The coefficients are held too, and give sigma a term
/// only where their sds are in units of it. The prior's x is the derivative of
/// sigma in x. The residuals are formed anew, since as a difference of
/// quadratic forms their sum of squares loses every digit where sigma is small
/// beside the fit.
void CoefficientDraw::drawSigma(std::mt19937_64& rng) {
  const ParametricModel& m = model_;
  beta_ = z_.array() * log_sd_.array().exp();
  residual_ = partial_;
  residual_.noalias() -= m.X * beta_;
  const double sum_sq = group_sum_sq_ + (m.has_weights ? m.weights.dot(residual_.cwiseAbs2())
                                                       : residual_.squaredNorm());
  const int count = m.num_rows_in + m.q;
  const bool in_units = m.isHorseshoe();
  const double log_ratio = in_units ? logCommonOverSigma() : 0.0, log_c2 = in_units ? logSlab() : 0.0;
  const auto logDensity = [&](double x) {
    double logp = x - count * x - 0.5 * sum_sq * std::exp(-2.0 * x);
    m.addAuxPrior(std::exp(x) / m.aux_prior_scale_ - m.aux_prior_shift_, logp);
    return in_units ? logp + logCoefficients(log_ratio + x, log_c2) : logp;
  };
  // about two sds of x where the prior says little
  const double x = sliceDraw(logDensity, std::log(sigma_), 2.0 / std::sqrt(2.0 * count + 1.0), rng);
  // what the model will make of the coordinate, so that all agree to the last digit
  sigma_ = m.auxAt(m.auxCoordinate(x)).aux;
  if (in_units) moveSds(logCommon(), log_c2);
}

/// \brief The degrees of freedom of coefficient \p k's local scale \p j.
double CoefficientDraw::localDf(int k, int j) const {
  return (j == 0 ? model_.prior_df : model_.prior_df2)[k];
}

/// \brief log(t / sigma), t the scale a horseshoe's coefficients share before
///        the slab.
double CoefficientDraw::logCommonOverSigma() const {
  return log_global_ + std::log(model_.global_prior_scale);
}

/// \brief log t.
double CoefficientDraw::logCommon() const { return logCommonOverSigma() + std::log(sigma_); }

/// \brief log c2: the slab's variance, infinite where there is no slab.
double CoefficientDraw::logSlab() const { return 2.0 * std::log(model_.slab_scale) + log_caux_; }

/// \brief The log of a horseshoe coefficient's sd where t L_k and c2 have the
///        logs given.
double CoefficientDraw::logSd(int k, double log_t_local, double log_c2) const {
  return log_prior_scale_[k] + SlabbedScale(2.0 * log_t_local, log_c2).log_sd;
}

/// \brief The log density, up to a constant, of coefficient \p k, held where it
///        is, under an sd of log \p log_sd.
double CoefficientDraw::logCoefficient(int k, double log_sd) const {
  return -log_sd - 0.5 * z_[k] * z_[k] * std::exp(2.0 * (log_sd_[k] - log_sd));
}

/// \brief The same of all of a horseshoe's coefficients, where t and c2 have the
///        logs given.
double CoefficientDraw::logCoefficients(double log_common, double log_c2) const {
  double sum = 0.0;
  for (int k = 0; k < model_.K; ++k) sum += logCoefficient(k, logSd(k, log_common + log_local_sum_[k], log_c2));
  return sum;
}

/// \brief Gives coefficient \p k an sd of log \p log_sd, the coefficient held.
void CoefficientDraw::moveSd(int k, double log_sd) {
  z_[k] *= std::exp(log_sd_[k] - log_sd);
  log_sd_[k] = log_sd;
}

/// \brief Gives all of a horseshoe's coefficients the sds at the t and c2 whose
///        logs are given, the coefficients held.
void CoefficientDraw::moveSds(double log_common, double log_c2) {
  for (int k = 0; k < model_.K; ++k) moveSd(k, logSd(k, log_common + log_local_sum_[k], log_c2));
}

}  // namespace stan4bart
