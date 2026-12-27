#ifndef COEFFICIENT_DRAW_HPP
#define COEFFICIENT_DRAW_HPP

/// \file coefficient_draw.hpp
/// \brief Draws of the coefficients given the scales of their prior, and of the
///        scales and the residual sd given the coefficients.

#include <random>
#include <vector>

#include <Eigen/Dense>

#include "parametric_model.hpp"

namespace stan4bart {

/// \brief Moves a position of the parametric target by exact draws of the
///        coefficients, of their prior's scales and of the residual sd, each
///        from its distribution given all else.
///
/// Under a shrinkage prior a coefficient's scale can span orders of magnitude,
/// and a trajectory, whose one step has to suit the narrowest place, crosses
/// from a large scale to a small one seldom. Given the scales the coefficients
/// are jointly normal, however unlike their sds, and given the coefficients
/// each scale is one number that no row of the data enters, so both are drawn
/// at once.
///
/// One call takes NUM_CYCLES cycles of
///   (a) all coefficients beta = mean + sd z from their joint normal
///       distribution given their sds, the group effects and the residual sd;
///       under lasso given, too, the variance V_k that makes z_k
///       normal, drawn just before and dropped after;
///   (b) under hs, hs_plus and lasso each scale in turn, given beta;
///   (c) for a continuous response the residual sd, given beta and the scales,
///       which a horseshoe's coefficients have their sds in units of.
/// The group effects are held throughout, their standardized values moving
/// against the residual sd, and every step leaves the target's distribution as
/// it was. The likelihood is normal in beta for the identity and probit links
/// alone, so a logit fit takes (b) without (a).
///
/// The scales are moved as logs, and a coefficient is held as z and the log of
/// its sd: where the sd underflows, z still says what beta is a multiple of.
///
/// The model is read at each call, so the offset, response and weights in force
/// count. One object serves one chain; its buffers are made once.
class CoefficientDraw {
public:
  /// \brief The cycles a call takes. A number fixed in advance: one chosen from
  ///        the draws would change the distribution kept.
  static constexpr int NUM_CYCLES = 3;

  /// \brief Whether \p model has coefficients under hs, hs_plus or lasso.
  ///
  /// normal and laplace, whose scales are constants, could take (a) and (c)
  /// too, and are left out: measured, they gain nothing by it.
  static bool applies(const ParametricModel& model);

  /// \param model the target, for which applies() is true; it must outlive the
  ///        object.
  explicit CoefficientDraw(const ParametricModel& model);

  /// \brief Replaces the coefficients, their scales, the residual sd and the
  ///        standardized group effects in \p position, of the model's dimension,
  ///        by a draw. The other coordinates stay as they were.
  void operator()(Eigen::VectorXd& position, std::mt19937_64& rng);

private:
  const ParametricModel& model_;

  /// \brief One log scale for every pair of latents of a horseshoe's local
  ///        scales: the pair is a half-normal and the root of an inverse-gamma
  ///        whose product, a half-t, is all the coefficient reads.
  const int num_local_scales_;

  double sigma_ = 1.0;            ///< the residual sd, 1 for a binary response
  double sigma_loaded_ = 1.0;     ///< the same in the position the call was given
  Eigen::VectorXd z_, log_sd_;    ///< beta = mean + exp(log_sd) z (K)
  Eigen::VectorXd mean_;          ///< the prior's location, 0 for a horseshoe (K)

  // the scales, as logs
  double log_global_ = 0.0;       ///< hs, hs_plus: the global half-t
  double log_caux_ = 0.0;         ///< hs, hs_plus: the slab's part
  double log_one_over_lambda_ = 0.0;  ///< lasso
  Eigen::VectorXd log_prior_scale_;   ///< the logs of the prior's scales (K)
  Eigen::MatrixXd log_local_;     ///< hs, hs_plus: the half-t's (K x num_local_scales_)
  Eigen::VectorXd log_local_sum_; ///< the sums of its rows, log(L_k) (K)

  // (a)
  bool by_rows_;                  ///< whether the N x N form is the smaller
  Eigen::VectorXd partial_;       ///< y - offset - Z b - X mean (N)
  Eigen::VectorXd x_partial_;     ///< X'W partial_ (K)
  Eigen::VectorXd scale_;         ///< the sd (a) draws under, over sigma_ (K)
  Eigen::VectorXd root_v_;        ///< lasso: sqrt(V), 1 for a horseshoe (K)
  Eigen::VectorXd draw_;          ///< the draw, in units of its prior sd (K)
  Eigen::VectorXd row_draw_;      ///< its counterpart in the rows (N)
  Eigen::MatrixXd scaled_x_;      ///< W^(1/2) X diag(scale_) (N x K)
  Eigen::MatrixXd precision_;     ///< the matrix factor_ is of
  Eigen::LLT<Eigen::MatrixXd> factor_;

  // (c)
  double group_sum_sq_ = 0.0;     ///< the sum of the squares of sigma_ z_b, which is held
  Eigen::VectorXd beta_;          ///< the coefficients less mean_ (K)
  Eigen::VectorXd residual_;      ///< y - offset - Z b - X beta (N)

  std::normal_distribution<double> normal_;

  void load(const Eigen::VectorXd& position);
  void store(Eigen::VectorXd& position, std::mt19937_64& rng) const;

  void drawCoefficients(std::mt19937_64& rng);
  void drawVariances(std::mt19937_64& rng);
  bool drawByColumns(std::mt19937_64& rng);
  bool drawByRows(std::mt19937_64& rng);
  bool factorPrecision();

  void drawHorseshoeScales(std::mt19937_64& rng);
  void drawOneOverLambda(std::mt19937_64& rng);
  void drawSigma(std::mt19937_64& rng);

  double localDf(int k, int j) const;
  double logCommonOverSigma() const;
  double logCommon() const;
  double logSlab() const;
  double logSd(int k, double log_t_local, double log_c2) const;
  double logCoefficient(int k, double log_sd) const;
  double logCoefficients(double log_common, double log_c2) const;
  void moveSd(int k, double log_sd);
  void moveSds(double log_common, double log_c2);
};

}  // namespace stan4bart

#endif  // COEFFICIENT_DRAW_HPP
