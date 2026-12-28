#ifndef STAN4BART_PARAMETRIC_MODEL_HPP
#define STAN4BART_PARAMETRIC_MODEL_HPP

/// \file parametric_model.hpp
/// \brief Hand-derived log-posterior and reverse-mode gradient for the
///        parametric conditional of stan4bart's Gaussian linear mixed model,
///        and of its logistic one.
///
/// A logistic fit (link logit) replaces the Gaussian likelihood by the
/// Bernoulli-logit one, sum_i w_i [y_i eta_i - log(1 + exp(eta_i))], with the
/// forest's fit in the offset and y the observed 0 or 1; it has no aux
/// dimension, as a probit fit, whose latents stand in for y, has none.
///
/// This is the WALNUTS target that replaces the autodiff'd continuous.stan
/// model. It reproduces continuous.stan's log-density (including its quirks:
/// the weighted normalizer's row count, not sum(w), the decov "onion" prior on
/// the RE covariance, and the aux->dispersion->RE-scale coupling) for the
/// reachable prior scope: Gaussian likelihood + every CoefPrior on beta +
/// {none, normal, student_t, exponential} aux + decov random effects. It
/// departs from it in five places: the normalizer does not count a row of
/// weight 0 (num_rows_in); hs_plus holds the two global scales its
/// coefficients read, where continuous.stan declares two more that nothing
/// reads and no prior bounds; the residual sd takes every positive value
/// under a prior with a location (aux_rate_), where continuous.stan keeps it
/// above the location; each block of several columns reads its own
/// concentrations (delta), where continuous.stan gives every block the first
/// ones; and every row of a block's factor is scaled by its own column's sd
/// (buildFactors), where continuous.stan scales the off-diagonal part of the
/// third and later rows by the sd of the column before.
///
/// The gradient is a hand-written reverse-mode adjoint mirroring the forward
/// loops (NOT a general autodiff), gated by finite differences.
///
/// Free (unconstrained) position vector, in continuous.stan's `parameters`
/// declaration order (the same order Stan's log_prob reads):
///   [ u_beta(Kz), latents of the coefficients' prior, z_b(q), z_T(len_z_T),
///     rho_free(len_rho), zeta_free(len_concentration), tau_free(t),
///     aux_unscaled_free(!binary) ]
///
/// The latents are positive and held as logs. They are, for K > 0,
///   hs, hs_plus: global(2), local(num_local * K), caux(1)
///   lasso:       one_over_lambda(1)
/// and none for the other families; local holds its first vector's K values,
/// then its second's. Kz is K but under product_normal, whose coefficient k is
/// a product of num_normals[k] of them.
///
/// The shrinkage families are continuous.stan's. With s the residual sd or, for
/// a binary response, 1, m and scale the prior's location and scale, and z
/// standard normal but where laplace and lasso say otherwise:
///   hs             beta_k = scale_k z_k t L_k sqrt(c2 / (c2 + t^2 L_k^2)),
///                  t = global_1 sqrt(global_2) global_prior_scale s,
///                  L_k = local_1k sqrt(local_2k), c2 = slab_scale^2 caux,
///                  which an infinite slab_scale takes out;
///                  global_1 and local_1k half-normal(0, 1), and global_2,
///                  local_2k and caux inverse-gamma(df / 2, df / 2) at
///                  global_prior_df, prior_df[k] and slab_df
///   hs_plus        as hs with L_k also times local_3k sqrt(local_4k), of the
///                  same priors, local_4k's df being prior_df2[k]
///   laplace        beta_k = m_k + scale_k z_k, z_k of density
///                  exp(-|z|) / 2
///   lasso          beta_k = m_k + one_over_lambda scale_k z_k, z_k as under
///                  laplace, one_over_lambda ~ chi-square(prior_df[0])
///   product_normal beta_k = m_k + prod_j (scale_k z_kj)
/// continuous.stan writes laplace's and lasso's z_k as sqrt(2 mix_k) times a
/// standard normal, mix_k ~ Exp(1). Here mix_k is integrated out (Park and
/// Casella 2008, equation 4): under a scale much wider than the posterior the
/// normal's spread given mix_k changes with mix_k by orders of magnitude, no one
/// step suits it, and where mix_k is small the normal stands still and beta_k
/// keeps its sign.
/// continuous.stan has no scale_k under hs and hs_plus. It is the unit of the
/// predictor: t and the slab are then in units of the response, and a column
/// divided by its spread is a scale_k of 1 over the spread.
///
/// The coefficients' coordinates are an affine map of continuous.stan's
/// z_beta, so the constant Jacobian leaves the target unchanged. Where the
/// coordinate scale equals the prior scale the map is the identity. Where it
/// is narrower, u_beta = 0 is beta = 0 and a unit of u_beta there is
/// coef_coordinate_scale units of beta, for lasso at a one_over_lambda of 1;
/// under a flat prior beta = coef_coordinate_scale * u_beta. Under hs, hs_plus
/// and product_normal, under which prior_scale alone does not set the
/// coefficient's scale, u_beta is z_beta. See coef_coordinate_scale.

#include <algorithm>  // std::any_of, std::max
#include <cassert>    // assert
#include <cmath>      // std::exp, std::log, std::log1p, std::sqrt, std::pow, std::fabs
#include <cstring>    // std::memcpy
#include <random>     // std::mt19937_64, std::uniform_real_distribution
#include <stdexcept>  // std::invalid_argument
#include <string>     // std::string, std::to_string
#include <vector>

#include <Eigen/Dense>

#include "response_link.hpp"

namespace stan4bart {

/// \brief Cornish-Fisher polynomial mapping a standard-normal deviate to a
///        student-t deviate (continuous.stan:146-158). Used for the
///        student_t / cauchy fixed-effect coefficient prior.
inline double CFt(double z, double df) {
  const double z2 = z * z, z3 = z2 * z, z5 = z2 * z3, z7 = z2 * z5, z9 = z2 * z7;
  const double df2 = df * df, df3 = df2 * df, df4 = df2 * df2;
  return z + (z3 + z) / (4.0 * df) + (5.0 * z5 + 16.0 * z3 + 3.0 * z) / (96.0 * df2)
         + (3.0 * z7 + 19.0 * z5 + 17.0 * z3 - 15.0 * z) / (384.0 * df3)
         + (79.0 * z9 + 776.0 * z7 + 1482.0 * z5 - 1920.0 * z3 - 945.0 * z) / (92160.0 * df4);
}

/// \brief d CFt / dz, the reverse-mode local derivative of the CFt transform.
inline double dCFt(double z, double df) {
  const double z2 = z * z, z4 = z2 * z2, z6 = z2 * z4, z8 = z2 * z6;
  const double df2 = df * df, df3 = df2 * df, df4 = df2 * df2;
  return 1.0 + (3.0 * z2 + 1.0) / (4.0 * df)
         + (25.0 * z4 + 48.0 * z2 + 3.0) / (96.0 * df2)
         + (21.0 * z6 + 95.0 * z4 + 51.0 * z2 - 15.0) / (384.0 * df3)
         + (711.0 * z8 + 5432.0 * z6 + 7410.0 * z4 - 5760.0 * z2 - 945.0) / (92160.0 * df4);
}

/// \brief Solves CFt(z, df) == t for z by Newton's method.
///
/// CFt is increasing for the degrees of freedom a prior takes in practice; far
/// from zero it grows as its z^9 term, whose root seeds the iteration so that
/// it does not crawl in from |t|. Returns false, leaving z unspecified, when
/// the iteration does not settle on a finite root.
inline bool solveCFt(double t, double df, double& z) {
  const double at = std::fabs(t);
  z = at <= 1.0 ? t
                : std::copysign(std::fmin(at, std::pow(at * 92160.0 * df * df * df * df / 79.0, 1.0 / 9.0)), t);
  for (int iter = 0; iter < 200; ++iter) {
    const double step = (CFt(z, df) - t) / dCFt(z, df);
    if (!std::isfinite(step)) return false;
    z -= step;
    if (std::fabs(step) <= 1e-14 * (1.0 + std::fabs(z))) return true;
  }
  return false;
}

/// \brief log(1 + exp(x)), which does not overflow.
inline double logOnePlusExp(double x) {
  return (x > 0.0 ? x : 0.0) + std::log1p(std::exp(-std::fabs(x)));
}

/// \brief A horseshoe coefficient's sd under the slab, per unit of its
///        prior_scale, as logs: weight = c2 / (c2 + v) and sd = sqrt(v weight),
///        v = exp(\p log_variance) its variance before the slab and c2 the
///        slab's. On the log scale neither v nor c2 can overflow, as their
///        product and sum can.
struct SlabbedScale {
  double log_weight, log_sd;
  SlabbedScale(double log_variance, double log_c2)
      : log_weight(-logOnePlusExp(log_variance - log_c2)), log_sd(0.5 * (log_variance + log_weight)) {}
};

/// \brief The family of the coefficients' prior. The values are those the R
///        side writes in the data's 'prior_dist'; cauchy is student_t.
enum class CoefPrior : int {
  none = 0, normal = 1, student_t = 2, hs = 3, hs_plus = 4, laplace = 5, lasso = 6, product_normal = 7
};

/// \brief The parametric target. Conditioning data (X, y, weights, offset_,
///        CSR Z, prior constants, block geometry) are held by value so the
///        sampler can refresh y_ / offset_ in place between Gibbs transitions. Matches the
///        walnutpie::LogpGrad concept: void operator()(const VectorXd&, double&,
///        VectorXd&) const.
struct ParametricModel {
  // --- dimensions ---
  int N = 0, K = 0, q = 0, t = 0;
  /// \brief The response's link. Identity takes the Gaussian likelihood on y
  ///        with the residual sd as the aux dimension; probit takes the same
  ///        likelihood at sd 1 on the latents that stand in for y, with no aux
  ///        dimension; logit takes the Bernoulli-logit one on the observed 0
  ///        or 1, with none either.
  ResponseLink link = ResponseLink::identity;
  bool has_weights = false;

  /// \brief A binary response: no residual sd, so no aux dimension.
  bool is_binary() const { return isBinary(link); }

  /// \brief When false (the storage default), eval() emits and
  ///        constrainedParamNames() names ONLY the transformed block consumers
  ///        read (aux, beta, b, theta_L). When true (save_raw_parameters
  ///        opt-in, funnel forensics) the raw rows (rawConstrainedDim) lead it.
  ///        See docs/design/walnuts.md, storage policy.
  bool save_raw = false;

  // --- data (y_ and offset_ mutable for the per-sweep Gibbs refresh) ---
  Eigen::MatrixXd X;        // N x K, centered fixed-effect design
  Eigen::VectorXd y_;       // N
  Eigen::VectorXd offset_;  // N
  Eigen::VectorXd weights;  // N (empty when !has_weights); set by setWeights()
  /// \brief The rows the Gaussian likelihood holds, its power of
  ///        1 / actual_aux: a row of positive weight w, of variance
  ///        actual_aux^2 / w, gives one power whatever w is, and a row of
  ///        weight 0 none (set by setWeights()).
  int num_rows_in = 0;

  // --- fixed-effect coefficient prior ---
  CoefPrior prior_dist = CoefPrior::normal;
  Eigen::VectorXd prior_scale;    // K
  Eigen::VectorXd prior_mean;     // K (not read by hs, hs_plus)
  Eigen::VectorXd prior_df;       // K (student_t, hs, hs_plus; lasso the first)
  Eigen::VectorXd prior_df2;      // K (hs_plus)
  double global_prior_df = 1.0, global_prior_scale = 1.0;  // hs, hs_plus
  double slab_df = 1.0, slab_scale = 1.0;                  // hs, hs_plus
  /// \brief The standardized values each coefficient is made of (K): the
  ///        caller's under product_normal, else set to 1 by finalize().
  std::vector<int> num_normals;

  /// \brief The change in each coefficient per unit of its sampler
  ///        coordinate, at the coordinate's origin (K).
  ///
  /// The sampler starts each coordinate within init_r of zero and seeds its
  /// mass from the gradient there, so a coordinate must be measured in units
  /// of the order of the coefficient's posterior spread, from an origin
  /// within a few of those units of the posterior. z_beta, measured in prior
  /// scales from the prior's location, meets neither under a prior much wider
  /// than the posterior. The caller passes the prior scale, which keeps the
  /// z_beta parameterization bit for bit, or a smaller scale, which also puts
  /// the origin at beta = 0.
  Eigen::VectorXd coef_coordinate_scale;

  // --- residual sd (aux) prior ---
  int prior_dist_for_aux = 3;     // 0 none, 1 normal, 2 student_t, 3 exponential
  double prior_scale_for_aux = 1.0;
  double prior_mean_for_aux = 0.0;
  double prior_df_for_aux = 0.0;

  // --- random-effect (decov) geometry ---
  std::vector<int> p;             // t: correlated coefs per block
  std::vector<int> l;             // t: levels per block
  int len_theta_L = 0, len_z_T = 0, len_rho = 0, len_concentration = 0;
  Eigen::VectorXd re_scale;       // t: decov `scale`
  Eigen::VectorXd tau_shape;      // t: gamma shape for tau
  /// \brief The gamma shapes of zeta, decov's `concentration` (len_concentration):
  ///        a value for each column of the blocks with p_i > 1, block after
  ///        block.
  std::vector<double> delta;
  std::vector<double> regularization;  // per block with p_i > 1
  /// \brief Each block's map A_i from effects of the columns the covariance
  ///        prior reads to effects of the block's columns in Z (t, p_i x p_i):
  ///        b_level = A_i T_i z_b_level.
  ///
  /// With r a row's entries in its level's columns, the prior is stated for
  /// the effects of r' A_i. The caller centers and scales predictors by it, so
  /// that the prior, which has one scale for a block, does not depend on a
  /// predictor's unit or its zero; the identity states the prior for the
  /// columns as they are. b and theta_L leave the model in the units of Z.
  std::vector<Eigen::MatrixXd> effect_map;

  // --- sparse Z (CSR, 0-based; eta += Z b) ---
  Eigen::VectorXd Zw;             // num_non_zero nonzero values
  std::vector<int> Zv;            // num_non_zero column indices
  std::vector<int> Zu;            // N + 1 row pointers

  /// \brief Whether each block has a level direction (t): a v_g with
  ///        r_gi' A_g v_g = 1 on every row i, r_gi the row's entries in its
  ///        level's columns of the block's part of Z.
  std::vector<int> has_level_direction;
  /// \brief The blocks' level directions, block after block, p_i values per
  ///        block (zero for a block without one).
  Eigen::VectorXd level_direction;

  // --- free-vector segment offsets (filled by finalize()) ---
  int off_u_beta = 0, off_global = 0, off_local = 0, off_caux = 0;
  int off_one_over_lambda = 0, off_z_b = 0, off_z_T = 0, off_rho = 0;
  int off_zeta = 0, off_tau = 0, off_aux = 0, dim_ = 0;
  /// \brief The coefficients' standardized values, the sum of num_normals, and
  ///        the vectors of K in the local segment.
  int Kz = 0, num_local = 0;
  /// \brief The coefficient each standardized value enters (Kz), in order.
  std::vector<int> coef_of_z;
  /// \brief Each block's first standardized effect in z_b, and its first
  ///        effect in b (t).
  std::vector<int> b_off;

  // Beta-onion prior shapes for each rho entry (len_rho), precomputed.
  Eigen::VectorXd rho_a1, rho_a2;

  // The affine map z_beta = dz_beta_du_ * u_beta - z_beta_shift_ per
  // standardized value (Kz), precomputed; under a flat prior z_beta is beta
  // itself. The shift is exactly zero where the coordinate scale is the prior
  // scale.
  Eigen::VectorXd dz_beta_du_, z_beta_shift_;

  /// \brief The map from the residual sd's coordinate u, precomputed:
  ///        aux = aux_prior_scale_ * exp(aux_rate_ * u) / aux_rate_, where the
  ///        prior is a density of z = aux / aux_prior_scale_ - aux_prior_shift_
  ///        for aux > 0.
  ///
  /// aux_prior_scale_ and aux_prior_shift_ are the prior's scale and its
  /// location in scales; 1 and 0 where it has none. log(aux) is linear in
  /// u, so aux takes every positive value on either side of the location.
  /// At u = 0 aux is one scale above a positive location and moves by one
  /// scale per unit of u, so that the start, within init_radius of 0, is
  /// near the prior where that is narrow beside its location; a unit of
  /// log(aux) would put it up to thousands of scales out, where a chain can
  /// stay. At a location of zero or below aux_rate_ is 1 and u is log(aux /
  /// aux_prior_scale_).
  double aux_prior_scale_ = 1.0, aux_prior_shift_ = 0.0, aux_rate_ = 1.0;

  /// \brief Per-grouping-factor forward cache + reverse-pass adjoints for the
  ///        make_theta_L / make_b construction. Held across eval() calls so its
  ///        buffers are reused rather than reallocated (block geometry - nc,
  ///        level_count - is fixed by finalize(), so every buffer's size is
  ///        call-invariant). g_M/g_T/g_sd/g_pi are the reverse-pass scratch.
  struct Block {
    int nc, level_count, b_off, tau_idx, rho_off, zeta_off;
    double s, trace, Zsum;
    Eigen::VectorXd pi, sd;
    Eigen::MatrixXd T;
    Eigen::MatrixXd M;               // effect_map * T, which takes z_b to b
    std::vector<double> sf, Dm;      // per onion row m (index m in 2..nc-1)
    std::vector<int> zT_row_start;   // per onion row m: start index into z_T
    Eigen::MatrixXd g_M, g_T;        // reverse adjoints of M and T
    Eigen::VectorXd g_sd, g_pi;      // reverse-pass per-block scratch
  };

  /// \brief One block's Gaussian factor on the amount d_g its share of the
  ///        level a forest shares with the group effects falls by, at a
  ///        position: N(d_g; a, 1 / omega), from the effects' N(0, I) prior
  ///        along z_gj -> z_gj - d_g w for every level j.
  struct LevelBlock {
    int block;           ///< the block's index
    Eigen::VectorXd w;   ///< T^-1 v, which moves the block's b by -d_g A v
    double omega;        ///< K |w|^2 = K v' (T T')^-1 v
    double a;            ///< sum_j w' z_j / omega
  };

  /// \brief The residual sd at a position: aux the sd, z its value under the
  ///        prior, in scales from the location, and dz_du z's derivative in
  ///        the coordinate; for a binary response, which has no sd, aux is 1
  ///        and the others are not read.
  struct AuxScale {
    double aux = 1.0, z = 0.0, dz_du = 0.0;
  };

  /// \brief Reusable eval() scratch. THREAD-SAFETY: one ParametricModel lives
  ///        per chain (walnuts_sampler.cpp Impl::model); WALNUTS holds it by
  ///        const reference (util.hpp NoExceptLogpGrad's std::cref), and eval()
  ///        is never entered concurrently on a single instance - each
  ///        chain's model is touched only by the thread that owns the chain,
  ///        whose calls are ordered, the per-chain WALNUTS classes
  ///        (AdaptiveWalnuts/WalnutsSampler) spawn no threads,
  ///        and the leapfrog evaluations and the re-emission eval run in
  ///        sequence. These mutable buffers are therefore reused across calls
  ///        (buffer reuse only; the arithmetic and its order are unchanged).
  ///        Sizes are call-invariant; buffers are sized on first use.
  mutable Eigen::VectorXd rho_, zeta_, tau_;              // len_rho, len_conc, t
  mutable Eigen::VectorXd z_beta_, beta_, dbeta_dz_;      // Kz, K, Kz
  /// \brief hs and hs_plus (K): c2 / (c2 + t^2 L_k^2), the derivative of
  ///        log dbeta_dz_[k] in log t; near 1 where the slab does not bind,
  ///        near 0 where it alone sets the coefficient's scale.
  mutable Eigen::VectorXd slab_weight_;
  mutable Eigen::VectorXd b_, eta_, g_eta_, g_beta_;      // q, N, N, K
  mutable Eigen::VectorXd g_b_, g_z_b_;                   // q
  mutable Eigen::VectorXd g_rho_, g_zeta_, g_tau_chain_, g_zT_chain_;
  mutable std::vector<Block> blocks_;                     // t
  mutable Eigen::MatrixXd cross_product_;                 // see crossProduct()

  /// \brief Count of gradient evaluations on the leapfrog hot path - eval()
  ///        calls with constrained == nullptr, i.e. every operator() the WALNUTS
  ///        integrator makes, one per leapfrog micro-step. The once-per-stored-
  ///        draw re-emission eval (constrained != nullptr) is excluded, so
  ///        (evals accrued over a phase) / (transitions in that phase) is the
  ///        mean leapfrog steps per transition - the quantity that IS the
  ///        parametric-step runtime. mutable, reached through std::cref like
  ///        the scratch buffers; one model per chain and chains in separate
  ///        processes make it race-free. A single increment on a member
  ///        disjoint from the Eigen scratch, so the __restrict hot-loop
  ///        codegen is unperturbed and draws stay bitwise identical.
  mutable long long eval_count_ = 0;

  /// \brief The cumulative leapfrog-hot-path eval count (see eval_count_).
  long long evalCount() const { return eval_count_; }

  /// \brief Take a copy of the N rows' weights, null for none, and count the
  ///        rows they leave in. The one place either is set, so the count
  ///        always follows the weights in force.
  void setWeights(const double* values) {
    has_weights = values != nullptr;
    if (has_weights) weights = Eigen::Map<const Eigen::VectorXd>(values, N);
    else             weights.resize(0);
    num_rows_in = has_weights ? static_cast<int>((weights.array() > 0.0).count()) : N;
    cross_product_.resize(0, 0);
  }

  /// \brief X'WX (K x K), W the weights in force, formed when first read and
  ///        kept until setWeights() changes them.
  const Eigen::MatrixXd& crossProduct() const {
    if (cross_product_.rows() != K) {
      if (has_weights) cross_product_.noalias() = X.transpose() * weights.asDiagonal() * X;
      else             cross_product_.noalias() = X.transpose() * X;
    }
    return cross_product_;
  }

  /// \brief hs or hs_plus.
  bool isHorseshoe() const { return prior_dist == CoefPrior::hs || prior_dist == CoefPrior::hs_plus; }

  /// \brief laplace or lasso: z_beta is standard double exponential.
  bool isDoubleExponential() const {
    return prior_dist == CoefPrior::laplace || prior_dist == CoefPrior::lasso;
  }

  /// \brief Counts the coefficients' standardized values and lays out their
  ///        segment and that of the prior's latents, up to off_z_b.
  void layoutCoefficients() {
    if (prior_dist != CoefPrior::product_normal)
      num_normals.assign(static_cast<size_t>(K), 1);
    else if (num_normals.size() != static_cast<size_t>(K) ||
             std::any_of(num_normals.begin(), num_normals.end(), [](int n) { return n < 1; }))
      throw std::invalid_argument(
          "parametric_model: num_normals must hold one positive count per coefficient");

    coef_of_z.clear();
    for (int k = 0; k < K; ++k) coef_of_z.insert(coef_of_z.end(), static_cast<size_t>(num_normals[k]), k);
    Kz = static_cast<int>(coef_of_z.size());
    num_local = prior_dist == CoefPrior::hs ? 2 : prior_dist == CoefPrior::hs_plus ? 4 : 0;

    const bool horseshoe = isHorseshoe() && K > 0;
    off_u_beta          = 0;
    off_global          = off_u_beta + Kz;
    off_local           = off_global + (horseshoe ? 2 : 0);
    off_caux            = off_local + num_local * K;
    off_one_over_lambda = off_caux + (horseshoe ? 1 : 0);
    off_z_b             = off_one_over_lambda + (prior_dist == CoefPrior::lasso && K > 0 ? 1 : 0);
  }

  /// \brief Precomputes the affine map from the coefficients' coordinates to
  ///        their standardized values. See coef_coordinate_scale.
  void mapCoefficientCoordinates() {
    dz_beta_du_.setOnes(Kz);
    z_beta_shift_.setZero(Kz);
    if (isHorseshoe() || prior_dist == CoefPrior::product_normal) return;
    // every other family has one standardized value per coefficient
    for (int k = 0; k < K; ++k) {
      if (prior_dist == CoefPrior::none) {
        dz_beta_du_[k] = coef_coordinate_scale[k];
        continue;
      }
      const double r = coef_coordinate_scale[k] / prior_scale[k];
      if (!(r < 1.0)) {
        dz_beta_du_[k] = r;
        continue;
      }
      // beta = 0 at z0, where the family's map takes z0 to -prior_mean /
      // prior_scale; beta's change per unit of z_beta there is
      // prior_scale * slope.
      const double target = -prior_mean[k] / prior_scale[k];
      double z0 = target, slope = 1.0;
      if (prior_dist == CoefPrior::student_t) {
        // without a root to center at, the normal prior's map
        if (solveCFt(target, prior_df[k], z0)) slope = dCFt(z0, prior_df[k]);
        else z0 = target;
      }
      dz_beta_du_[k] = r / slope;
      z_beta_shift_[k] = -z0;
    }
  }

  /// \brief Fills aux_prior_scale_, aux_prior_shift_ and aux_rate_ from the
  ///        residual sd's prior.
  void mapAuxCoordinate() {
    aux_prior_scale_ = prior_dist_for_aux == 0 ? 1.0 : prior_scale_for_aux;
    const bool has_location = prior_dist_for_aux == 1 || prior_dist_for_aux == 2;
    aux_prior_shift_ = has_location ? prior_mean_for_aux / prior_scale_for_aux : 0.0;
    aux_rate_ = 1.0 / (1.0 + std::max(aux_prior_shift_, 0.0));
  }

  /// \brief Validate the reachable scope and precompute segment offsets and
  ///        the rho Beta shapes. Call once after populating the data members.
  void finalize() {
    if (prior_dist < CoefPrior::none || prior_dist > CoefPrior::product_normal)
      throw std::invalid_argument("parametric_model: unsupported beta prior_dist");
    if (!is_binary() &&
        prior_dist_for_aux != 0 && prior_dist_for_aux != 1 &&
        prior_dist_for_aux != 2 && prior_dist_for_aux != 3)
      throw std::invalid_argument("parametric_model: unsupported aux prior_dist");

    layoutCoefficients();
    mapCoefficientCoordinates();
    if (!is_binary()) mapAuxCoordinate();
    off_z_T    = off_z_b + q;
    off_rho    = off_z_T + len_z_T;
    off_zeta   = off_rho + len_rho;
    off_tau    = off_zeta + len_concentration;
    off_aux    = off_tau + t;
    dim_       = off_aux + (is_binary() ? 0 : 1);

    b_off.resize(t);
    int b_mark = 0;
    for (int i = 0; i < t; ++i) {
      b_off[i] = b_mark;
      b_mark += p[i] * l[i];
    }

    // decov_lp's per-block Beta shapes for rho (continuous.stan:104-118).
    rho_a1 = Eigen::VectorXd::Zero(len_rho);
    rho_a2 = Eigen::VectorXd::Zero(len_rho);
    int pos_reg = 0, pos_rho = 0;
    for (int i = 0; i < t; ++i) {
      const int nc = p[i];
      if (nc > 1) {
        double nu = regularization[pos_reg++] + 0.5 * (nc - 2);
        rho_a1[pos_rho] = nu;
        rho_a2[pos_rho] = nu;
        for (int j = 2; j <= nc - 1; ++j) {  // 1-based j, local index j-1
          nu -= 0.5;
          rho_a1[pos_rho + (j - 1)] = 0.5 * j;
          rho_a2[pos_rho + (j - 1)] = nu;
        }
        pos_rho += nc - 1;
      }
    }
  }

  int dim() const { return dim_; }

  /// \brief The sampler's initial position: each coordinate uniform on
  ///        (-init_radius, init_radius), as Stan's init_r random start, with
  ///        the standardized group effects z_b then centered over their
  ///        factor's levels.
  ///
  /// b = A T z_b level by level, so every column of b starts with mean zero
  /// over the levels at any drawn covariance factor T, while the effects keep
  /// their spread about it. Every coordinate is drawn from \p rng in order,
  /// so the start is a function of the rng's state alone.
  ///
  /// \param rng the chain's rng, seeded by seedChainRng; advanced by dim()
  ///        draws.
  /// \param init_radius the half-width of the uniform draw, at least zero.
  /// \return the position, of length dim().
  Eigen::VectorXd initialPosition(std::mt19937_64& rng, double init_radius) const {
    Eigen::VectorXd position(dim_);
    std::uniform_real_distribution<double> unif(-init_radius, init_radius);
    for (int i = 0; i < dim_; ++i) position[i] = unif(rng);

    int mark = off_z_b;
    for (int i = 0; i < t; ++i) {
      const int nc = p[i], levels = l[i];
      for (int c = 0; c < nc; ++c) {
        double mean = 0.0;
        for (int lev = 0; lev < levels; ++lev) mean += position[mark + lev * nc + c];
        mean /= levels;
        for (int lev = 0; lev < levels; ++lev) position[mark + lev * nc + c] -= mean;
      }
      mark += nc * levels;
    }
    return position;
  }

  /// \brief The raw prefix that precedes the transformed block, one row per
  ///        coordinate and in the coordinates' order: z_beta, the latents of
  ///        the coefficients' prior, z_b, z_T, rho, zeta, tau, [aux_unscaled];
  ///        stored only under save_raw.
  int rawConstrainedDim() const { return dim_; }
  /// \brief The transformed block every consumer reads: [aux], beta, b, theta_L.
  int transformedConstrainedDim() const {
    return (is_binary() ? 0 : 1) + K + q + len_theta_L;
  }

  /// \brief Length of the constrained parameter array emitted per stored draw.
  ///        Under save_raw this is the raw prefix (rawConstrainedDim), then
  ///        the transformed block ([aux], beta, b, theta_L); by default only
  ///        the transformed block is stored.
  int constrainedDim() const {
    return (save_raw ? rawConstrainedDim() : 0) + transformedConstrainedDim();
  }

  /// \brief Index of beta.1 within the constrained array (b follows at +K).
  int betaConstrainedOffset() const {
    return (save_raw ? rawConstrainedDim() : 0) + (is_binary() ? 0 : 1);
  }
  /// \brief Index of aux.1 (the residual sd) within the constrained array;
  ///        valid only when !is_binary(). aux leads the transformed block.
  int auxConstrainedOffset() const {
    return save_raw ? rawConstrainedDim() : 0;
  }

  /// \brief The Stan-identical constrained parameter names, in the order
  ///        eval() writes them: write_array's, but for the local scales, which
  ///        run vector by vector as their coordinates do. The R side consumes
  ///        rows by name exactly as under the Stan sampler.
  std::vector<std::string> constrainedParamNames() const {
    std::vector<std::string> names;
    names.reserve(static_cast<size_t>(constrainedDim()));
    auto emit = [&](const std::string& base, int n) {
      for (int i = 1; i <= n; ++i) names.emplace_back(base + "." + std::to_string(i));
    };
    if (save_raw) {
      emit("z_beta", Kz);
      emit("global", off_local - off_global);
      for (int j = 1; j <= num_local; ++j) emit("local." + std::to_string(j), K);
      emit("caux", off_one_over_lambda - off_caux);
      emit("one_over_lambda", off_z_b - off_one_over_lambda);
      emit("z_b", q);
      emit("z_T", len_z_T);
      emit("rho", len_rho);
      emit("zeta", len_concentration);
      emit("tau", t);
      if (!is_binary()) emit("aux_unscaled", 1);
    }
    if (!is_binary()) emit("aux", 1);
    emit("beta", K);
    emit("b", q);
    emit("theta_L", len_theta_L);
    return names;
  }

  /// \brief The parametric mean X*beta + Z*b (offset-free), read from a
  ///        constrained array. Mirrors continuous.hpp::get_parametric_mean.
  void parametricMean(const double* constrained, double* result,
                      bool includeFixed, bool includeRandom) const {
    const double* betap = constrained + betaConstrainedOffset();
    const double* bp = betap + K;
    Eigen::VectorXd eta = Eigen::VectorXd::Zero(N);
    if (includeFixed && K > 0) {
      Eigen::Map<const Eigen::VectorXd> betaVec(betap, K);
      eta.noalias() += X * betaVec;
    }
    if (includeRandom && t > 0) addGroupPart(bp, eta.data());
    std::memcpy(result, eta.data(), static_cast<size_t>(N) * sizeof(double));
  }

  /// \brief The residual sd (aux) read from a constrained array.
  double getAux(const double* constrained) const {
    return constrained[auxConstrainedOffset()];
  }

  /// \brief The residual sd at its coordinate \p u, for a continuous response.
  AuxScale auxAt(double u) const {
    AuxScale result;
    result.dz_du = std::exp(aux_rate_ * u);
    const double in_scales = result.dz_du / aux_rate_;
    result.aux = aux_prior_scale_ * in_scales;
    result.z = in_scales - aux_prior_shift_;
    return result;
  }

  /// \brief The coordinate at which auxAt() gives a residual sd of log \p log_aux.
  double auxCoordinate(double log_aux) const {
    return (log_aux - std::log(aux_prior_scale_ / aux_rate_)) / aux_rate_;
  }

  /// \brief Adds to \p logp the log density, up to a constant, of the residual
  ///        sd's prior at \p z, in scales from its location.
  /// \return its derivative in z.
  double addAuxPrior(double z, double& logp) const {
    if (prior_dist_for_aux == 1) { logp += -0.5 * z * z; return -z; }
    if (prior_dist_for_aux == 2) {
      const double nu = prior_df_for_aux;
      logp += -0.5 * (nu + 1.0) * std::log(1.0 + z * z / nu);
      return -(nu + 1.0) * z / (nu + z * z);
    }
    if (prior_dist_for_aux == 3) { logp += -z; return -1.0; }
    return 0.0;
  }

  /// \brief Constrains the scale parameters of the unconstrained point \p par
  ///        into rho_, zeta_ and tau_ and builds every block's lower-triangular
  ///        factor T, and M = A T, into blocks_, with the intermediates eval()'s
  ///        reverse pass reads. Block geometry is call-invariant, so every
  ///        resize after the first call is a no-op.
  /// \return the residual sd at \p par.
  AuxScale buildFactors(const Eigen::VectorXd& par) const {
    const double* z_T_p     = par.data() + off_z_T;
    const double* rho_f_p   = par.data() + off_rho;
    const double* zeta_f_p  = par.data() + off_zeta;
    const double* tau_f_p   = par.data() + off_tau;

    rho_.resize(len_rho); zeta_.resize(len_concentration); tau_.resize(t);
    Eigen::VectorXd& rho = rho_;
    Eigen::VectorXd& zeta = zeta_;
    Eigen::VectorXd& tau = tau_;
    for (int j = 0; j < len_rho; ++j)          rho[j]  = 1.0 / (1.0 + std::exp(-rho_f_p[j]));
    for (int j = 0; j < len_concentration; ++j) zeta[j] = std::exp(zeta_f_p[j]);
    for (int i = 0; i < t; ++i)                tau[i]  = std::exp(tau_f_p[i]);

    const AuxScale result = is_binary() ? AuxScale() : auxAt(par[off_aux]);
    const double dispersion = result.aux;

    blocks_.resize(t);
    std::vector<Block>& blocks = blocks_;

    int rho_mark = 0, zeta_mark = 0, zT_mark = 0;
    for (int i = 0; i < t; ++i) {
      Block& bl = blocks[i];
      bl.nc = p[i];
      bl.level_count = l[i];
      bl.b_off = b_off[i];
      bl.tau_idx = i;
      bl.rho_off = rho_mark;
      bl.zeta_off = zeta_mark;
      const int nc = bl.nc;
      bl.s = tau[i] * re_scale[i] * dispersion;

      if (nc == 1) {
        bl.T.setConstant(1, 1, bl.s);
      } else {
        bl.trace = bl.s * bl.s * nc;
        bl.pi.resize(nc);
        double zsum = 0.0;
        for (int c = 0; c < nc; ++c) { bl.pi[c] = zeta[zeta_mark + c]; zsum += bl.pi[c]; }
        bl.Zsum = zsum;
        bl.pi /= zsum;
        zeta_mark += nc;

        bl.sd.resize(nc);
        for (int c = 0; c < nc; ++c) bl.sd[c] = std::sqrt(bl.pi[c] * bl.trace);

        bl.T.setZero(nc, nc);
        bl.T(0, 0) = bl.sd[0];
        const double T21 = 2.0 * rho[rho_mark] - 1.0;
        bl.T(1, 1) = bl.sd[1] * std::sqrt(1.0 - T21 * T21);
        bl.T(1, 0) = bl.sd[1] * T21;
        int block_rho = rho_mark + 1;  // rho used by onion rows

        bl.sf.assign(nc, 0.0);
        bl.Dm.assign(nc, 0.0);
        bl.zT_row_start.assign(nc, 0);
        // Row m is sd[m] times a unit vector, so sd[m] is column m's sd and the
        // correlations are LKJ in any order of the columns; continuous.stan has
        // sd[m - 1] off the diagonal, which gives neither.
        for (int m = 2; m < nc; ++m) {          // 0-based row m, T_row length m
          double D = 0.0;
          bl.zT_row_start[m] = zT_mark;
          for (int c = 0; c < m; ++c) { const double v = z_T_p[zT_mark + c]; D += v * v; }
          const double rho_m = rho[block_rho];
          const double sf = std::sqrt(rho_m / D) * bl.sd[m];
          bl.sf[m] = sf;
          bl.Dm[m] = D;
          for (int c = 0; c < m; ++c) bl.T(m, c) = z_T_p[zT_mark + c] * sf;
          bl.T(m, m) = std::sqrt(1.0 - rho_m) * bl.sd[m];
          zT_mark += m;
          ++block_rho;
        }
        rho_mark += nc - 1;
      }
      bl.M.noalias() = effect_map[i] * bl.T;
    }
    return result;
  }

  /// \brief The lower-triangular L with a non-negative diagonal and
  ///        L L' = M M'. A block's M that is itself lower-triangular has a
  ///        positive diagonal, as A's and T's are, and is returned bit for bit.
  static Eigen::MatrixXd lowerFactor(const Eigen::MatrixXd& M) {
    if (M.isLowerTriangular(0.0)) return M;
    // M' = Q R gives M M' = R' R
    Eigen::MatrixXd L = Eigen::HouseholderQR<Eigen::MatrixXd>(M.transpose())
                          .matrixQR().triangularView<Eigen::Upper>().transpose();
    for (Eigen::Index c = 0; c < L.cols(); ++c)
      if (L(c, c) < 0.0) L.col(c) = -L.col(c);
    return L;
  }

  /// \brief The group effects at the unconstrained point \p par, whose blocks
  ///        buildFactors() has built: b_level = M_i z_b_level, into b_.
  void formEffects(const Eigen::VectorXd& par) const {
    const double* z_b_p = par.data() + off_z_b;
    b_.resize(q);
    for (const Block& bl : blocks_) {
      const int nc = bl.nc;
      for (int lev = 0; lev < bl.level_count; ++lev) {
        const int base = bl.b_off + lev * nc;
        for (int r = 0; r < nc; ++r) {
          double acc = 0.0;
          for (int c = 0; c < nc; ++c) acc += bl.M(r, c) * z_b_p[base + c];
          b_[base + r] = acc;
        }
      }
    }
  }

  /// \brief Adds Z b to \p eta, of N values.
  void addGroupPart(const double* __restrict b, double* __restrict eta) const {
    const double* __restrict Zwp = Zw.data();
    const int* __restrict Zvp = Zv.data();
    const int* __restrict Zup = Zu.data();
    for (int i = 0; i < N; ++i) {
      double acc = 0.0;
      for (int k = Zup[i]; k < Zup[i + 1]; ++k) acc += Zwp[k] * b[Zvp[k]];
      eta[i] += acc;
    }
  }

  /// \brief The number of blocks with a level direction.
  int numLevelBlocks() const {
    int result = 0;
    for (int i = 0; i < t; ++i) result += has_level_direction[i] != 0;
    return result;
  }

  /// \brief Each level-direction block's factor on the amount its level falls
  ///        by, at the unconstrained point \p par: w = T^-1 v by a triangular
  ///        solve, omega = K |w|^2 and a = sum_j w' z_j / omega.
  ///
  /// Read from the position, so it is current wherever the position is: a
  /// stored draw row can be stale (a scale move rewrites the position and not
  /// the row) or not yet written.
  ///
  /// \param result one entry per level-direction block, in block order; sized
  ///        on the first call, its storage reused after.
  void levelFactors(const Eigen::VectorXd& par, std::vector<LevelBlock>& result) const {
    buildFactors(par);
    result.resize(static_cast<size_t>(numLevelBlocks()));
    const double* z_b_p = par.data() + off_z_b;
    int direction_mark = 0;
    std::size_t g = 0;
    for (int i = 0; i < t; ++i) {
      const Block& bl = blocks_[i];
      const int nc = bl.nc;
      if (has_level_direction[i] != 0) {
        LevelBlock& factor = result[g++];
        factor.block = i;
        factor.w = bl.T.triangularView<Eigen::Lower>().solve(level_direction.segment(direction_mark, nc));
        factor.omega = static_cast<double>(bl.level_count) * factor.w.squaredNorm();
        double projection = 0.0;
        for (int lev = 0; lev < bl.level_count; ++lev) {
          const double* z = z_b_p + bl.b_off + lev * nc;
          for (int c = 0; c < nc; ++c) projection += factor.w[c] * z[c];
        }
        factor.a = projection / factor.omega;
      }
      direction_mark += nc;
    }
  }

  /// \brief Lowers each level-direction block's level by its \p d at the
  ///        unconstrained point \p par: z_j -= d_g w_g for every level j of
  ///        block g, which moves the block's b_j by -d_g A_g v_g, and so the
  ///        linear predictor by -sum_g d_g on every row.
  /// \param factors levelFactors() at \p par, before the move.
  /// \param d one amount per entry of \p factors.
  void lowerLevels(Eigen::VectorXd& par, const std::vector<LevelBlock>& factors,
                   const double* d) const {
    double* z_b_p = par.data() + off_z_b;
    for (std::size_t g = 0; g < factors.size(); ++g) {
      const LevelBlock& factor = factors[g];
      const int nc = p[factor.block];
      for (int lev = 0; lev < l[factor.block]; ++lev) {
        double* z = z_b_p + b_off[factor.block] + lev * nc;
        for (int c = 0; c < nc; ++c) z[c] -= d[g] * factor.w[c];
      }
    }
  }

  /// \brief Splits the amount \p shift the forest rose by across the
  ///        level-direction blocks, from their factors' joint distribution
  ///        given that the amounts sum to it: Y_g ~ N(a_g, u_g) independently,
  ///        u_g = 1 / omega_g, and d = Y - u (1'Y - shift) / U, U = 1'u. One
  ///        block takes d = shift and draws nothing.
  /// \param d one amount per entry of \p factors.
  template <class RNG>
  static void splitLevel(const std::vector<LevelBlock>& factors, double shift, RNG& rng,
                         double* d) {
    const std::size_t numBlocks = factors.size();
    if (numBlocks == 1) {
      d[0] = shift;
      return;
    }
    std::normal_distribution<double> normal(0.0, 1.0);
    double totalY = 0.0, totalU = 0.0;
    for (std::size_t g = 0; g < numBlocks; ++g) {
      const double u = 1.0 / factors[g].omega;
      d[g] = factors[g].a + std::sqrt(u) * normal(rng);
      totalY += d[g];
      totalU += u;
    }
    const double excess = (totalY - shift) / totalU;
    for (std::size_t g = 0; g < numBlocks; ++g) d[g] -= excess / factors[g].omega;
  }

  /// \brief Forms z_beta_, beta_ and dbeta_dz_ at the unconstrained point
  ///        \p par and, under hs and hs_plus, slab_weight_. Given the latents
  ///        a coefficient is normal with sd dbeta_dz_[k] under hs and hs_plus.
  /// \param aux the residual sd at \p par, 1 for a binary response.
  void transformCoefficients(const Eigen::VectorXd& par, double aux) const {
    z_beta_.resize(Kz); beta_.resize(K); dbeta_dz_.resize(Kz);
    if (K == 0) return;  // no latents either, so no segment to read
    const double* u_beta = par.data() + off_u_beta;
    for (int j = 0; j < Kz; ++j) z_beta_[j] = u_beta[j] * dz_beta_du_[j] - z_beta_shift_[j];

    switch (prior_dist) {
      case CoefPrior::none:
        for (int k = 0; k < K; ++k) {
          beta_[k] = z_beta_[k];
          dbeta_dz_[k] = 1.0;
        }
        break;
      case CoefPrior::normal:
      case CoefPrior::laplace:
        for (int k = 0; k < K; ++k) {
          beta_[k] = z_beta_[k] * prior_scale[k] + prior_mean[k];
          dbeta_dz_[k] = prior_scale[k];
        }
        break;
      case CoefPrior::student_t:
        for (int k = 0; k < K; ++k) {
          beta_[k] = CFt(z_beta_[k], prior_df[k]) * prior_scale[k] + prior_mean[k];
          dbeta_dz_[k] = dCFt(z_beta_[k], prior_df[k]) * prior_scale[k];
        }
        break;
      case CoefPrior::hs:
      case CoefPrior::hs_plus: {
        const double* local = par.data() + off_local;
        const double log_t = par[off_global] + 0.5 * par[off_global + 1]
                             + std::log(global_prior_scale) + std::log(aux);
        const double log_c2 = 2.0 * std::log(slab_scale) + par[off_caux];
        slab_weight_.resize(K);
        for (int k = 0; k < K; ++k) {
          double log_L = 0.0;
          for (int j = 0; j < num_local; j += 2) log_L += local[j * K + k] + 0.5 * local[(j + 1) * K + k];
          const SlabbedScale slabbed(2.0 * (log_t + log_L), log_c2);
          slab_weight_[k] = std::exp(slabbed.log_weight);
          dbeta_dz_[k] = prior_scale[k] * std::exp(slabbed.log_sd);
          beta_[k] = z_beta_[k] * dbeta_dz_[k];
        }
        break;
      }
      case CoefPrior::lasso: {
        const double one_over_lambda = std::exp(par[off_one_over_lambda]);
        for (int k = 0; k < K; ++k) {
          dbeta_dz_[k] = one_over_lambda * prior_scale[k];
          beta_[k] = prior_mean[k] + z_beta_[k] * dbeta_dz_[k];
        }
        break;
      }
      case CoefPrior::product_normal:
        // Each factor's derivative is the product of the others, taken from
        // the running products on either side of it: a factor may be zero.
        for (int k = 0, first = 0; k < K; first += num_normals[k], ++k) {
          const int last = first + num_normals[k] - 1;
          double before = std::pow(prior_scale[k], num_normals[k]);
          for (int j = first; j <= last; ++j) { dbeta_dz_[j] = before; before *= z_beta_[j]; }
          beta_[k] = prior_mean[k] + before;
          double after = 1.0;
          for (int j = last; j >= first; --j) { dbeta_dz_[j] *= after; after *= z_beta_[j]; }
        }
        break;
    }
  }

  /// \brief The reverse pass of transformCoefficients() at \p par, from
  ///        g_beta_, the log likelihood's derivative in beta: adds the prior of
  ///        the coefficients' standardized values and latents, with the log
  ///        Jacobians of the latents' logs, to \p logp, and writes the gradient
  ///        in both segments. The densities drop their constants in the
  ///        prior's own parameters.
  /// \return the derivative in log aux through the coefficients' scale, which
  ///         only hs and hs_plus tie to it.
  double reverseCoefficients(const Eigen::VectorXd& par, double& logp, Eigen::VectorXd& grad) const {
    for (int j = 0; j < Kz; ++j) {
      double g = g_beta_[coef_of_z[j]] * dbeta_dz_[j];
      if (isDoubleExponential()) {
        // the density has a corner at 0, where its slope is taken as 0
        g -= (z_beta_[j] > 0.0) - (z_beta_[j] < 0.0);
        logp -= std::fabs(z_beta_[j]);
      } else if (prior_dist != CoefPrior::none) {
        g += -z_beta_[j];
        logp += -0.5 * z_beta_[j] * z_beta_[j];
      }
      grad[off_u_beta + j] = g * dz_beta_du_[j];
    }
    if (K == 0) return 0.0;

    // The latent x at coordinate i, u = log x; g is the likelihood's
    // derivative in u, and log x's Jacobian is u.
    const auto halfNormal = [&](int i, double g) {
      const double x2 = std::exp(2.0 * par[i]);
      logp += par[i] - 0.5 * x2;
      grad[i] = g + 1.0 - x2;
    };
    const auto inverseGamma = [&](int i, double g, double df) {
      const double inverse = std::exp(-par[i]);
      logp += -0.5 * df * (par[i] + inverse);
      grad[i] = g - 0.5 * df * (1.0 - inverse);
    };
    // the likelihood's derivative in the log of the coefficient's scale
    const auto g_log_scale = [&](int k) { return g_beta_[k] * z_beta_[k] * dbeta_dz_[k]; };

    if (isHorseshoe()) {
      double g_log_t = 0.0, g_log_c2 = 0.0;
      for (int k = 0; k < K; ++k) {
        const double g = g_log_scale(k), g_log_L = g * slab_weight_[k];
        g_log_t += g_log_L;
        g_log_c2 += 0.5 * g * (1.0 - slab_weight_[k]);
        for (int j = 0; j < num_local; j += 2) {
          halfNormal(off_local + j * K + k, g_log_L);
          inverseGamma(off_local + (j + 1) * K + k, 0.5 * g_log_L, (j == 0 ? prior_df : prior_df2)[k]);
        }
      }
      halfNormal(off_global, g_log_t);
      inverseGamma(off_global + 1, 0.5 * g_log_t, global_prior_df);
      inverseGamma(off_caux, g_log_c2, slab_df);
      return g_log_t;
    }
    if (prior_dist == CoefPrior::lasso) {
      double g = 0.0;
      for (int k = 0; k < K; ++k) g += g_log_scale(k);
      const int i = off_one_over_lambda;
      const double x = std::exp(par[i]);
      logp += 0.5 * (prior_df[0] * par[i] - x);
      grad[i] = g + 0.5 * (prior_df[0] - x);
    }
    return 0.0;
  }

  /// \brief Evaluate the log-posterior and its gradient at the unconstrained
  ///        point `par`. Matches the walnutpie::LogpGrad concept.
  void operator()(const Eigen::VectorXd& par, double& logp, Eigen::VectorXd& grad) const {
    eval(par, logp, grad, nullptr);
  }

  /// \brief The log-posterior, its gradient, and (when `constrained` is
  ///        non-null) the constrained parameter array, in the order of
  ///        constrainedParamNames(). C2's WALNUTS wrapper calls this once per stored draw to
  ///        re-emit beta/b/theta_L/aux with Stan-identical names; the sampling
  ///        hot path calls operator() (constrained == nullptr) so no re-emission
  ///        cost is paid per leapfrog. Parameter-independent constants are
  ///        dropped (so the value matches Stan's log_prob up to a constant).
  void eval(const Eigen::VectorXd& par, double& logp, Eigen::VectorXd& grad,
            double* constrained) const {
    // Count only the leapfrog hot path (operator() -> constrained == nullptr);
    // the re-emission eval carries a constrained buffer and is not a leapfrog.
    if (constrained == nullptr) ++eval_count_;
    assert(par.size() == dim_ && "eval: position vector size must equal dim()");
    if (grad.size() != dim_) grad.resize(dim_);
    grad.setZero();
    logp = 0.0;

    const double* z_b_p     = par.data() + off_z_b;
    const double* z_T_p     = par.data() + off_z_T;

    // --- constrain rho / zeta / tau / aux and build each block's T and M ---
    const AuxScale aux_scale = buildFactors(par);
    const double aux = aux_scale.aux, dispersion = aux, actual_aux = aux;
    const Eigen::VectorXd& rho = rho_;
    const Eigen::VectorXd& zeta = zeta_;
    const Eigen::VectorXd& tau = tau_;
    std::vector<Block>& blocks = blocks_;

    // --- z_beta = affine(u_beta), beta = transform(z_beta, latents) ---
    transformCoefficients(par, aux);
    const Eigen::VectorXd& beta = beta_;

    // --- forward make_b ---
    formEffects(par);
    const Eigen::VectorXd& b = b_;

    // --- constrained re-emission (constrainedParamNames order): only when the
    //     caller wants the stored draw, not on the leapfrog hot path. theta_L
    //     is the column-major vech of the Cholesky factor of each block's
    //     covariance of b, M M' (continuous.stan:51-55). ---
    if (constrained != nullptr) {
      int o = 0;
      if (save_raw) {
        for (int j = 0; j < Kz; ++j)                 constrained[o++] = z_beta_[j];
        for (int i = off_global; i < off_z_b; ++i)   constrained[o++] = std::exp(par[i]);
        for (int s = 0; s < q; ++s)                  constrained[o++] = z_b_p[s];
        for (int e = 0; e < len_z_T; ++e)            constrained[o++] = z_T_p[e];
        for (int j = 0; j < len_rho; ++j)            constrained[o++] = rho[j];
        for (int j = 0; j < len_concentration; ++j)  constrained[o++] = zeta[j];
        for (int i = 0; i < t; ++i)                  constrained[o++] = tau[i];
        if (!is_binary())                            constrained[o++] = aux_scale.z;  // aux_unscaled
      }
      if (!is_binary())                              constrained[o++] = aux; // residual sd
      for (int k = 0; k < K; ++k)                    constrained[o++] = beta[k];
      for (int s = 0; s < q; ++s)                    constrained[o++] = b[s];
      for (const Block& bl : blocks) {
        const int nc = bl.nc;
        const Eigen::MatrixXd L = lowerFactor(bl.M);
        for (int c = 0; c < nc; ++c)
          for (int r = c; r < nc; ++r) constrained[o++] = L(r, c);
      }
    }

    // --- eta = offset_ + X beta + Z b ---
    // The reused scratch lives in members (reached through `this`), which
    // defeats the no-alias codegen the compiler got for free when these were
    // stack temporaries; the O(N) loops below re-establish it with restrict-
    // qualified local pointers into the (genuinely non-overlapping) buffers.
    // Purely a compiler hint - the iteration order, the values, and the
    // accumulation order are byte-for-byte identical (bitwise-gated).
    eta_ = offset_;
    Eigen::VectorXd& eta = eta_;
    if (K > 0) eta.noalias() += X * beta;
    addGroupPart(b_.data(), eta_.data());

    g_eta_.resize(N);
    Eigen::VectorXd& g_eta = g_eta_;
    double S = 0.0;  // sum_i w_i r_i^2, Gaussian only
    if (link == ResponseLink::logit) {
      // --- Bernoulli-logit likelihood; g_eta = w .* (y - plogis(eta)) ---
      // log(1 + exp(eta)), plogis(eta) and 1 - plogis(eta) are formed from
      // exp(-|eta|), which cannot overflow, and y - plogis(eta) as
      // y (1 - plogis(eta)) - (1 - y) plogis(eta), which for y of 0 or 1 takes
      // one of the two without cancellation. log1pExp is logOnePlusExp(e),
      // written out because all three share the one exponential.
      const double* __restrict yp = y_.data();
      const double* __restrict etap = eta_.data();
      double* __restrict getap = g_eta_.data();
      const double* __restrict wp = has_weights ? weights.data() : nullptr;
      double sum = 0.0;
      for (int i = 0; i < N; ++i) {
        const double e = etap[i];
        const double z = std::exp(-std::fabs(e));
        const double log1pExp = (e > 0.0 ? e : 0.0) + std::log1p(z);
        const double smaller = z / (1.0 + z), larger = 1.0 / (1.0 + z);
        const double probability = e > 0.0 ? larger : smaller;
        const double complement = e > 0.0 ? smaller : larger;
        const double w = has_weights ? wp[i] : 1.0;
        sum += w * (yp[i] * e - log1pExp);
        getap[i] = w * (yp[i] * complement - (1.0 - yp[i]) * probability);
      }
      logp += sum;
    } else {
      // --- Gaussian likelihood; g_eta = lambda * (w .* r) ---
      const double lambda = 1.0 / (actual_aux * actual_aux);
      const double* __restrict yp = y_.data();
      const double* __restrict etap = eta_.data();
      double* __restrict getap = g_eta_.data();
      const double* __restrict wp = has_weights ? weights.data() : nullptr;
      for (int i = 0; i < N; ++i) {
        const double r = yp[i] - etap[i];
        const double w = has_weights ? wp[i] : 1.0;
        S += w * r * r;
        getap[i] = lambda * w * r;
      }
      logp += -num_rows_in * std::log(actual_aux) - 0.5 * lambda * S;
    }

    // --- backprop eta -> beta, b ---
    // g_beta = X^T g_eta into reused storage (same GEMV, no per-call temporary)
    if (K > 0) g_beta_.noalias() = X.transpose() * g_eta;
    else       g_beta_.resize(0);
    g_b_.setZero(q);
    Eigen::VectorXd& g_b = g_b_;
    {
      double* __restrict gbp = g_b_.data();
      const double* __restrict getap = g_eta_.data();
      const double* __restrict Zwp = Zw.data();
      const int* __restrict Zvp = Zv.data();
      const int* __restrict Zup = Zu.data();
      for (int i = 0; i < N; ++i)
        for (int k = Zup[i]; k < Zup[i + 1]; ++k) gbp[Zvp[k]] += Zwp[k] * getap[i];
    }

    // --- reverse make_b: g_M += g_b_level z_b_level^T; g_z_b += M^T g_b_level;
    //     g_T = A^T g_M, of which the lower triangle alone is read ---
    g_z_b_.setZero(q);
    Eigen::VectorXd& g_z_b = g_z_b_;
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      Block& bl = blocks[bi];
      const int nc = bl.nc;
      bl.g_M.setZero(nc, nc);
      Eigen::MatrixXd& gM = bl.g_M;
      for (int lev = 0; lev < bl.level_count; ++lev) {
        const int base = bl.b_off + lev * nc;
        for (int r = 0; r < nc; ++r) {
          const double gbr = g_b[base + r];
          for (int c = 0; c < nc; ++c) gM(r, c) += gbr * z_b_p[base + c];
          for (int c = 0; c < nc; ++c) g_z_b[base + c] += bl.M(r, c) * gbr;
        }
      }
      bl.g_T.noalias() = effect_map[bi].transpose() * gM;
    }

    // --- reverse make_theta_L: g_T -> {dispersion, tau, zeta, rho, z_T} ---
    g_rho_.setZero(len_rho);
    g_zeta_.setZero(len_concentration);
    g_tau_chain_.setZero(t);
    g_zT_chain_.setZero(len_z_T);
    Eigen::VectorXd& g_rho = g_rho_;
    Eigen::VectorXd& g_zeta = g_zeta_;
    Eigen::VectorXd& g_tau_chain = g_tau_chain_;
    Eigen::VectorXd& g_zT_chain = g_zT_chain_;
    double g_disp = 0.0;
    for (size_t bi = 0; bi < blocks.size(); ++bi) {
      Block& bl = blocks[bi];
      const int nc = bl.nc;
      const Eigen::MatrixXd& gT = bl.g_T;
      double g_s = 0.0;

      if (nc == 1) {
        g_s = gT(0, 0);
      } else {
        double g_trace = 0.0;
        bl.g_sd.setZero(nc);
        bl.g_pi.setZero(nc);
        Eigen::VectorXd& g_sd = bl.g_sd;
        Eigen::VectorXd& g_pi = bl.g_pi;

        // T(0,0) = sd[0]
        g_sd[0] += gT(0, 0);
        // row 1: T21 and the sqrt(1 - T21^2) diagonal
        const double T21 = 2.0 * rho[bl.rho_off] - 1.0;
        const double c22 = std::sqrt(1.0 - T21 * T21);
        double g_T21 = 0.0;
        g_sd[1] += gT(1, 0) * T21;
        g_T21   += gT(1, 0) * bl.sd[1];
        g_sd[1] += gT(1, 1) * c22;
        g_T21   += gT(1, 1) * bl.sd[1] * (-T21 / c22);
        g_rho[bl.rho_off] += g_T21 * 2.0;

        int block_rho = bl.rho_off + 1;
        for (int m = 2; m < nc; ++m) {
          const double sf = bl.sf[m], D = bl.Dm[m];
          const double rho_m = rho[block_rho];
          const int zt0 = bl.zT_row_start[m];
          double g_sf = 0.0;
          for (int c = 0; c < m; ++c) {
            const double v = z_T_p[zt0 + c];
            g_zT_chain[zt0 + c] += gT(m, c) * sf;
            g_sf += gT(m, c) * v;
          }
          // diagonal T(m,m) = sqrt(1 - rho_m) * sd[m]
          const double dmm = std::sqrt(1.0 - rho_m);
          g_sd[m] += gT(m, m) * dmm;
          g_rho[block_rho] += gT(m, m) * bl.sd[m] * (-0.5 / dmm);
          // sf = q * sd[m], q = sqrt(rho_m / D)
          const double qv = sf / bl.sd[m];
          const double g_q = g_sf * bl.sd[m];
          g_sd[m] += g_sf * qv;
          g_rho[block_rho] += g_q * (0.5 / (D * qv));
          const double g_D = g_q * (-0.5 * qv / D);
          for (int c = 0; c < m; ++c) g_zT_chain[zt0 + c] += g_D * 2.0 * z_T_p[zt0 + c];
          ++block_rho;
        }

        // sd[j] = sqrt(pi[j] * trace)
        for (int j = 0; j < nc; ++j) {
          g_pi[j]  += g_sd[j] * 0.5 * bl.trace / bl.sd[j];
          g_trace  += g_sd[j] * 0.5 * bl.pi[j] / bl.sd[j];
        }
        // pi[j] = zeta_block[j] / Zsum
        double dotgp = 0.0;
        for (int j = 0; j < nc; ++j) dotgp += g_pi[j] * bl.pi[j];
        for (int j = 0; j < nc; ++j) g_zeta[bl.zeta_off + j] += (g_pi[j] - dotgp) / bl.Zsum;
        // trace = nc * s^2
        g_s = g_trace * 2.0 * nc * bl.s;
      }

      // s = tau_i * scale_i * dispersion
      g_tau_chain[bl.tau_idx] += g_s * re_scale[bl.tau_idx] * dispersion;
      g_disp += g_s * tau[bl.tau_idx] * re_scale[bl.tau_idx];
    }

    // --- priors + Jacobians + constrain-backprop, writing the free-space grad ---

    // the coefficients' standardized values and latents
    const double g_log_aux_coef = reverseCoefficients(par, logp, grad);

    // z_b ~ N(0,1)
    for (int s = 0; s < q; ++s) {
      grad[off_z_b + s] = g_z_b[s] - z_b_p[s];
      logp += -0.5 * z_b_p[s] * z_b_p[s];
    }

    // z_T ~ N(0,1) over ALL allocated entries (chain nonzero only on consumed)
    for (int e = 0; e < len_z_T; ++e) {
      grad[off_z_T + e] = g_zT_chain[e] - z_T_p[e];
      logp += -0.5 * z_T_p[e] * z_T_p[e];
    }

    // rho ~ Beta(a1, a2) (onion) + logit Jacobian
    for (int j = 0; j < len_rho; ++j) {
      const double rj = rho[j];
      const double prior_d = (rho_a1[j] - 1.0) / rj - (rho_a2[j] - 1.0) / (1.0 - rj);
      grad[off_rho + j] = (g_rho[j] + prior_d) * rj * (1.0 - rj) + (1.0 - 2.0 * rj);
      logp += (rho_a1[j] - 1.0) * std::log(rj) + (rho_a2[j] - 1.0) * std::log(1.0 - rj)
              + std::log(rj) + std::log(1.0 - rj);
    }

    // zeta ~ Gamma(delta, 1) + log Jacobian
    for (int j = 0; j < len_concentration; ++j) {
      const double zj = zeta[j];
      const double prior_d = (delta[j] - 1.0) / zj - 1.0;
      grad[off_zeta + j] = (g_zeta[j] + prior_d) * zj + 1.0;
      logp += (delta[j] - 1.0) * std::log(zj) - zj + std::log(zj);
    }

    // tau ~ Gamma(shape, 1) + log Jacobian
    for (int i = 0; i < t; ++i) {
      const double ti = tau[i];
      const double prior_d = (tau_shape[i] - 1.0) / ti - 1.0;
      grad[off_tau + i] = (g_tau_chain[i] + prior_d) * ti + 1.0;
      logp += (tau_shape[i] - 1.0) * std::log(ti) - ti + std::log(ti);
    }

    // aux_unscaled (continuous): likelihood-direct + dispersion coupling + the
    // horseshoe's scale + prior on aux_unscaled + log Jacobian
    if (!is_binary()) {
      const double g_aux = (-num_rows_in / aux + S / (aux * aux * aux)) + g_disp + g_log_aux_coef / aux;
      double g_z = g_aux * aux_prior_scale_;
      g_z += addAuxPrior(aux_scale.z, logp);
      grad[off_aux] = g_z * aux_scale.dz_du + aux_rate_;
      logp += aux_rate_ * par[off_aux];  // log(dz_du)
    }

    // Non-finite values (exp overflow in tau/zeta/aux at extreme leapfrog
    // positions) must THROW, matching Stan's log_prob contract: WALNUTS'
    // NoExceptLogpGrad catches and substitutes -inf logp + zero gradient,
    // treating the step as divergent. Silently returning NaN instead poisons
    // the accept probability and, through Adam, the adapted step size.
    if (!std::isfinite(logp) || !grad.allFinite())
      throw std::domain_error("parametric_model: non-finite log density or gradient");
  }
};

}  // namespace stan4bart

#endif  // STAN4BART_PARAMETRIC_MODEL_HPP
