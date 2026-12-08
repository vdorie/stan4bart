#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <functional>
#include <random>
#include <utility>

#include <Eigen/Dense>

#include "walnutpie/adam.hpp"
#include "walnutpie/concepts.hpp"
#include "walnutpie/config.hpp"
#include "walnutpie/online_moments.hpp"
#include "walnutpie/util.hpp"
#include "walnutpie/walnuts.hpp"

namespace walnutpie::detail {

/**
 * @brief A mass matrix estimator based on exponentially discounted draws
 * and scores (gradients of log densities).
 */
class MassEstimator {
 public:
  /**
   * @brief Construct a mass matrix estimator with the specified configuration,
   * at the specified initial position and gradient of the log density at the
   * position.
   *
   * The estimator observes positions and their gradients at given iterations
   * with the function `observe()`. At each step, the discount factor for
   * discounting past draws the online moment estimators is set to
   * ```
   * discount_factor = 1 - 1 / (iter_offset + iter)
   * ```
   * where `iter_offset` is the offset specified in the configuration and `iter`
   * is the iteration number for the observation.
   *
   * The initial estimate is additively smoothed by multiplying by one
   * minus the additive smoothing and adding the additive smoothing. With a
   * configured gradient clip, every gradient observed in the early window is
   * clipped to it.
   *
   * The final estimate for the inverse mass matrix is given by the
   * geometric mean of the variance of the scores (the inverse
   * variance estimator) and the inverse variance of the draws (the
   * variance estimator).
   *
   * @param[in] warmup_cfg The warmup configuration.
   * @param[in] init_cfg The initialization configuration.
   * @throw std::invalid_argument If the position and gradient are not the same
   * size.
   */
  MassEstimator(const WarmupConfig& warmup_cfg, const InitChainConfig& init_cfg)
      : warmup_cfg_(warmup_cfg) {
    Eigen::VectorXd zero = Eigen::VectorXd::Zero(init_cfg.position().size());
    score_var_estimator_ =
        OnlineMoments(warmup_cfg.mass_init_count(), zero, init_cfg.mass());
    draw_var_estimator_ =
        OnlineMoments(warmup_cfg.mass_init_count(), zero,
                      init_cfg.mass().array().inverse().matrix());
  }

  /**
   * @brief Update the estimate for the specified iteration with the
   * observation and gradient.
   *
   * @param[in] theta The position observed.
   * @param[in] grad The gradient of the log density at the position.
   * @param[in] iteration The iteration number.
   * @pre theta.size() = grad.size()
   * @pre iteration >= 0
   */
  void observe(const Eigen::VectorXd& theta, const Eigen::VectorXd& grad,
               std::size_t iteration) {
    double discount_factor =
        1.0 - 1.0 / (warmup_cfg_.mass_init_count() +
                     static_cast<double>(iteration - start_iteration_));
    draw_var_estimator_.discount_observe(discount_factor, theta);
    if (clips(iteration)) {
      const double clip = warmup_cfg_.early_gradient_clip();
      score_var_estimator_.discount_observe(
          discount_factor, grad.cwiseMax(-clip).cwiseMin(clip));
    } else {
      score_var_estimator_.discount_observe(discount_factor, grad);
    }
  }

  /**
   * @brief Restart the estimator at the specified position and gradient,
   * discarding every observation so far.
   *
   * The restarted estimator is seeded at the current inverse mass estimate
   * `c`, lowered where the gradient at the current position is steeper. With
   * `m = (1 - s) |grad| + s`, `s` the configured additive smoothing, the
   * seed's inverse mass is `v = min(1 / m^2, c)`: the score moments start at
   * mean zero and variance `1 / v`, and the draw moments at mean `theta` and
   * variance `v`, each with the configured initial count. A seed from the
   * gradient alone would be far above the posterior variance along a
   * component whose gradient is near zero; every step along it would be
   * rejected, the chain would not move, and the next restart would reseed from
   * the same gradient. Centering the draws at the current position, not at
   * zero, keeps a posterior mean far from zero from inflating the variance of
   * the new window's draws. In the early window, `|grad|` is first capped at
   * the configured gradient clip. The discount then runs as if `iteration`
   * were the first iteration.
   *
   * @param[in] theta The current position.
   * @param[in] grad The gradient of the log density at `theta`.
   * @param[in] iteration The iteration of the first observation after the
   * restart.
   * @return `true` if the estimator restarted; `false`, leaving it unchanged,
   * if the gradient or the seed has an entry that is not finite.
   * @pre theta.size() == grad.size(), the dimension of the estimate.
   */
  bool restart(const Eigen::VectorXd& theta, const Eigen::VectorXd& grad,
               std::size_t iteration) {
    const double smoothing = warmup_cfg_.mass_additive_smoothing();
    Eigen::ArrayXd magnitude = grad.array().abs();
    if (clips(iteration)) {
      magnitude = magnitude.min(warmup_cfg_.early_gradient_clip());
    }
    const Eigen::VectorXd score_var =
        ((1 - smoothing) * magnitude + smoothing)
            .square()
            .max(inv_mass_estimate().array().inverse())
            .matrix();
    if (!(grad.allFinite() && score_var.allFinite())) {
      return false;
    }
    draw_var_estimator_ = OnlineMoments(warmup_cfg_.mass_init_count(), theta,
                                        score_var.array().inverse().matrix());
    score_var_estimator_ =
        OnlineMoments(warmup_cfg_.mass_init_count(),
                      Eigen::VectorXd::Zero(theta.size()), score_var);
    start_iteration_ = iteration;
    return true;
  }

  /**
   * @brief Return an estimate of the inverse mass matrix. The result
   * is the geometric average of the variance of the draws and the
   * inverse variance of the scores.
   *
   * @return The inverse mass matrix estimate.
   */
  Eigen::VectorXd inv_mass_estimate() const {
    return (draw_var_estimator_.variance().array() /
            score_var_estimator_.variance().array())
        .sqrt()
        .matrix();
  }

 private:
  /**
   * @brief Return `true` if the gradients observed at the specified iteration
   * are clipped: a gradient clip is configured and the iteration is in the
   * early window.
   *
   * @param[in] iteration The iteration of the observation.
   * @return `true` if the observation's gradient is clipped.
   */
  bool clips(std::size_t iteration) const noexcept {
    return warmup_cfg_.early_gradient_clip() > 0 &&
           iteration < warmup_cfg_.early_window();
  }

  /** The warmup configuration for adaptive Walnutpie. */
  WarmupConfig warmup_cfg_;

  /** The online variance estimator for draws. */
  OnlineMoments draw_var_estimator_;

  /** The online inverse variance estimator for scores. */
  OnlineMoments score_var_estimator_;

  /** The iteration the discount counts from: zero, or the last restart. */
  std::size_t start_iteration_ = 0;
};

/**
 * @brief The adaptation handler for the minimum number of micro steps
 * per macro step.
 *
 * After being constructed with a target number of macro steps, this
 * class is given observations of the number of micro steps taken and
 * adjusts the minimum number of micro steps per macro step in order
 * to achieve the target expected number of macro steps historically.
 * There is slight regularization of a single observation at depth 2,
 * but otherwise it just uses the floor of an average and thus rounds
 * down.
 */
class MinMicroStepsAdaptHandler {
 public:
  /**
   * Construct a minimum number of micro steps per macro step handler.
   *
   * @param[in] target_macro_steps Target number of expected macro steps.
   * @param[in] min_micro_steps The minimum number of micro steps to return.
   */
  MinMicroStepsAdaptHandler(double target_macro_steps,
                            std::size_t min_micro_steps)
      : target_macro_steps_(target_macro_steps),
        min_micro_steps_(min_micro_steps),
        total_macro_steps_(2.0),
        count_(1.0) {}

  /**
   * @brief Observe the specified number of macro steps in a Nuts trajectory.
   *
   * @param[in] macro_steps The number of macro steps used in a trajectory.
   */
  void observe(std::size_t macro_steps) {
    total_macro_steps_ += static_cast<double>(macro_steps);
    ++count_;
  }

  /**
   * @brief Return the estimated minimum number of micro steps.
   *
   * This estimate is designed to achieve the expected number of macro steps
   * per iteration.
   *
   * @return The minimum number of micro steps to use per macro step.
   */
  std::size_t min_micro_steps() const noexcept {
    double mean_micro = total_macro_steps_ / count_;
    double min_micro_steps = mean_micro / target_macro_steps_;
    return std::max(min_micro_steps_,
                    static_cast<std::size_t>(std::lround(min_micro_steps)));
  }

 private:
  const double target_macro_steps_;
  const std::size_t min_micro_steps_;
  double total_macro_steps_;
  double count_;
};

}  // namespace walnutpie::detail

namespace walnutpie {

/**
 * @brief The adaptive Walnuts sampler.
 *
 * The adaptive Walnuts sampler is configured in the constructor, then
 * provides a functor method `operator()()` for returning the next
 * state in warmup. Warmup re-estimates step size and mass matrix
 * each iteration, exponentially discounting the past. The warmup
 * configuration can hold the first iterations to a one-sided energy bound
 * (`WarmupConfigBuilder::early_window()`), clip the gradients the mass matrix
 * estimator observes there (`WarmupConfigBuilder::early_gradient_clip()`),
 * restart the mass matrix and step size estimates in doubling windows
 * (`WarmupConfigBuilder::mass_matrix_switch_freq()`), and run the first
 * transition under the unit inverse mass matrix at Stan's initial step size
 * (`WarmupConfigBuilder::unit_first_transition()`).
 *
 * @tparam F Type of log density/gradient function.
 * @tparam RNG Type of base random number generator.
 * @tparam Handler Type of adaptation and sampling event handler.
 */
template <LogpGrad F, std::uniform_random_bit_generator RNG, ChainHandler H>
class AdaptiveWalnuts {
 public:
  /**
   * @brief Construct an adaptive Walnuts sampler.
   *
   * The configuration objects, the base random number generator, and
   * the log density/gradient function are held by reference. The RNG
   * changes state every time a random number is generated. The
   * target depth specifies the expected Nuts tree depth, which is
   * controlled through the minimum number of micro steps per macro
   * step and adjusted with a mean estimator to achieve this average.
   *
   * @param[in] rng The base random number generator, stored by reference and
   * modifed.
   * @param[in,out] handler Event handler for adaptation and sampling, stored by
   * reference and called back.
   * @param[in] logp_grad The target log density and gradient function.
   * @param[in] init_chain_cfg The initialization configuration for a single
   * chain.
   * @param[in] warmup_cfg The warmup configuration.
   * @param[in] sampling_cfg The sampling configuration.
   */
  AdaptiveWalnuts(RNG& rng, H& handler, const F& logp_grad,
                  const InitChainConfig& init_chain_cfg,
                  const WarmupConfig& warmup_cfg,
                  const SamplingConfig& sampling_cfg)
      : warmup_cfg_(std::cref(warmup_cfg)),
        sampling_cfg_(std::cref(sampling_cfg)),
        rand_(rng),
        handler_(handler),
        logp_grad_(logp_grad, handler),
        theta_(init_chain_cfg.position()),
        iteration_(0),
        adam_(init_chain_cfg.step_size(), warmup_cfg.step_accept_rate_target(),
              warmup_cfg.step_learning_rate(), warmup_cfg.step_gradient_decay(),
              warmup_cfg.step_sq_gradient_decay(),
              warmup_cfg.step_stabilization(),
              warmup_cfg.step_learn_rate_decay()),
        mass_estimator_(warmup_cfg, init_chain_cfg),
        min_micro_estimator_(warmup_cfg.max_macro_steps_target(),
                             sampling_cfg.min_micro_steps()) {
    logp_grad_(theta_, logp_, grad_);
  }

  /**
   * @brief Generate the next state for adaptation and the handler.
   *
   * This method should be called a number of time equal to the number
   * of warmup iterations desired. These warmup draws are *not* drawn
   * from a Markov chain and are not valid for inference. After
   * warmup, call `sampler()` to return a sampler that fixes the
   * tuning parameters and provides a proper Markov chain.
   */
  void operator()() {
    Eigen::VectorXd inv_mass;
    std::size_t depth;
    const bool unit_first =
        iteration_ == 0 && warmup_cfg_.get().unit_first_transition();
    double unit_step = 0.0;
    if (unit_first) {
      // the unit matrix is its own Cholesky factor
      inv_mass = Eigen::VectorXd::Ones(theta_.size());
      unit_step = detail::unit_metric_step(logp_grad_, theta_);
      detail::NoOpStepSizeAdapter no_adaptation;
      theta_ = transition(inv_mass, inv_mass, unit_step, no_adaptation, depth);
    } else {
      inv_mass = mass_estimator_.inv_mass_estimate();
      Eigen::VectorXd chol_mass = inv_mass.array().inverse().sqrt().matrix();
      theta_ = transition(inv_mass, chol_mass, adam_.step_size(), adam_, depth);
    }
    if (mass_restart_due() &&
        mass_estimator_.restart(theta_, grad_, iteration_)) {
      adam_.restart();
    }
    mass_estimator_.observe(theta_, grad_, iteration_);
    min_micro_estimator_.observe(1 << depth);
    // the handler sees the tuning the transition ran under: the unit-metric
    // first transition's own step, otherwise the adapted step
    handler_.get().on_warmup(theta_, logp_,
                             unit_first ? unit_step : step_size(), inv_mass);
    ++iteration_;
  }

  /**
   * @brief Re-evaluate the log density and gradient at the current position.
   *
   * The cached log density and gradient carry over from the previous
   * transition, so a client that mutates the target between transitions must
   * call this before the next one; otherwise that transition's initial state
   * is scored under the previous target. Costs one log density and gradient
   * evaluation and leaves the position and every tuning value alone.
   */
  void refresh_logp_grad() { logp_grad_(theta_, logp_, grad_); }

  /**
   * @brief Return a Walnuts sampler with the current tuning parameter
   * estimates.
   *
   * The returned sampler forms a proper Markov chain. The method passes
   * along the compound random number generator and log density function and
   * is hence not marked `const`.
   *
   * @return The Walnuts sampler with current tuning parameter estimates.
   */
  WalnutsSampler<F, RNG, H> sampler() {
    handler_.get().on_warmup_complete(step_size(), inv_mass());
    return WalnutsSampler<F, RNG, H>(
        rand_.rng(), handler_, logp_grad_.logp_grad_, theta_, inv_mass(),
        step_size(), sampling_cfg_.get().max_trajectory_doublings(),
        sampling_cfg_.get().max_step_halvings(),
        min_micro_estimator_.min_micro_steps(),
        sampling_cfg_.get().max_hamiltonian_error());
  }

  /**
   * @brief Return the diagonal of the diagonal inverse mass matrix.
   *
   * @return The diagonal of the inverse mass matrix.
   */
  Eigen::VectorXd inv_mass() const {
    return mass_estimator_.inv_mass_estimate();
  }

  /**
   * @brief Return the step size.
   *
   * @return The step size.
   */
  double step_size() const { return adam_.step_size(); }

  /**
   * @brief Return the minimum number of micro steps per macro step.
   *
   * @return The minimum number of micro steps per macro step.
   */
  std::size_t min_micro_steps() const {
    return min_micro_estimator_.min_micro_steps();
  }

  /**
   * @brief Return the number of dimensions of the position.
   *
   * @return The number of dimensions.
   */
  std::size_t dim() const noexcept {
    return static_cast<std::size_t>(theta_.size());
  }

  /**
   * @brief Return the natural logarithm of the step size.
   *
   * @return The log of the step size.
   */
  double log_step_size() const noexcept { return std::log(step_size()); }

  /**
   * @brief Return the natural logarithm of the diagonal of the
   * diagonal mass matirx.
   *
   * @return The log of the diagonal of the mass matrix.
   */
  Eigen::VectorXd log_mass() const {
    // equiv. inv_mass().array().inverse().log().matrix();
    return -inv_mass().array().log().matrix();
  }

  /**
   * @brief Return the current iteration.
   *
   * @return The iteration.
   */
  std::size_t iter() const noexcept { return iteration_; }

 private:
  /**
   * @brief Return the next warmup state, its macro steps held to the
   * one-sided bound in the early window and to the two-sided bound after it,
   * and set the depth of its trajectory.
   *
   * @tparam A The type of the step size adaptation handler.
   * @param[in] inv_mass The diagonal of the diagonal inverse mass matrix.
   * @param[in] chol_mass The diagonal of the diagonal Cholesky factor of the
   * mass matrix.
   * @param[in] step The macro step size.
   * @param[in,out] adapt_handler The step size adaptation handler, which
   * observes the acceptance of each macro step.
   * @param[out] depth The number of doublings in the final trajectory.
   * @return The next state.
   */
  template <detail::StepSizeAdapter A>
  Eigen::VectorXd transition(const Eigen::VectorXd& inv_mass,
                             const Eigen::VectorXd& chol_mass, double step,
                             A& adapt_handler, std::size_t& depth) {
    if (iteration_ < warmup_cfg_.get().early_window()) {
      return transition<detail::EnergyBound::OneSided>(
          inv_mass, chol_mass, step, adapt_handler, depth);
    }
    return transition<detail::EnergyBound::TwoSided>(
        inv_mass, chol_mass, step, adapt_handler, depth);
  }

  /**
   * @brief Return the next warmup state, its macro steps held to the bound
   * `B`, and set the depth of its trajectory.
   *
   * @tparam B The bound on the energy error of each macro step.
   * @tparam A The type of the step size adaptation handler.
   * @param[in] inv_mass The diagonal of the diagonal inverse mass matrix.
   * @param[in] chol_mass The diagonal of the diagonal Cholesky factor of the
   * mass matrix.
   * @param[in] step The macro step size.
   * @param[in,out] adapt_handler The step size adaptation handler.
   * @param[out] depth The number of doublings in the final trajectory.
   * @return The next state.
   */
  template <detail::EnergyBound B, detail::StepSizeAdapter A>
  Eigen::VectorXd transition(const Eigen::VectorXd& inv_mass,
                             const Eigen::VectorXd& chol_mass, double step,
                             A& adapt_handler, std::size_t& depth) {
    return detail::transition_w<B>(
        rand_, logp_grad_, inv_mass, chol_mass, step,
        sampling_cfg_.get().max_trajectory_doublings(),
        sampling_cfg_.get().max_step_halvings(),
        min_micro_estimator_.min_micro_steps(),
        sampling_cfg_.get().max_hamiltonian_error(), std::move(theta_), depth,
        grad_, logp_, adapt_handler);
  }

  /**
   * @brief Return `true` if the mass matrix estimate restarts at the current
   * iteration: the configured first restart iteration times a power of two,
   * below half the maximum number of warmup iterations.
   *
   * @return `true` if the estimate restarts at this iteration.
   */
  bool mass_restart_due() const noexcept {
    const std::size_t first = warmup_cfg_.get().mass_matrix_switch_freq();
    return first > 0 && iteration_ % first == 0 &&
           std::has_single_bit(iteration_ / first) &&
           2 * iteration_ < warmup_cfg_.get().max_iter();
  }

  /** The warmup configuration. */
  std::reference_wrapper<const WarmupConfig> warmup_cfg_;

  /** The Walnuts sampler configuration. */
  std::reference_wrapper<const SamplingConfig> sampling_cfg_;

  /** The random number generator required for Nuts. */
  detail::Random<RNG> rand_;

  /** The adaptation and sampling event handler. */
  std::reference_wrapper<H> handler_;

  /** The target log density/gradient function. */
  const detail::NoExceptLogpGrad<F, H> logp_grad_;

  /** The current state. */
  Eigen::VectorXd theta_;

  /** The gradient of the log density at `theta_`. */
  Eigen::VectorXd grad_;

  /** The log density at `theta_`. */
  double logp_;

  /** The current iteration. */
  std::size_t iteration_;

  /** The Adam optimizer for step size adaptation.
   */
  detail::Adam adam_;

  /** The estimator for the mass matrix. */
  detail::MassEstimator mass_estimator_;

  /** The estimator for the minimum number of micro steps per macro step. */
  detail::MinMicroStepsAdaptHandler min_micro_estimator_;
};

}  // namespace walnutpie
