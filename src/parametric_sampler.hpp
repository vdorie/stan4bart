#ifndef PARAMETRIC_SAMPLER_HPP
#define PARAMETRIC_SAMPLER_HPP

/// \file parametric_sampler.hpp
/// \brief The common surface init.cpp's Gibbs bridge consumes from the
///        parametric conditional's sampler. Both the Stan-backed StanSampler
///        (binary) and the WALNUTS-backed WalnutsSampler (continuous) derive
///        from ParametricSampler, so the family switch is a single runtime
///        pointer and every call site goes through one shape.
///
/// The data members (sample_writer, the three name vectors, num_pars,
/// sample_writer_offset) are shared storage; the methods are virtual. The
/// sample_writer's row layout is Stan-identical for both backends:
///   [sample diag (lp__, accept_stat__)] +
///   [sampler diag (stepsize__, treedepth__, n_leapfrog__, divergent__,
///    energy__)] + [constrained params, at sample_writer_offset].

#include <cstddef>  // size_t
#include <string>
#include <vector>

#include <ext/Rinternals.h>  // SEXP

#include "double_writer.hpp"

namespace stan4bart {

/// \brief The parametric sampler's control knobs. random_seed, init_radius,
///        skip, ridge_move, coef_move, adapt_delta (the step-size acceptance-rate
///        target) and max_energy_error (the bound on a step's change in
///        energy) reach WALNUTS; the remaining NUTS-specific fields are
///        accepted-but-ignored (parsed from the R control list, never consumed)
///        so scripts that set the old Stan args still run. The struct name is
///        historical.
struct StanControl {
  /// \brief The values of init_radius, adapt_delta and max_energy_error where
  ///        the control list has none.
  static constexpr double DEFAULT_INIT_RADIUS = 2.0;
  static constexpr double DEFAULT_ADAPT_DELTA = 0.8;
  static constexpr double DEFAULT_MAX_ENERGY_ERROR = 1.0;

  unsigned int random_seed;
  double init_radius;
  int skip;
  double adapt_gamma;
  double adapt_delta;
  double adapt_kappa;
  unsigned int adapt_init_buffer;
  unsigned int adapt_term_buffer;
  unsigned int adapt_window;
  double adapt_t0;
  double stepsize;
  double stepsize_jitter;
  int max_treedepth;
  bool save_raw;     // save_raw_parameters: keep the raw unconstrained rows
  bool ridge_move;   // the random-effect scale ridge move, on by default
  bool level_move;   // the shared level move with the forest, on by default
  bool coef_move;    // the coefficients' draw given their scales, and back, on by default
  double max_energy_error;
};

void initializeStanControlFromExpression(StanControl& control, SEXP controlExpr);
void printStanControl(const StanControl& control);
SEXP createStanResultsExpr(const double_writer& sample_writer);

struct ParametricSampler {
  // shared draw storage + naming (Stan-identical layout for both backends)
  double_writer sample_writer;
  std::vector<std::string> sample_names;
  std::vector<std::string> sampler_names;
  std::vector<std::string> constrained_param_names;
  size_t sample_writer_offset;
  int num_pars;

  ParametricSampler() : sample_writer("sample"), sample_writer_offset(0), num_pars(0) {}
  virtual ~ParametricSampler() {}

  /// \brief Take one parametric transition (adapting when isWarmup).
  virtual void run(bool isWarmup) = 0;

  /// \brief One slice draw of every random-effect block's scale along the
  ///        curve that holds the linear predictor fixed; the next run()
  ///        starts from the moved position. Valid only after freeze(); a no-op
  ///        when the model carries no random-effect block.
  virtual void ridgeMove() = 0;

  /// \brief A draw of the coefficients given the scales of their prior, and of
  ///        the scales given the coefficients (CoefficientDraw), under the
  ///        offset, response and weights in force; the next run() starts from
  ///        the drawn position. Valid only after freeze(); a no-op under the
  ///        priors that have no such draw.
  virtual void coefficientMove() = 0;

  /// \brief The Gaussian factor, at the current position, on the amount S by
  ///        which the random-effect blocks with a level direction lower their
  ///        shared level together, on the response's scale: \p precision =
  ///        (sum_g 1 / omega_g)^-1 and \p location = sum_g a_g
  ///        (ParametricModel::levelFactors). Both are written not finite when
  ///        a block's factor is not (a scale underflowed). Returns false,
  ///        writing nothing, when no block has a level direction.
  virtual bool levelFactor(double* precision, double* location) = 0;

  /// \brief Lowers the shared level by \p shift, the amount the forest rose
  ///        by: splits it across the blocks (ParametricModel::splitLevel,
  ///        from the chain's generator), lowers each block's level by its
  ///        part, raises the offset by \p shift so that the linear predictor
  ///        plus offset is unchanged; the next run() starts from the moved
  ///        position. Valid only after freeze() and
  ///        directly after a levelFactor() that returned true with finite
  ///        values.
  virtual void levelShift(double shift) = 0;

  /// \brief Freeze adaptation (Stan: disengage_adaptation; WALNUTS: hand off
  ///        AdaptiveWalnuts -> WalnutsSampler).
  virtual void freeze() = 0;

  /// \brief The parametric mean X*beta + Z*b of the current draw, offset-free.
  virtual void getParametricMean(double* result) const = 0;
  /// \brief The residual sd of the current draw (continuous only).
  virtual double getSigma() const = 0;

  /// \brief The frozen adaptation summaries, valid after freeze(): the tuned
  ///        step size, the unconstrained dimension, and the diagonal inverse
  ///        mass (getInvMass writes getAdaptDim() doubles). Captured for the
  ///        warmup-off storage policy, which surfaces them in $adaptation.
  virtual double getStepSize() const = 0;
  virtual int getAdaptDim() const = 0;
  virtual void getInvMass(double* out) const = 0;

  /// \brief Cumulative leapfrog gradient-evaluation count of the parametric
  ///        target since construction. Differencing it across the warmup ->
  ///        sampling freeze yields mean leapfrog steps per transition per phase
  ///        - the runtime diagnostic surfaced in fit$adaptation$mean_leapfrog
  ///        (docs/plans/walnuts-warmup.md C0). Draw-neutral.
  virtual long long getEvalCount() const = 0;

  /// \brief Refresh the conditioning data between Gibbs transitions.
  virtual void setOffset(const double* offset) = 0;
  virtual void setResponse(const double* y) = 0;
  /// \brief Draws a probit response's latents from the chain's generator, in
  ///        place of setResponse(): row i's is normal with sd 1 about \p mean[i]
  ///        plus the offset in force, on the side of 0 that \p response[i], 0 or
  ///        1, says. A row of weight 0 takes its mean and no draw, so that its
  ///        response moves no other row's. Throws where a mean is not finite.
  virtual void drawLatents(const double* mean, const double* response) = 0;
  /// \brief Replace the likelihood's per-row weights; only on a target built
  ///        with weights (\c has_weights).
  virtual void setWeights(const double* weights) = 0;

  virtual void setVerbose(int level) = 0;

  /// \brief The full num_pars row \p row of the draw buffer.
  const double* parameterRow(std::size_t row) const {
    return sample_writer.x_base + row * sample_writer.num_pars;
  }
};

}  // namespace stan4bart

#endif  // PARAMETRIC_SAMPLER_HPP
