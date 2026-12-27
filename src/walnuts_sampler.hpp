#ifndef WALNUTS_SAMPLER_HPP
#define WALNUTS_SAMPLER_HPP

/// \file walnuts_sampler.hpp
/// \brief The WALNUTS-backed parametric sampler for both response families.
///
/// Presents exactly the surface init.cpp's Gibbs bridge consumes (via the
/// ParametricSampler base), driving a WALNUTS AdaptiveWalnuts/WalnutsSampler
/// over the hand-derived ParametricModel target instead of Stan's NUTS. The
/// walnuts + Eigen machinery is hidden behind a PIMPL so init.cpp never sees
/// them and stays a plain R-API translation unit.
///
/// Lifecycle mirrors bairrtt's IrtSampler: construct in the adapting phase,
/// drive one adapting transition per warmup sweep (run(true)), freeze() at
/// disengageAdaptation, then one fixed-tuning transition per sampling sweep
/// (run(false)). offset_/response refreshes update the referenced functor data
/// in place, so the next transition conditions on the moved BART fit.

#include <ext/Rinternals.h>  // SEXP

#include <vector>

#include "parametric_sampler.hpp"

namespace stan4bart {

struct WalnutsSampler : public ParametricSampler {
  /// \param dataExpr the marshaled Stan data list (built by the R side).
  /// \param random_seed the per-chain seed (threaded exactly as Stan's was).
  /// \param init_radius unconstrained init half-width (Stan's init_r); the
  ///        standardized group effects are then centered over their levels.
  /// \param num_warmup the outer loop's warmup sweep count.
  /// \param step_accept_rate_target the Adam step-size acceptance-rate target
  ///        (Stan's adapt_delta analog); 0.8 reproduces the prior fixed default.
  /// \param max_energy_error the largest change in energy a step of a trajectory
  ///        may make before it is retried in halves, in warmup and in sampling;
  ///        positive and finite.
  /// \param save_raw keep the raw unconstrained rows in the stored draw.
  WalnutsSampler(SEXP dataExpr, unsigned int random_seed, double init_radius,
                 int num_warmup, double step_accept_rate_target,
                 double max_energy_error, bool save_raw);
  ~WalnutsSampler() override;

  void run(bool isWarmup) override;
  void ridgeMove() override;
  bool levelFactor(double* precision, double* location) override;
  void levelShift(double shift) override;
  void freeze() override;

  void getParametricMean(double* result) const override;
  double getSigma() const override;

  double getStepSize() const override;
  int getAdaptDim() const override;
  void getInvMass(double* out) const override;
  long long getEvalCount() const override;

  void setOffset(const double* offset) override;
  void setResponse(const double* y) override;
  void drawLatents(const double* mean, const double* response) override;
  void setWeights(const double* weights) override;
  void setVerbose(int level) override;

  /// \brief What the level move's rebuild check reads: a frozen sampler is
  ///        placed at a position, takes levelFactor() and levelShift(), and
  ///        then one transition through run(), against one transition of a
  ///        sampler built afresh at the moved position under the moved
  ///        target from the same generator state. The two transitions agree
  ///        bit for bit exactly when the move left the frozen sampler at the
  ///        moved position with that position's cached log density and
  ///        gradient.
  struct LevelMoveCheck {
    double precision, location;        ///< levelFactor() at the position
    std::vector<double> split;         ///< the shift's part per level-direction block
    std::vector<double> moved;         ///< the position after levelShift()
    std::vector<double> next;          ///< the position after run()
    double nextLogDensity;
    std::vector<double> reference;     ///< the fresh sampler's transition
    double referenceLogDensity;
  };

  /// \brief The test surface of the level move (stan4bart_level_move_check):
  ///        runs the check above on the model of \p dataExpr from
  ///        \p position, the generator seeded with \p seed. Throws
  ///        std::invalid_argument where no block has a level direction.
  static LevelMoveCheck checkLevelMove(SEXP dataExpr, const double* position,
                                       unsigned int seed, double shift);

  /// \brief What the ridge move's check reads: the linear predictor X beta + Z b
  ///        before and after one ridgeMove() from a position, and the
  ///        positions. The move rescales each block's scale and its
  ///        standardized effects together, so the two predictors agree to
  ///        rounding.
  struct RidgeMoveCheck {
    std::vector<double> before, after;      ///< the position before and after
    std::vector<double> etaBefore, etaAfter;
  };

  /// \brief The test surface of the ridge move (stan4bart_ridge_move_check):
  ///        one ridgeMove() of a sampler placed at \p position, the generator
  ///        seeded with \p seed.
  static RidgeMoveCheck checkRidgeMove(SEXP dataExpr, const double* position, unsigned int seed);

 private:
  struct Impl;
  Impl* impl_;
};

}  // namespace stan4bart

#endif  // WALNUTS_SAMPLER_HPP
