/// \file walnuts_sampler.cpp
/// \brief WALNUTS wiring for the parametric conditional, plus
///        the shared ParametricModel builder consumed by the gradient gate.

#include "walnuts_sampler.hpp"
#include "parametric_model_io.hpp"
#include "coefficient_draw.hpp"
#include "normal_above.hpp"
#include "slice_draw.hpp"

#include <algorithm> // all_of
#include <cassert>   // assert
#include <cmath>     // exp, log, sqrt, isfinite, fabs
#include <cstring>   // memcpy
#include <exception>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

// The WALNUTS + Eigen headers trip warnings we neither own nor can fix; silence
// them just around these includes (pattern from bairrtt_types.h / stan4bart's
// interruptable_sampler.hpp).
#if (defined(__clang__) && (__clang_major__ > 3 || (__clang_major__ == 3 && __clang_minor__ >= 7))) || \
    (defined(__GNUC__) && (__GNUC__ > 4 || (__GNUC__ == 4 && __GNUC_MINOR__ >= 6)))
#  define S4B_WALNUTS_SUPPRESS_DIAGNOSTIC 1
#endif

#define EIGEN_PERMANENTLY_DISABLE_STUPID_WARNINGS 1
#ifdef S4B_WALNUTS_SUPPRESS_DIAGNOSTIC
#  ifdef __clang__
#    pragma clang diagnostic push
#    pragma clang diagnostic ignored "-Wunknown-pragmas"
#    pragma clang diagnostic ignored "-Wunused-variable"
#    pragma clang diagnostic ignored "-Wunused-parameter"
#    pragma clang diagnostic ignored "-Wsign-compare"
#    pragma clang diagnostic ignored "-Wignored-qualifiers"
#    pragma clang diagnostic ignored "-Wshorten-64-to-32"
#  else
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wunknown-pragmas"
#    pragma GCC diagnostic ignored "-Wunused-variable"
#    pragma GCC diagnostic ignored "-Wunused-parameter"
#    pragma GCC diagnostic ignored "-Wsign-compare"
#    pragma GCC diagnostic ignored "-Wignored-qualifiers"
#  endif
#endif

#include <walnutpie/adaptive_walnuts.hpp>
#include <walnutpie/config.hpp>
#include <walnutpie/walnuts.hpp>

#ifdef S4B_WALNUTS_SUPPRESS_DIAGNOSTIC
#  ifdef __clang__
#    pragma clang diagnostic pop
#  else
#    pragma GCC diagnostic pop
#  endif
#endif

namespace stan4bart {

// ---- shared ParametricModel builder ---------------------------------------
// Reads the marshaled Stan data list (a named R list, the same one
// continuous_model consumes) and replicates init.cpp's transformed-data
// derivations (len_z_T, len_rho).

namespace {

typedef Eigen::Matrix<double, Eigen::Dynamic, 1> vector_d;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> matrix_d;

SEXP getElt(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  if (Rf_isNull(names)) Rf_error("stan data list has no names");
  R_xlen_t n = XLENGTH(list);
  for (R_xlen_t i = 0; i < n; ++i)
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
  Rf_error("stan data field '%s' missing", name);
  return R_NilValue;  // unreachable
}

int getIntElt(SEXP list, const char* name) {
  SEXP e = getElt(list, name);
  if (TYPEOF(e) == INTSXP) return INTEGER(e)[0];
  if (TYPEOF(e) == REALSXP) return static_cast<int>(REAL(e)[0]);
  Rf_error("stan data field '%s' not scalar-numeric", name);
  return 0;
}

double getDoubleElt(SEXP list, const char* name) {
  SEXP e = getElt(list, name);
  if (TYPEOF(e) == REALSXP) return REAL(e)[0];
  if (TYPEOF(e) == INTSXP) return static_cast<double>(INTEGER(e)[0]);
  Rf_error("stan data field '%s' not scalar-numeric", name);
  return 0.0;
}

vector_d getEigenVec(SEXP list, const char* name) {
  SEXP e = getElt(list, name);
  R_xlen_t len = XLENGTH(e);
  vector_d out(len);
  if (TYPEOF(e) == REALSXP)      for (R_xlen_t i = 0; i < len; ++i) out(i) = REAL(e)[i];
  else if (TYPEOF(e) == INTSXP)  for (R_xlen_t i = 0; i < len; ++i) out(i) = INTEGER(e)[i];
  else Rf_error("stan data field '%s' not numeric", name);
  return out;
}

std::vector<double> getDoubleVec(SEXP list, const char* name) {
  const vector_d values = getEigenVec(list, name);
  return std::vector<double>(values.data(), values.data() + values.size());
}

std::vector<int> getIntVec(SEXP list, const char* name) {
  SEXP e = getElt(list, name);
  R_xlen_t len = XLENGTH(e);
  std::vector<int> out(len);
  if (TYPEOF(e) == INTSXP)       for (R_xlen_t i = 0; i < len; ++i) out[i] = INTEGER(e)[i];
  else if (TYPEOF(e) == REALSXP) for (R_xlen_t i = 0; i < len; ++i) out[i] = static_cast<int>(REAL(e)[i]);
  else Rf_error("stan data field '%s' not integer", name);
  return out;
}

matrix_d getEigenMat(SEXP list, const char* name) {
  SEXP e = getElt(list, name);
  SEXP dims = Rf_getAttrib(e, R_DimSymbol);
  if (Rf_isNull(dims) || XLENGTH(dims) != 2) Rf_error("stan data field '%s' not a matrix", name);
  int nr = INTEGER(dims)[0], nc = INTEGER(dims)[1];
  matrix_d out(nr, nc);
  R_xlen_t off = 0;
  for (int c = 0; c < nc; ++c) for (int r = 0; r < nr; ++r) out(r, c) = REAL(e)[off++];
  return out;
}

}  // namespace

ParametricModel buildParametricModel(SEXP dataExpr) {
  ParametricModel pm;

  pm.N = getIntElt(dataExpr, "N");
  pm.K = getIntElt(dataExpr, "K");
  pm.t = getIntElt(dataExpr, "t");
  pm.q = getIntElt(dataExpr, "q");
  if (!responseLinkFromCode(getIntElt(dataExpr, "link"), pm.link))
    Rf_error("stan data field 'link' must be 0, 1 or 2");

  pm.X = getEigenMat(dataExpr, "X");
  pm.y_ = getEigenVec(dataExpr, "y");
  pm.offset_ = getEigenVec(dataExpr, "offset_");
  if (getIntElt(dataExpr, "has_weights") != 0) {
    const vector_d weights = getEigenVec(dataExpr, "weights");
    if (weights.size() != pm.N) Rf_error("stan data field 'weights' must hold one value per row");
    pm.setWeights(weights.data());
  } else {
    pm.setWeights(nullptr);
  }

  pm.prior_dist  = static_cast<CoefPrior>(getIntElt(dataExpr, "prior_dist"));
  pm.prior_scale = getEigenVec(dataExpr, "prior_scale");
  pm.prior_mean  = getEigenVec(dataExpr, "prior_mean");
  pm.prior_df    = getEigenVec(dataExpr, "prior_df");
  pm.coef_coordinate_scale = getEigenVec(dataExpr, "coef_coordinate_scale");
  if (pm.prior_scale.size() != pm.K || pm.prior_mean.size() != pm.K ||
      pm.prior_df.size() != pm.K || pm.coef_coordinate_scale.size() != pm.K)
    Rf_error("stan data fields 'prior_scale', 'prior_mean', 'prior_df' and "
             "'coef_coordinate_scale' must each hold one value per coefficient");
  if (pm.isHorseshoe()) {
    pm.global_prior_df    = getDoubleElt(dataExpr, "global_prior_df");
    pm.global_prior_scale = getDoubleElt(dataExpr, "global_prior_scale");
    pm.slab_df            = getDoubleElt(dataExpr, "slab_df");
    pm.slab_scale         = getDoubleElt(dataExpr, "slab_scale");
    if (pm.prior_dist == CoefPrior::hs_plus) {
      pm.prior_df2 = getEigenVec(dataExpr, "prior_df2");
      if (pm.prior_df2.size() != pm.K) Rf_error("stan data field 'prior_df2' must hold one value per coefficient");
    }
  } else if (pm.prior_dist == CoefPrior::product_normal) {
    pm.num_normals = getIntVec(dataExpr, "num_normals");
  }

  if (!pm.is_binary()) {
    pm.prior_dist_for_aux  = getIntElt(dataExpr, "prior_dist_for_aux");
    pm.prior_scale_for_aux = getDoubleElt(dataExpr, "prior_scale_for_aux");
    pm.prior_mean_for_aux  = getDoubleElt(dataExpr, "prior_mean_for_aux");
    pm.prior_df_for_aux    = getDoubleElt(dataExpr, "prior_df_for_aux");
  }

  pm.p = getIntVec(dataExpr, "p");
  pm.l = getIntVec(dataExpr, "l");
  // every size below is worked out from these: a block of no column would make
  // them negative
  const auto isCount = [](int x) { return x >= 1; };
  if (pm.t < 0 || pm.p.size() != static_cast<size_t>(pm.t) || pm.l.size() != static_cast<size_t>(pm.t) ||
      !std::all_of(pm.p.begin(), pm.p.end(), isCount) || !std::all_of(pm.l.begin(), pm.l.end(), isCount))
    Rf_error("stan data fields 'p' and 'l' must each hold one positive count per block");
  pm.len_theta_L       = getIntElt(dataExpr, "len_theta_L");
  pm.len_concentration = getIntElt(dataExpr, "len_concentration");
  if (pm.t > 0) {
    pm.re_scale  = getEigenVec(dataExpr, "scale");
    pm.tau_shape = getEigenVec(dataExpr, "shape");
    pm.regularization = getDoubleVec(dataExpr, "regularization");
    pm.delta = getDoubleVec(dataExpr, "concentration");
    // finalize() and eval() walk the last two block after block, past the
    // blocks of one column
    size_t numWide = 0, numWideColumns = 0;
    for (int p_i : pm.p) if (p_i > 1) { ++numWide; numWideColumns += static_cast<size_t>(p_i); }
    if (pm.re_scale.size() != pm.t || pm.tau_shape.size() != pm.t ||
        pm.regularization.size() != numWide || pm.delta.size() != numWideColumns ||
        pm.len_concentration != static_cast<int>(numWideColumns))
      Rf_error("stan data fields 'scale' and 'shape' must hold one value per block, 'regularization' one "
               "per block of several columns and 'concentration' one per column of those");

    // the blocks' p_i x p_i maps, column-major, one after another
    const vector_d maps = getEigenVec(dataExpr, "effect_map");
    Eigen::Index numMapped = 0;
    for (int p_i : pm.p) numMapped += static_cast<Eigen::Index>(p_i) * p_i;
    if (maps.size() != numMapped)
      Rf_error("stan data field 'effect_map' must hold one square matrix per block");
    pm.effect_map.reserve(pm.p.size());
    const double* map = maps.data();
    for (int p_i : pm.p) {
      pm.effect_map.emplace_back(Eigen::Map<const matrix_d>(map, p_i, p_i));
      map += static_cast<Eigen::Index>(p_i) * p_i;
    }
  }

  // transformed-data derivations (init.cpp:157-182)
  int len_var_group = 0;
  for (int i = 0; i < pm.t; ++i) len_var_group += pm.p[i];
  pm.len_rho = len_var_group - pm.t;

  pm.len_z_T = 0;
  for (int i = 0; i < pm.t; ++i)
    for (int j = 2; j < pm.p[i]; ++j) pm.len_z_T += pm.p[i] - 1;

  pm.Zw = getEigenVec(dataExpr, "w");
  pm.Zv = getIntVec(dataExpr, "v");
  pm.Zu = getIntVec(dataExpr, "u");
  pm.has_level_direction = getIntVec(dataExpr, "has_level_direction");
  pm.level_direction = getEigenVec(dataExpr, "level_direction");
  if (pm.has_level_direction.size() != static_cast<size_t>(pm.t) ||
      pm.level_direction.size() != len_var_group)
    Rf_error("stan data fields 'has_level_direction' and 'level_direction' must hold one value "
             "per block and one per block coefficient");

  pm.finalize();
  return pm;
}

// ---- the WALNUTS sampler ----------------------------------------------------

// Minimal ChainHandler (bairrtt's LatestDraw): captures the most recent draw
// and the latest tuning out of WALNUTS. On_sample fires per post-warmup draw;
// on_warmup per warmup draw; on_warmup_complete at freeze().
namespace {
struct LatestDraw {
  Eigen::VectorXd position;
  double lp = 0.0;
  double step_size = 0.0;
  Eigen::VectorXd inv_mass;
  bool density_failed = false;  ///< a log density was not finite since this was cleared
  void on_sample(const Eigen::VectorXd& p, double l) { position = p; lp = l; }
  void on_warmup(const Eigen::VectorXd& p, double l, double s, const Eigen::VectorXd& m) {
    position = p; lp = l; step_size = s; inv_mass = m;
  }
  void on_warmup_complete(double s, const Eigen::VectorXd& m) { step_size = s; inv_mass = m; }
  // Required by the SampleHandler concept. The vendored NoExceptLogpGrad
  // reports a thrown log density here and then returns -inf with a zero
  // gradient, which is the divergence the model's own domain_error already
  // means. This must not throw because the caller is noexcept.
  void on_logp_exception(const Eigen::VectorXd&, const std::exception&) noexcept { density_failed = true; }
};

using Adapter = walnutpie::AdaptiveWalnuts<ParametricModel, std::mt19937_64, LatestDraw>;
using Sampler = walnutpie::WalnutsSampler<ParametricModel, std::mt19937_64, LatestDraw>;

}  // namespace

struct WalnutsSampler::Impl {
  ParametricModel model;       // holds X, y_, offset_, ... ; refreshed in place
  LatestDraw handler;          // captures each draw / latest tuning
  std::mt19937_64 rng;
  Eigen::VectorXd position;
  Eigen::VectorXd grad;        // scratch for the per-draw re-emission
  double step_size = 0.1;

  // max_hamiltonian_error bounds the change in energy, the log joint density of
  // position and momentum, over one step of a trajectory. A step that changes
  // it by more is retried in halves, and where that cannot be undone from the
  // other end the trajectory stops there. The library's own 0.5 stops many
  // trajectories short; the package's default is 1. Any fixed bound leaves the
  // target invariant. A larger one lets coarser steps stand, so where the
  // target narrows sharply, as at large values of a group sd or in the tails
  // of a horseshoe prior, more proposals carry a large error and are not
  // taken: the chain enters such places less often and stays in them longer.
  const walnutpie::SamplingConfig sampling_cfg;

  std::optional<Adapter> adapter;   // live during warmup
  std::optional<Sampler> sampler;   // live after freeze()

  // WALNUTS caches the log density and its gradient at its current position
  // from one transition to the next. This package moves the target between
  // transitions - the BART fit becomes the parametric offset, and for probit
  // responses the latents become the response - so that cache goes stale on
  // every sweep and the next transition would score its initial state under
  // the previous sweep's target. Set here, cleared by one refresh at the top
  // of the next run(): one evaluation per sweep rather than one per
  // transition, so skip > 1 pays it once.
  bool logp_stale = false;

  // The tuning the frozen sampler was built with. WALNUTS holds its position
  // privately, so the ridge move's setter is a rebuild at the moved position,
  // and a rebuild has to restate every tuning value. Three are readable off
  // the sampler and two off this package's own SamplingConfig, but
  // min_micro_steps is estimated during warmup and freeze() drops the adapter
  // that holds it, so it must be captured before the adapter goes.
  Eigen::VectorXd frozen_inv_mass;
  double frozen_macro_time = 0.0;
  double frozen_max_error = 0.0;
  std::size_t frozen_max_nuts_depth = 0;
  std::size_t frozen_max_step_halvings = 0;
  std::size_t frozen_min_micro_steps = 0;

  // The level move's factors at the position levelFactor() last read, and
  // the shift's split across their blocks; sized on first use.
  std::vector<ParametricModel::LevelBlock> level_factors;
  std::vector<double> level_split;
  // Set by every move of the position between transitions: the next run()
  // places the frozen sampler there first, by one rebuild for all of them.
  bool rebuild_pending = false;

  // The draws of the coefficients and their scales, where the prior has them,
  // and the position before the last one, to which the rebuild goes back
  // should the density at the drawn position overflow.
  std::optional<CoefficientDraw> coefficient_draw;
  Eigen::VectorXd before_coefficients;
  bool coefficients_drawn = false;

  explicit Impl(double max_energy_error)
      : sampling_cfg(walnutpie::SamplingConfigBuilder()
                         .max_hamiltonian_error(max_energy_error)
                         .build()) {}

  // Places the frozen sampler at \c position. WALNUTS holds its position
  // privately, so the setter is a rebuild with the tuning captured at
  // freeze(). The base generator is held by reference and continues where it
  // was; the rebuilt sampler's own normal_distribution is fresh, and it caches
  // a spare variate, so a sweep that rebuilds is not bitwise what a persistent
  // sampler would have drawn.
  // The constructor evaluates the log density and gradient at the position
  // under the live target, which is any refresh the sweep owed.
  void place() {
    handler.density_failed = false;
    sampler.emplace(rng, handler, model, position, frozen_inv_mass, frozen_macro_time,
                    frozen_max_nuts_depth, frozen_max_step_halvings, frozen_min_micro_steps,
                    frozen_max_error);
    logp_stale = false;
    rebuild_pending = false;
  }

  // The rebuild a move owes. A draw of the coefficients whose density no
  // double holds is taken back: that is not exact, but only a value beyond
  // about 1e308 leads there, and the fit would stop on it.
  void rebuild() {
    place();
    if (coefficients_drawn && handler.density_failed) {
      position = before_coefficients;
      place();
    }
    coefficients_drawn = false;
  }

  // One transition of the live sampler under the live target, its position
  // read back into \c position.
  void transition(bool isWarmup);
};

WalnutsSampler::WalnutsSampler(SEXP dataExpr, unsigned int random_seed,
                               double init_radius, int num_warmup,
                               double step_accept_rate_target,
                               double max_energy_error, bool save_raw)
    : impl_(new Impl(max_energy_error)) {
  impl_->model = buildParametricModel(dataExpr);
  impl_->model.save_raw = save_raw;
  if (CoefficientDraw::applies(impl_->model)) impl_->coefficient_draw.emplace(impl_->model);
  const int dim = impl_->model.dim();

  // Seed the WALNUTS rng from the per-chain seed exactly as Stan's was threaded
  // (control.stan$seed, drawn deterministically from the master seed), so
  // same seed -> identical draws (test-05-rng).
  seedChainRng(impl_->rng, random_seed);

  // Initial position: uniform(-init_radius, init_radius) per coordinate from
  // the seeded rng, mirroring Stan's init_r random start (also keeps z_T off
  // the onion's dot_self == 0 singularity), with the standardized group
  // effects then centered over their factor's levels, so every column of b
  // starts with mean zero at any drawn scale (ParametricModel::initialPosition).
  //
  // The mean of a factor's effects trades with the forest's overall level at
  // no change in the likelihood, and moves along that direction only slowly.
  // A uniform z_b times a random scale can start that mean tens of posterior
  // sds out; the forest takes up the opposite level, and once the residual sd
  // has tightened, some chains end warmup still displaced. Centering removes
  // the mean and keeps the spread. Starting z_b at zero would remove both, and
  // at b = 0 the likelihood says nothing about the effects' scale: in a fit
  // with varying slopes the scale then stayed far above its posterior for
  // about a hundred sweeps while the level drifted, more chains ending warmup
  // displaced than from the uniform start.
  impl_->position = impl_->model.initialPosition(impl_->rng, init_radius);
  impl_->grad.resize(dim);

  // step_accept_rate_target is the Adam acceptance-rate target (adapt_delta);
  // its 0.8 default matches WarmupConfigBuilder's own, so an unset adapt_delta
  // builds a bit-identical config to the historical fixed-target path.
  //
  // A start far from the posterior, such as coefficients init_r puts thousands
  // of standard errors out, faces a gradient too steep for the two-sided
  // energy bound, and its squared gradient swamps the mass estimate. The
  // first 30% of warmup, nutpie's early phase, takes the one-sided bound, and
  // there the mass estimate sees gradients clipped at 1e6, as nutpie's early
  // phase clips them: at a residual sd or group scale started far out, as a
  // large init_radius starts one, the squared gradient would collapse the
  // inverse mass and the chain would not move again. The mass and step size
  // estimates restart at 50, 100, 200, ... below half of warmup, so they are
  // frozen from the final window alone, as Stan's windows are.
  //
  // The first warmup transition runs as Stan's first does: under the unit
  // inverse mass, at the largest power-of-two step no greater than 1 that one
  // zero-momentum leapfrog from the start accepts at 0.8 or more. It is the
  // one transition whose target does not follow the start: the probit latents
  // and the BART offset it sees come from the initial fit, so a far start
  // that it leaves in place is then held there by latents drawn around it,
  // and drifts back over hundreds of sweeps. The gradient-seeded mass is
  // proportional to the start's distance, and under it, at the 0.1 step,
  // the first transition moved a coefficient started 30 prior scales out by
  // under 2% of the way back; Stan's step moves it about 60%. Binary fits
  // from init_r 30 (n 200) ended more than 4 standard errors off in 15 of 20
  // fits without it and 4 with it, against 6 under Stan's NUTS in 0.0-13.
  const std::size_t warmup_iter = num_warmup > 0 ? static_cast<std::size_t>(num_warmup) : 1;
  const walnutpie::WarmupConfig warmup_cfg =
      walnutpie::WarmupConfigBuilder()
          .min_max_iter(warmup_iter, warmup_iter)
          .step_accept_rate_target(step_accept_rate_target)
          .early_window(3 * warmup_iter / 10)
          .early_gradient_clip(1e6)
          .mass_matrix_switch_freq(50)
          .unit_first_transition(true)
          .build();

  // Row layout + names. By default only the two LIVE diagnostics (lp__ and
  // stepsize__) lead each row; save_raw restores the full Stan-identical
  // header (lp__, accept_stat__, then the five constant-zero placeholder
  // sampler rows) alongside the raw constrained block.
  if (save_raw) {
    sample_names = {"lp__", "accept_stat__"};
    sampler_names = {"stepsize__", "treedepth__", "n_leapfrog__", "divergent__", "energy__"};
  } else {
    sample_names = {"lp__"};
    sampler_names = {"stepsize__"};
  }
  constrained_param_names = impl_->model.constrainedParamNames();
  sample_writer_offset = sample_names.size() + sampler_names.size();
  num_pars = static_cast<int>(sample_writer_offset + constrained_param_names.size());
  sample_writer.num_pars = num_pars;
  {
    std::vector<std::string> all;
    all.reserve(static_cast<size_t>(num_pars));
    all.insert(all.end(), sample_names.begin(), sample_names.end());
    all.insert(all.end(), sampler_names.begin(), sampler_names.end());
    all.insert(all.end(), constrained_param_names.begin(), constrained_param_names.end());
    sample_writer.names = std::move(all);
  }

  // A target with no coordinates, as a binary fit has where the user's offset
  // replaces its whole parametric part, has one position and nothing to adapt.
  if (dim == 0) return;

  // Seed adaptation's initial mass from upstream's callable Nutpie heuristic
  // instead of the historical identity metric: mass = (1 - s)|grad| + s
  // (config.hpp InitConfigBuilder::masses, one gradient eval), evaluated at the
  // chain's initial unconstrained position. That position is the start above,
  // NOT zero: unconstrained zero is exactly the onion dot_self == 0
  // singularity (parametric_model.hpp make_theta_L, sf = sqrt(rho / D) with
  // D == 0) that the random start is chosen to avoid, so seeding at zero would
  // throw and fall back for every nc >= 3 block. The actual init point is
  // finite for every reachable model and stays reproducible (the draw is a
  // deterministic function of the chain seed). The smoothing s reuses
  // upstream's own mass additive-smoothing default
  // (WarmupConfig::mass_additive_smoothing, 1e-5) - the same
  // (1 - s)x + s interpolation the online mass estimator applies - so a
  // near-zero gradient coordinate keeps a positive floor rather than a
  // degenerate zero mass. mass_init_count (4) regularizes the mass estimate
  // toward this seed until the first restart, which reseeds it at the estimate
  // reached by then, lowered where the gradient there is steeper.
  //
  // Adam's initial STEP stays at the conservative 0.1 constant; upstream's step
  // probe (adapt_step_build) is deliberately NOT run. (The first transition's
  // unit-metric step, above, is its own: Adam neither starts from it nor sees
  // that transition's acceptance.) Probing against the
  // seeded mass at the construction-time target - conditioned on the initial
  // BART offset / probit latents, both far from where the Gibbs sweeps settle -
  // returns steps 2-4x Adam's equilibrium, an oversized start measured to lock
  // ~15% of binary-tier chains into a full-sampling-phase rejection state
  // (ess ~= 2; 5/32 chains across four seeds vs 0/32 unseeded, 0/24 with
  // mass-only). Adam recovers the step from 0.1 within tens of warmup
  // transitions, so the probe's upside is small and its tail risk is not.
  //
  // The seed's gradient eval runs HERE, at construction, before the first
  // warmup transition, so it folds into the warmup phase's
  // mean_leapfrog_warmup (evals_warmup counts it) and leaves the
  // sampling-phase mean_leapfrog clean (the eval counters assembled into
  // fit$adaptation by stan4bart_fit.R).
  //
  // Robust fallback: the model throws std::domain_error on a non-finite log
  // density or gradient (parametric_model.hpp), matching NoExceptLogpGrad's
  // divergence semantics. A poisoned seed eval falls back to the historical
  // identity mass rather than seeding from a non-finite value.
  //
  // The seed only moves the STARTING point of adaptation; the freeze ->
  // fixed-draws lifecycle is untouched.
  const double mass_smoothing = warmup_cfg.mass_additive_smoothing();
  std::optional<walnutpie::InitChainConfig> init;
  try {
    walnutpie::InitConfig seeded =
        walnutpie::InitConfigBuilder(1u, static_cast<std::size_t>(dim))
            .positions(impl_->position)
            .masses(impl_->model, mass_smoothing)   // one gradient eval
            .build();
    init.emplace(impl_->step_size, impl_->position, seeded.mass(0u));
  } catch (...) {
    init.emplace(impl_->step_size, impl_->position, Eigen::VectorXd::Ones(dim));
  }
  impl_->adapter.emplace(impl_->rng, impl_->handler, impl_->model, *init,
                         warmup_cfg, impl_->sampling_cfg);
}

WalnutsSampler::~WalnutsSampler() { delete impl_; }

void WalnutsSampler::Impl::transition(bool isWarmup) {
  if (rebuild_pending) {
    rebuild();
  } else if (logp_stale) {
    if (isWarmup)
      adapter->refresh_logp_grad();
    else
      sampler->refresh_logp_grad();
    logp_stale = false;
  }
  if (isWarmup)
    (*adapter)();   // one adapting transition
  else
    (*sampler)();   // one fixed-tuning transition
  position = handler.position;
}

void WalnutsSampler::run(bool isWarmup) {
  if (impl_->model.dim() > 0) impl_->transition(isWarmup);

  // Re-emit the constrained draw into the current writer row.
  double* row = sample_writer.x_curr;
  double logp = 0.0;
  impl_->model.eval(impl_->position, logp, impl_->grad, row + sample_writer_offset);
  if (impl_->model.save_raw) {
    row[0] = logp;                      // lp__
    row[1] = 1.0;                       // accept_stat__ (WALNUTS reports no analog)
    row[2] = impl_->handler.step_size;  // stepsize__
    row[3] = 0.0;                       // treedepth__
    row[4] = 0.0;                       // n_leapfrog__
    row[5] = 0.0;                       // divergent__ (WALNUTS delivers no divergences)
    row[6] = 0.0;                       // energy__
  } else {
    row[0] = logp;                      // lp__
    row[1] = impl_->handler.step_size;  // stepsize__
  }
}

/// \brief One slice draw of every random-effect block's scale along the curve
///        that holds the linear predictor fixed.
///
/// THE CURVE. Every block's Cholesky factor is homogeneous of degree one in
/// that block's own scale. In ParametricModel::eval the scale is
/// s_i = tau_i * re_scale_i * dispersion, and every entry of T_i is a multiple
/// of s_i: a scalar block is T = s_i; a correlated block has trace = nc s_i^2,
/// so sd_c = sqrt(pi_c * trace) = s_i sqrt(nc pi_c), and each onion entry is a
/// fixed function of rho, zeta and z_T times one sd. With b_level = A_i T_i
/// z_b_level, A_i the block's constant effect_map, the map
///
///     tau_i -> tau_i e^u,   z_b(block i) -> z_b(block i) e^-u
///
/// therefore leaves b, the linear predictor, and the likelihood exactly where
/// they were. That holds for every reachable block shape - several
/// random-effect terms (each block has its own tau and its own z_b segment,
/// and the moves are separate conditionals), correlated slopes under the decov
/// structure, and the binary families, whose likelihood (the logit one, or the
/// Gaussian one at the probit latents) reads the effects only through the
/// linear predictor too. re_scale and dispersion never enter the
/// conditional: they multiply tau_i and z_b in one product.
///
/// THE CONDITIONAL. Sample along the curve as a Gibbs step in the chart that
/// holds its invariant fixed. Write x = log tau_i (which IS the unconstrained
/// coordinate the sampler carries) and v = z_b(block i) in R^{q_i}, where
/// q_i = p_i * l_i counts every coordinate of every level of the block, not
/// the coordinates per level. Change variables (x, v) -> (x, w) with
/// w = e^x v = tau_i v, the quantity the curve preserves. The Jacobian of
/// v -> w at fixed x is e^{q_i x} times the identity, so the density in the new
/// chart carries a factor e^{-q_i x}. The only terms of eval()'s log density
/// that involve x or v are the standardized effects' N(0, 1) prior, tau's
/// Gamma(shape_i, 1) prior, and the log Jacobian of tau = e^x; the likelihood,
/// beta, rho, zeta, z_T and aux are all invariant. Collecting them,
///
///     log p(x | w, rest) = (shape_i - q_i) x - e^x - (A_i / 2) e^{-2x},
///     A_i = ||w||^2 = tau_i^2 ||z_b(block i)||^2,
///
/// with (shape_i - 1) x - e^x the Gamma prior, +x its Jacobian, -q_i x the
/// chart's, and the last term the N(0, 1) prior at v = e^{-x} w. A_i is
/// invariant along the curve, so it is computed once from the current state.
/// The second derivative is -e^x - 2 A_i e^{-2x} < 0, so the conditional is
/// log-concave on all of R with no condition on shape or on q_i, and a
/// stepping-out slice sampler draws it exactly: O(q_i) to form A_i, then a
/// handful of scalar evaluations and no gradient.
///
/// STATIONARITY. The move conditions on nothing the likelihood supplies, so it
/// leaves the parametric conditional invariant wherever in the sweep it is
/// applied. It runs at the top of the sweep, after the BART draw has set the
/// offset (and, for binary responses, the latent response) and before the
/// WALNUTS transitions, because that is where the log density and gradient
/// evaluation of the rebuild that follows is the one the stale cache already
/// owed.
void WalnutsSampler::ridgeMove() {
  Impl& impl = *impl_;
  const ParametricModel& model = impl.model;
  if (model.t == 0 || !impl.sampler) return;

  Eigen::VectorXd& theta = impl.position;

#ifndef NDEBUG
  // The move's whole claim is that the linear predictor does not see it. Check
  // it, at rounding: b = A_i T_i z_b(i) and the curve scales T_i by exactly the
  // factor it divides z_b(i) by, so the two products agree to a few ulps and
  // not bit for bit. NDEBUG-gated, so a shipped build pays nothing; a build
  // configured with -UNDEBUG runs it on every move of every fit.
  std::vector<double> dbg_constrained(static_cast<size_t>(model.constrainedDim()));
  std::vector<double> dbg_eta_before(static_cast<size_t>(model.N));
  {
    double dbg_logp = 0.0;
    Eigen::VectorXd dbg_grad(model.dim());
    model.eval(theta, dbg_logp, dbg_grad, dbg_constrained.data());
    model.parametricMean(dbg_constrained.data(), dbg_eta_before.data(), true, true);
  }
#endif

  bool moved = false;
  for (int i = 0; i < model.t; ++i) {
    const int q_i = model.p[i] * model.l[i];
    if (q_i <= 0) continue;
    double* z = theta.data() + model.off_z_b + model.b_off[i];

    double zz = 0.0;
    for (int j = 0; j < q_i; ++j) zz += z[j] * z[j];
    if (!(zz > 0.0)) continue;  // the curve degenerates at z_b == 0

    const double x0 = theta[model.off_tau + i];
    const double logA = 2.0 * x0 + std::log(zz);
    const double coef = model.tau_shape[i] - static_cast<double>(q_i);
    const auto logDensity = [coef, logA](double x) {
      return coef * x - std::exp(x) - 0.5 * std::exp(logA - 2.0 * x);
    };

    // -d^2/dx^2 = e^x + 2 A_i e^{-2x} is 2 q_i at the mode up to the scale's
    // own size, so a few posterior sds is a few over sqrt(q_i). The width is a
    // function of the block's geometry only: one that read the current
    // position would cost the draw its reversibility.
    const double width = 2.0 / std::sqrt(static_cast<double>(q_i));
    const double x1 = sliceDraw(logDensity, x0, width, impl.rng);
    if (x1 == x0) continue;

    theta[model.off_tau + i] = x1;
    const double shrink = std::exp(x0 - x1);
    for (int j = 0; j < q_i; ++j) z[j] *= shrink;
    moved = true;
  }
  if (!moved) return;

#ifndef NDEBUG
  {
    double dbg_logp = 0.0;
    Eigen::VectorXd dbg_grad(model.dim());
    std::vector<double> dbg_eta_after(static_cast<size_t>(model.N));
    model.eval(theta, dbg_logp, dbg_grad, dbg_constrained.data());
    model.parametricMean(dbg_constrained.data(), dbg_eta_after.data(), true, true);
    for (int i = 0; i < model.N; ++i) {
      const double a = dbg_eta_before[static_cast<size_t>(i)];
      const double b = dbg_eta_after[static_cast<size_t>(i)];
      assert(std::fabs(a - b) <= 1e-10 * (1.0 + std::fabs(a)) &&
             "ridgeMove: the move must leave the linear predictor at rounding");
    }
  }
#endif

  impl.rebuild_pending = true;
}

void WalnutsSampler::coefficientMove() {
  Impl& impl = *impl_;
  if (!impl.sampler || !impl.coefficient_draw) return;
  impl.before_coefficients = impl.position;
  (*impl.coefficient_draw)(impl.position, impl.rng);
  impl.coefficients_drawn = true;
  impl.rebuild_pending = true;
}

bool WalnutsSampler::levelFactor(double* precision, double* location) {
  Impl& impl = *impl_;
  const ParametricModel& model = impl.model;
  if (model.numLevelBlocks() == 0) return false;

  model.levelFactors(impl.position, impl.level_factors);
  double totalU = 0.0, totalA = 0.0;
  for (const ParametricModel::LevelBlock& factor : impl.level_factors) {
    if (!(factor.omega > 0.0) || !std::isfinite(factor.omega) || !std::isfinite(factor.a)) {
      *precision = *location = std::numeric_limits<double>::quiet_NaN();
      return true;
    }
    totalU += 1.0 / factor.omega;
    totalA += factor.a;
  }
  *precision = 1.0 / totalU;
  *location = totalA;
  return true;
}

void WalnutsSampler::levelShift(double shift) {
  Impl& impl = *impl_;
  ParametricModel& model = impl.model;

#ifndef NDEBUG
  // The linear predictor falls by the shift on every row and the offset rises
  // by it, so their sum holds to rounding.
  std::vector<double> dbg_constrained(static_cast<size_t>(model.constrainedDim()));
  std::vector<double> dbg_eta_before(static_cast<size_t>(model.N));
  {
    double dbg_logp = 0.0;
    Eigen::VectorXd dbg_grad(model.dim());
    model.eval(impl.position, dbg_logp, dbg_grad, dbg_constrained.data());
    model.parametricMean(dbg_constrained.data(), dbg_eta_before.data(), true, true);
    for (int i = 0; i < model.N; ++i) dbg_eta_before[static_cast<size_t>(i)] += model.offset_[i];
  }
#endif

  impl.level_split.resize(impl.level_factors.size());
  ParametricModel::splitLevel(impl.level_factors, shift, impl.rng, impl.level_split.data());
  model.lowerLevels(impl.position, impl.level_factors, impl.level_split.data());
  for (int i = 0; i < model.N; ++i) model.offset_[i] += shift;
  impl.rebuild_pending = true;

#ifndef NDEBUG
  {
    double dbg_logp = 0.0;
    Eigen::VectorXd dbg_grad(model.dim());
    std::vector<double> dbg_eta_after(static_cast<size_t>(model.N));
    model.eval(impl.position, dbg_logp, dbg_grad, dbg_constrained.data());
    model.parametricMean(dbg_constrained.data(), dbg_eta_after.data(), true, true);
    for (int i = 0; i < model.N; ++i) {
      const double a = dbg_eta_before[static_cast<size_t>(i)];
      const double b = dbg_eta_after[static_cast<size_t>(i)] + model.offset_[i];
      assert(std::fabs(a - b) <= 1e-10 * (1.0 + std::fabs(a)) &&
             "levelShift: the move must leave the linear predictor plus offset at rounding");
    }
  }
#endif
}

std::unique_ptr<WalnutsSampler> WalnutsSampler::makePlaced(SEXP dataExpr, const double* position,
                                                           unsigned int seed) {
  const int numWarmup = 1;
  const bool saveRaw = false;
  std::unique_ptr<WalnutsSampler> sampler(
      new WalnutsSampler(dataExpr, seed, StanControl::DEFAULT_INIT_RADIUS, numWarmup,
                         StanControl::DEFAULT_ADAPT_DELTA, StanControl::DEFAULT_MAX_ENERGY_ERROR,
                         saveRaw));
  sampler->sample_writer.resize(static_cast<size_t>(sampler->num_pars), 1);
  sampler->freeze();
  sampler->placeAt(position, seed);
  return sampler;
}

void WalnutsSampler::placeAt(const double* position, unsigned int seed) {
  seedChainRng(impl_->rng, seed);
  impl_->position = Eigen::Map<const Eigen::VectorXd>(position, impl_->model.dim());
  impl_->rebuild();
}

WalnutsSampler::TransitionCheck WalnutsSampler::checkTransition() {
  Impl& impl = *impl_;
  const int dim = impl.model.dim();
  std::mt19937_64 referenceRng(impl.rng);
  LatestDraw referenceHandler;
  Sampler reference(referenceRng, referenceHandler, impl.model, impl.position, impl.frozen_inv_mass,
                    impl.frozen_macro_time, impl.frozen_max_nuts_depth,
                    impl.frozen_max_step_halvings, impl.frozen_min_micro_steps,
                    impl.frozen_max_error);
  reference();

  TransitionCheck result;
  result.reference.assign(referenceHandler.position.data(), referenceHandler.position.data() + dim);
  result.referenceLogDensity = referenceHandler.lp;
  run(false);
  result.next.assign(impl.handler.position.data(), impl.handler.position.data() + dim);
  result.nextLogDensity = impl.handler.lp;
  return result;
}

WalnutsSampler::LevelMoveCheck WalnutsSampler::checkLevelMove(SEXP dataExpr, const double* position,
                                                              unsigned int seed, double shift) {
  const std::unique_ptr<WalnutsSampler> sampler = makePlaced(dataExpr, position, seed);
  const Impl& impl = *sampler->impl_;

  LevelMoveCheck result;
  if (!sampler->levelFactor(&result.precision, &result.location))
    throw std::invalid_argument("the model has no block with a level direction");
  sampler->levelShift(shift);
  result.split = impl.level_split;
  result.moved.assign(impl.position.data(), impl.position.data() + impl.position.size());
  result.transition = sampler->checkTransition();
  return result;
}

WalnutsSampler::RidgeMoveCheck WalnutsSampler::checkRidgeMove(SEXP dataExpr, const double* position,
                                                              unsigned int seed) {
  const std::unique_ptr<WalnutsSampler> sampler = makePlaced(dataExpr, position, seed);
  Impl& impl = *sampler->impl_;
  const int dim = impl.model.dim();

  const auto linearPredictor = [&impl, dim](std::vector<double>& eta) {
    std::vector<double> constrained(static_cast<size_t>(impl.model.constrainedDim()));
    double logp = 0.0;
    Eigen::VectorXd grad(dim);
    impl.model.eval(impl.position, logp, grad, constrained.data());
    eta.resize(static_cast<size_t>(impl.model.N));
    impl.model.parametricMean(constrained.data(), eta.data(), true, true);
  };

  RidgeMoveCheck result;
  result.before.assign(impl.position.data(), impl.position.data() + dim);
  linearPredictor(result.etaBefore);
  sampler->ridgeMove();
  result.after.assign(impl.position.data(), impl.position.data() + dim);
  linearPredictor(result.etaAfter);
  return result;
}

WalnutsSampler::CoefficientMoveCheck WalnutsSampler::checkCoefficientMove(
    SEXP dataExpr, const double* position, unsigned int seed, const ParametricModel* other) {
  const std::unique_ptr<WalnutsSampler> sampler = makePlaced(dataExpr, position, seed);
  const Impl& impl = *sampler->impl_;
  if (other != nullptr) {
    sampler->coefficientMove();
    sampler->setOffset(other->offset_.data());
    sampler->setResponse(other->y_.data());
    if (other->has_weights) sampler->setWeights(other->weights.data());
    sampler->placeAt(position, seed);
  }

  CoefficientMoveCheck result;
  sampler->coefficientMove();
  result.moved.assign(impl.position.data(), impl.position.data() + impl.position.size());
  result.transition = sampler->checkTransition();
  return result;
}

void WalnutsSampler::freeze() {
  if (!impl_->adapter) return;  // a target with no coordinates
  // Read before the handoff: sampler() drops the adapter's min-micro estimator
  // and WalnutsSampler exposes no getter for the value it was handed.
  impl_->frozen_min_micro_steps = impl_->adapter->min_micro_steps();
  impl_->sampler.emplace(impl_->adapter->sampler());  // AdaptiveWalnuts -> WalnutsSampler
  impl_->adapter.reset();
  impl_->frozen_inv_mass = impl_->sampler->inverse_mass_matrix_diagonal();
  impl_->frozen_macro_time = impl_->sampler->macro_time();
  impl_->frozen_max_error = impl_->sampler->max_error();
  impl_->frozen_max_nuts_depth = impl_->sampling_cfg.max_trajectory_doublings();
  impl_->frozen_max_step_halvings = impl_->sampling_cfg.max_step_halvings();
  // The frozen sampler's constructor evaluates the log density and gradient at
  // the handed-over position, so it starts from the live target.
  impl_->logp_stale = false;
}

void WalnutsSampler::getParametricMean(double* result) const {
  impl_->model.parametricMean(sample_writer.x_curr + sample_writer_offset, result, true, true);
}

double WalnutsSampler::getSigma() const {
  return impl_->model.getAux(sample_writer.x_curr + sample_writer_offset);
}

// The handler captured these at freeze() (AdaptiveWalnuts::sampler() fires
// on_warmup_complete with the frozen step size + diagonal inverse mass); valid
// only once disengageAdaptation has run.
double WalnutsSampler::getStepSize() const { return impl_->handler.step_size; }

int WalnutsSampler::getAdaptDim() const { return impl_->model.dim(); }

void WalnutsSampler::getInvMass(double* out) const {
  const Eigen::VectorXd& m = impl_->handler.inv_mass;
  const int n = impl_->model.dim();
  // m.size() == n after freeze(); the guard is purely defensive.
  for (int i = 0; i < n; ++i)
    out[i] = i < m.size() ? m[i] : 0.0;
}

long long WalnutsSampler::getEvalCount() const { return impl_->model.evalCount(); }

void WalnutsSampler::setOffset(const double* offset) {
  std::memcpy(impl_->model.offset_.data(), offset,
              static_cast<size_t>(impl_->model.N) * sizeof(double));
  impl_->logp_stale = true;
}

void WalnutsSampler::setResponse(const double* y) {
  std::memcpy(impl_->model.y_.data(), y,
              static_cast<size_t>(impl_->model.N) * sizeof(double));
  impl_->logp_stale = true;
}

void WalnutsSampler::drawLatents(const double* mean, const double* response) {
  ParametricModel& model = impl_->model;
  NormalAbove normalAbove;
  for (int i = 0; i < model.N; ++i) {
    const double eta = mean[i] + model.offset_[i];
    if (!std::isfinite(eta)) throw std::runtime_error("the parametric part drew a mean that is not finite");
    if (model.has_weights && model.weights[i] == 0.0) model.y_[i] = eta;
    else if (response[i] > 0.0) model.y_[i] = eta + normalAbove(-eta, impl_->rng);
    else model.y_[i] = eta - normalAbove(eta, impl_->rng);
  }
  impl_->logp_stale = true;
}

void WalnutsSampler::setWeights(const double* weights) {
  if (!impl_->model.has_weights)
    throw std::logic_error("internal error: weights set on a target built without them");
  impl_->model.setWeights(weights);
  impl_->logp_stale = true;
}

void WalnutsSampler::setVerbose(int /*level*/) {}

}  // namespace stan4bart
