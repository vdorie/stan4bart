/// \file logdensity_export.cpp
/// \brief Internal .Call gate surface for the WALNUTS parametric target.
///
/// Internal entries, registered under the names below with the prefix C_, each
/// taking the marshaled data list (the same named list the sampler consumes):
///   stan4bart_logdensity_grad(data, par) -> list(value, gradient)
///       evaluates the hand-written ParametricModel functor at an
///       unconstrained position; the finite-difference correctness gate.
///   stan4bart_stored_row(data, par, save_raw) -> list(row, fixed, aux)
///       the row a stored draw at an unconstrained position holds, by name,
///       without the raw rows or with them, and X beta and the residual sd as
///       the Gibbs loop reads them back from it (aux NULL for a binary
///       response); test-only.
///   stan4bart_initial_position(data, seed, init_r) -> numeric
///       the sampler's initial position for a chain seed; init_r must be at
///       least zero.
///   stan4bart_unit_metric_step(data, par) -> numeric
///       the step the first warmup transition takes from an unconstrained
///       position (walnutpie::detail::unit_metric_step); test-only.
///   stan4bart_level_factor(data, par, d) -> list
///       each level-direction block's factor on its level at an
///       unconstrained position (ParametricModel::levelFactors), the
///       position with each such block's level lowered by its d, and the
///       linear predictor X beta + Z b at both; test-only.
///   stan4bart_level_move_check(data, par, seed, shift) -> list
///       the sampler's level factor and move from an unconstrained position,
///       and one transition after it against a sampler built at the moved
///       position (WalnutsSampler::checkLevelMove); test-only.
///   stan4bart_ridge_move_check(data, par, seed) -> list
///       the position and the linear predictor X beta + Z b before and after
///       one ridge move (WalnutsSampler::checkRidgeMove); test-only.
///   stan4bart_coef_move_check(data, par, seed, other) -> list
///       the position after one draw of the coefficients given their scales,
///       and back, from an unconstrained position, and one transition after it
///       against a sampler built at the moved position
///       (WalnutsSampler::checkCoefficientMove); other NULL or the same data
///       list with another offset, response and weights, which the sampler is
///       given after a first draw; test-only.
///   stan4bart_normal_above(lower, n, seed) -> numeric
///       n draws of a standard normal given that it is above a finite lower
///       (NormalAbove), from a generator seeded as a chain's; test-only.
/// None is exported or carries a man page. The former Stan log_prob
/// cross-check oracle went with the deleted Stan model.

#include <ext/Rinternals.h>

#include <cstdio>
#include <cstring>
#include <exception>
#include <optional>
#include <random>
#include <string>
#include <vector>

#include <walnutpie/util.hpp>

#include "normal_above.hpp"
#include "parametric_model.hpp"
#include "parametric_model_io.hpp"    // buildParametricModel, seedChainRng (shared with walnuts_sampler.cpp)
#include "walnuts_sampler.hpp"

namespace {

/// A refusal held until the entry's C++ objects are destroyed: Rf_error does
/// not unwind C++ frames, so raising it while a model is alive leaks the model.
using Refusal = char[96];

/// Copies the unconstrained position \p parExpr into \p par when it is a
/// double vector of the model's dimension \p dim; otherwise writes the
/// refusal into \p refusal and returns false.
bool readPosition(SEXP parExpr, int dim, Eigen::VectorXd& par, Refusal& refusal) {
  if (TYPEOF(parExpr) != REALSXP) {
    std::snprintf(refusal, sizeof(refusal), "par must be a double vector");
    return false;
  }
  const R_xlen_t np = XLENGTH(parExpr);
  if (np != dim) {
    std::snprintf(refusal, sizeof(refusal), "par length %lld does not match model dimension %d",
                  static_cast<long long>(np), dim);
    return false;
  }
  par = Eigen::Map<const Eigen::VectorXd>(REAL(parExpr), dim);
  return true;
}

/// A new real vector holding \p values, unprotected.
SEXP realVector(const double* values, std::size_t length) {
  SEXP result = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(length));
  if (length > 0) std::memcpy(REAL(result), values, length * sizeof(double));
  return result;
}

/// Names the elements of \p list, of length \p length, by \p names.
void setNames(SEXP list, const char* const* names, int length) {
  SEXP namesExpr = PROTECT(Rf_allocVector(STRSXP, length));
  for (int i = 0; i < length; ++i) SET_STRING_ELT(namesExpr, i, Rf_mkChar(names[i]));
  Rf_setAttrib(list, R_NamesSymbol, namesExpr);
  UNPROTECT(1);
}

/// Puts the four parts of \p check into \p list from element \p first on.
void setTransition(SEXP list, int first, const stan4bart::WalnutsSampler::TransitionCheck& check) {
  SET_VECTOR_ELT(list, first, realVector(check.next.data(), check.next.size()));
  SET_VECTOR_ELT(list, first + 1, Rf_ScalarReal(check.nextLogDensity));
  SET_VECTOR_ELT(list, first + 2, realVector(check.reference.data(), check.reference.size()));
  SET_VECTOR_ELT(list, first + 3, Rf_ScalarReal(check.referenceLogDensity));
}

/// The linear predictor X beta + Z b at an unconstrained position.
std::vector<double> linearPredictor(const stan4bart::ParametricModel& pm, const Eigen::VectorXd& par) {
  std::vector<double> constrained(static_cast<size_t>(pm.constrainedDim()));
  std::vector<double> result(static_cast<size_t>(pm.N));
  double value = 0.0;
  Eigen::VectorXd grad(pm.dim());
  pm.eval(par, value, grad, constrained.data());
  pm.parametricMean(constrained.data(), result.data(), true, true);
  return result;
}

}  // namespace

extern "C" {

SEXP stan4bart_logdensity_grad(SEXP dataExpr, SEXP parExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal)) {
      double value = 0.0;
      Eigen::VectorXd grad(pm.dim());
      pm(par, value, grad);

      SEXP valueExpr = PROTECT(Rf_ScalarReal(value));
      SEXP gradExpr = PROTECT(Rf_allocVector(REALSXP, pm.dim()));
      for (int i = 0; i < pm.dim(); ++i) REAL(gradExpr)[i] = grad(i);

      out = PROTECT(Rf_allocVector(VECSXP, 2));
      SET_VECTOR_ELT(out, 0, valueExpr);
      SET_VECTOR_ELT(out, 1, gradExpr);
      SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
      SET_STRING_ELT(nms, 0, Rf_mkChar("value"));
      SET_STRING_ELT(nms, 1, Rf_mkChar("gradient"));
      Rf_setAttrib(out, R_NamesSymbol, nms);
      UNPROTECT(4);
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_stored_row(SEXP dataExpr, SEXP parExpr, SEXP saveRawExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    pm.save_raw = Rf_asLogical(saveRawExpr) == TRUE;
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal)) {
      std::vector<double> row(static_cast<size_t>(pm.constrainedDim()));
      std::vector<double> fixed(static_cast<size_t>(pm.N));
      double value = 0.0;
      Eigen::VectorXd grad(pm.dim());
      pm.eval(par, value, grad, row.data());
      pm.parametricMean(row.data(), fixed.data(), true, false);

      std::vector<const char*> rowNames;
      const std::vector<std::string> parameters = pm.constrainedParamNames();
      for (const std::string& name : parameters) rowNames.push_back(name.c_str());

      const char* const names[] = {"row", "fixed", "aux"};
      out = PROTECT(Rf_allocVector(VECSXP, 3));
      SET_VECTOR_ELT(out, 0, realVector(row.data(), row.size()));
      setNames(VECTOR_ELT(out, 0), rowNames.data(), static_cast<int>(rowNames.size()));
      SET_VECTOR_ELT(out, 1, realVector(fixed.data(), fixed.size()));
      if (!pm.is_binary()) SET_VECTOR_ELT(out, 2, Rf_ScalarReal(pm.getAux(row.data())));
      setNames(out, names, 3);
      UNPROTECT(1);
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_initial_position(SEXP dataExpr, SEXP seedExpr, SEXP radiusExpr) {
  const double init_radius = Rf_asReal(radiusExpr);
  if (!(init_radius >= 0.0)) Rf_error("init_r must be at least zero");

  stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);

  // the chain's seeding is shared, so this is the start WalnutsSampler draws
  std::mt19937_64 rng;
  stan4bart::seedChainRng(rng, static_cast<unsigned int>(Rf_asInteger(seedExpr)));
  const Eigen::VectorXd position = pm.initialPosition(rng, init_radius);

  SEXP out = PROTECT(Rf_allocVector(REALSXP, pm.dim()));
  for (int i = 0; i < pm.dim(); ++i) REAL(out)[i] = position[i];
  UNPROTECT(1);
  return out;
}

SEXP stan4bart_unit_metric_step(SEXP dataExpr, SEXP parExpr) {
  Refusal refusal = "";
  double step = 0.0;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal))
      step = walnutpie::detail::unit_metric_step(pm, par);
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return Rf_ScalarReal(step);
}

SEXP stan4bart_level_factor(SEXP dataExpr, SEXP parExpr, SEXP dExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal)) {
      std::vector<stan4bart::ParametricModel::LevelBlock> factors;
      pm.levelFactors(par, factors);
      const std::size_t numBlocks = factors.size();
      if (TYPEOF(dExpr) != REALSXP || static_cast<std::size_t>(XLENGTH(dExpr)) != numBlocks) {
        std::snprintf(refusal, sizeof(refusal), "d must be a double vector of length %zu",
                      numBlocks);
      } else {
        Eigen::VectorXd moved = par;
        pm.lowerLevels(moved, factors, REAL(dExpr));
        const std::vector<double> mean = linearPredictor(pm, par);
        const std::vector<double> movedMean = linearPredictor(pm, moved);

        const char* const names[] = {"block", "w", "omega", "a", "moved", "mean", "moved_mean"};
        out = PROTECT(Rf_allocVector(VECSXP, 7));
        SEXP blockExpr = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(numBlocks));
        SET_VECTOR_ELT(out, 0, blockExpr);
        SEXP wExpr = Rf_allocVector(VECSXP, static_cast<R_xlen_t>(numBlocks));
        SET_VECTOR_ELT(out, 1, wExpr);
        SEXP omegaExpr = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numBlocks));
        SET_VECTOR_ELT(out, 2, omegaExpr);
        SEXP aExpr = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(numBlocks));
        SET_VECTOR_ELT(out, 3, aExpr);
        for (std::size_t g = 0; g < numBlocks; ++g) {
          INTEGER(blockExpr)[g] = factors[g].block + 1;
          SET_VECTOR_ELT(wExpr, static_cast<R_xlen_t>(g),
                         realVector(factors[g].w.data(), static_cast<std::size_t>(factors[g].w.size())));
          REAL(omegaExpr)[g] = factors[g].omega;
          REAL(aExpr)[g] = factors[g].a;
        }
        SET_VECTOR_ELT(out, 4, realVector(moved.data(), static_cast<std::size_t>(moved.size())));
        SET_VECTOR_ELT(out, 5, realVector(mean.data(), mean.size()));
        SET_VECTOR_ELT(out, 6, realVector(movedMean.data(), movedMean.size()));
        setNames(out, names, 7);
        UNPROTECT(1);
      }
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_level_move_check(SEXP dataExpr, SEXP parExpr, SEXP seedExpr, SEXP shiftExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal)) {
      try {
        const stan4bart::WalnutsSampler::LevelMoveCheck check =
          stan4bart::WalnutsSampler::checkLevelMove(
            dataExpr, par.data(), static_cast<unsigned int>(Rf_asInteger(seedExpr)),
            Rf_asReal(shiftExpr));
        const char* const names[] = {"precision", "location", "split", "moved", "next",
                                     "next_log_density", "reference", "reference_log_density"};
        out = PROTECT(Rf_allocVector(VECSXP, 8));
        SET_VECTOR_ELT(out, 0, Rf_ScalarReal(check.precision));
        SET_VECTOR_ELT(out, 1, Rf_ScalarReal(check.location));
        SET_VECTOR_ELT(out, 2, realVector(check.split.data(), check.split.size()));
        SET_VECTOR_ELT(out, 3, realVector(check.moved.data(), check.moved.size()));
        setTransition(out, 4, check.transition);
        setNames(out, names, 8);
        UNPROTECT(1);
      } catch (const std::exception& e) {
        std::snprintf(refusal, sizeof(refusal), "%s", e.what());
      }
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_ridge_move_check(SEXP dataExpr, SEXP parExpr, SEXP seedExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    Eigen::VectorXd par;
    if (readPosition(parExpr, pm.dim(), par, refusal)) {
      try {
        const stan4bart::WalnutsSampler::RidgeMoveCheck check =
          stan4bart::WalnutsSampler::checkRidgeMove(
            dataExpr, par.data(), static_cast<unsigned int>(Rf_asInteger(seedExpr)));
        const char* const names[] = {"before", "after", "eta_before", "eta_after"};
        out = PROTECT(Rf_allocVector(VECSXP, 4));
        SET_VECTOR_ELT(out, 0, realVector(check.before.data(), check.before.size()));
        SET_VECTOR_ELT(out, 1, realVector(check.after.data(), check.after.size()));
        SET_VECTOR_ELT(out, 2, realVector(check.etaBefore.data(), check.etaBefore.size()));
        SET_VECTOR_ELT(out, 3, realVector(check.etaAfter.data(), check.etaAfter.size()));
        setNames(out, names, 4);
        UNPROTECT(1);
      } catch (const std::exception& e) {
        std::snprintf(refusal, sizeof(refusal), "%s", e.what());
      }
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_coef_move_check(SEXP dataExpr, SEXP parExpr, SEXP seedExpr, SEXP otherExpr) {
  Refusal refusal = "";
  SEXP out = R_NilValue;
  {
    const stan4bart::ParametricModel pm = stan4bart::buildParametricModel(dataExpr);
    std::optional<stan4bart::ParametricModel> other;
    if (!Rf_isNull(otherExpr)) other = stan4bart::buildParametricModel(otherExpr);
    Eigen::VectorXd par;
    if (other && (other->N != pm.N || other->dim() != pm.dim() || other->has_weights != pm.has_weights)) {
      std::snprintf(refusal, sizeof(refusal), "the other data must have the shape of the first");
    } else if (readPosition(parExpr, pm.dim(), par, refusal)) {
      try {
        const stan4bart::WalnutsSampler::CoefficientMoveCheck check =
          stan4bart::WalnutsSampler::checkCoefficientMove(
            dataExpr, par.data(), static_cast<unsigned int>(Rf_asInteger(seedExpr)),
            other ? &*other : nullptr);
        const char* const names[] = {"moved", "next", "next_log_density", "reference",
                                     "reference_log_density"};
        out = PROTECT(Rf_allocVector(VECSXP, 5));
        SET_VECTOR_ELT(out, 0, realVector(check.moved.data(), check.moved.size()));
        setTransition(out, 1, check.transition);
        setNames(out, names, 5);
        UNPROTECT(1);
      } catch (const std::exception& e) {
        std::snprintf(refusal, sizeof(refusal), "%s", e.what());
      }
    }
  }
  if (refusal[0] != '\0') Rf_error("%s", refusal);
  return out;
}

SEXP stan4bart_normal_above(SEXP lowerExpr, SEXP nExpr, SEXP seedExpr) {
  const double lower = Rf_asReal(lowerExpr);
  const int n = Rf_asInteger(nExpr);
  if (!R_FINITE(lower)) Rf_error("lower must be finite");
  if (n == NA_INTEGER || n < 0) Rf_error("n must be a number of draws");
  std::mt19937_64 rng;
  stan4bart::seedChainRng(rng, static_cast<unsigned int>(Rf_asInteger(seedExpr)));
  stan4bart::NormalAbove normalAbove;
  SEXP out = Rf_allocVector(REALSXP, n);
  for (int i = 0; i < n; ++i) REAL(out)[i] = normalAbove(lower, rng);
  return out;
}

}  // extern "C"
