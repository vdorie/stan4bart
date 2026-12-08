/// \file logdensity_export.cpp
/// \brief Internal .Call gate surface for the WALNUTS parametric target.
///
/// Three entries, registered as C_stan4bart_logdensity_grad,
/// C_stan4bart_initial_position and C_stan4bart_unit_metric_step, each taking
/// the marshaled data list (the same named list the sampler consumes):
///   stan4bart_logdensity_grad(data, par) -> list(value, gradient)
///       evaluates the hand-written ParametricModel functor at an
///       unconstrained position; the finite-difference correctness gate.
///   stan4bart_initial_position(data, seed, init_r) -> numeric
///       the sampler's initial position for a chain seed; init_r must be at
///       least zero.
///   stan4bart_unit_metric_step(data, par) -> numeric
///       the step the first warmup transition takes from an unconstrained
///       position (walnutpie::detail::unit_metric_step); test-only.
/// None is exported or carries a man page. The former Stan log_prob
/// cross-check oracle went with the deleted Stan model.

#include <ext/Rinternals.h>

#include <cstdio>
#include <random>

#include <walnutpie/util.hpp>

#include "parametric_model.hpp"
#include "parametric_model_io.hpp"    // buildParametricModel, seedChainRng (shared with walnuts_sampler.cpp)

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

}  // extern "C"
