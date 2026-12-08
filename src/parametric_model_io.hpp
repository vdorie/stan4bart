#ifndef PARAMETRIC_MODEL_IO_HPP
#define PARAMETRIC_MODEL_IO_HPP

/// \file parametric_model_io.hpp
/// \brief Build a ParametricModel from the marshaled Stan data list (the same
///        named list continuous_model consumes). Shared by the gradient gate
///        surface (logdensity_export.cpp) and the WALNUTS sampler wiring
///        (walnuts_sampler.cpp) so both derive len_z_T/len_rho/delta identically.

#include <ext/Rinternals.h>  // SEXP

#include <random>  // std::mt19937_64

#include "parametric_model.hpp"

namespace stan4bart {

ParametricModel buildParametricModel(SEXP dataExpr);

/// \brief Seeds a chain's parametric rng from its per-chain seed
///        (control.stan$seed, drawn from the master seed on the R side).
///
/// The sampler and the initial-position gate entry both seed through here, so
/// the entry returns the start the sampler draws for the same seed.
inline void seedChainRng(std::mt19937_64& rng, unsigned int random_seed) {
  rng.seed(static_cast<std::mt19937_64::result_type>(random_seed));
}

}  // namespace stan4bart

#endif  // PARAMETRIC_MODEL_IO_HPP
