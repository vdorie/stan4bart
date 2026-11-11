#ifndef BART_UTIL_HPP
#define BART_UTIL_HPP

#include <cstddef>
#include <cstdint>

#include <ext/Rinternals.h>

namespace stan4bart {

  /// The addresses of one chain's result vectors for a phase, the vectors of
  /// an allocateBartResultsExpr list. They are read on the main thread, since
  /// REAL and INTEGER are R calls, and written through by the chain's draw
  /// callback on whatever thread owns the chain; the list's owner keeps it
  /// rooted for as long as they are used. test and k are NULL where the list
  /// carries no such vector.
  struct BartResultBuffers {
    double* sigma;
    double* train;
    double* test;
    double* k;
    /// an R integer vector, which holds the engine's 32-bit unsigned counts
    /// bit for bit: a split count never approaches 2^31
    std::uint32_t* varcount;
  };

  /// The buffers of resultsExpr, an allocateBartResultsExpr list.
  BartResultBuffers bartResultBuffers(SEXP resultsExpr);

  /// One chain's named list of (sigma, train, test, varcount[, k]) for
  /// numSamples draws, a column a draw, unprotected on return. test is NULL
  /// without test observations.
  SEXP allocateBartResultsExpr(std::size_t numObservations,
                               std::size_t numPredictors,
                               std::size_t numTestObservations,
                               std::size_t numSamples, bool kIsSampled);
}

#endif // BART_UTIL_HPP
