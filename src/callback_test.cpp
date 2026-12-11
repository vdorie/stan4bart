/// \file callback_test.cpp
/// Compiled callbacks for stan4bart's own tests, built through callback.h as
/// a user's are, so that no test compiles code.

#include <ext/Rinternals.h>

#include <algorithm> // min
#include <cstdio> // snprintf
#include <cstring> // strcmp, strlen
#include <limits> // quiet_NaN
#include <stdexcept> // runtime_error

#include <stan4bart/callback.h>

namespace {
  /// What the copy callback's context points to.
  const double contextValue = 42.0;

  /// The chain and fit iteration at which the failing callbacks fail.
  const std::size_t failureChain = 2;
  const std::size_t failureIteration = 10;

  /// Writes, while the result has room: the chain, the iteration, the warmup
  /// flag, the three lengths, the first and last training fits, the first
  /// test fit (NaN without test rows), the total length of the parameter
  /// names, the value the context points to (NaN without one), then the
  /// parameters. A longer result's rest is left unwritten.
  int copyDraw(void* context, const stan4bart_draw* draw, double* result,
               std::size_t resultLength) noexcept
  {
    const double notAvailable = std::numeric_limits<double>::quiet_NaN();
    std::size_t nameLength = 0;
    for (std::size_t i = 0; i < draw->numParameters; ++i)
      nameLength += std::strlen(draw->parameterNames[i]);
    const double values[] = {
      static_cast<double>(draw->chain),
      static_cast<double>(draw->iteration),
      STAN4BART_DRAW_HAS(draw, isWarmup) ? static_cast<double>(draw->isWarmup != 0) : notAvailable,
      static_cast<double>(draw->numObservations),
      static_cast<double>(draw->numTestObservations),
      static_cast<double>(draw->numParameters),
      draw->yhatTrain[0],
      draw->yhatTrain[draw->numObservations - 1],
      draw->yhatTest != NULL ? draw->yhatTest[0] : notAvailable,
      static_cast<double>(nameLength),
      context != NULL ? *static_cast<const double*>(context) : notAvailable
    };
    const std::size_t numValues = sizeof values / sizeof values[0];
    const std::size_t numWritten = std::min(resultLength, numValues + draw->numParameters);
    for (std::size_t i = 0; i < numWritten; ++i)
      result[i] = i < numValues ? values[i] : draw->parameters[i - numValues];
    return 0;
  }

  bool failsAt(const stan4bart_draw* draw)
  {
    return draw->chain == failureChain && draw->iteration == failureIteration;
  }

  /// copyDraw, returning 3, a value the header reserves, at the failure's
  /// chain and iteration.
  int returnAtFailure(void* context, const stan4bart_draw* draw, double* result,
                      std::size_t resultLength) noexcept
  {
    copyDraw(context, draw, result, resultLength);
    return failsAt(draw) ? 3 : 0;
  }

  /// copyDraw, returning -1, the header's failure, at the failure's chain and
  /// iteration.
  int failAtFailure(void* context, const stan4bart_draw* draw, double* result,
                    std::size_t resultLength) noexcept
  {
    copyDraw(context, draw, result, resultLength);
    return failsAt(draw) ? -1 : 0;
  }

  /// copyDraw, throwing at the failure's chain and iteration, as a callback
  /// that breaks the contract does.
  int throwAtFailure(void* context, const stan4bart_draw* draw, double* result,
                     std::size_t resultLength)
  {
    copyDraw(context, draw, result, resultLength);
    if (failsAt(draw)) throw std::runtime_error("a failure thrown for testing");
    return 0;
  }
}

/// The pointer to the test callback \p kindExpr names: "copy", with a
/// context; "return", "negative" and "throw", which fail; or "major", copy tagged with a
/// major one past this header's.
extern "C" SEXP stan4bart_testCallback(SEXP kindExpr)
{
  if (!Rf_isString(kindExpr) || XLENGTH(kindExpr) != 1)
    Rf_error("internal error: kind must be a string");
  const char* kind = CHAR(STRING_ELT(kindExpr, 0));

  if (std::strcmp(kind, "copy") == 0) {
    SEXP context = PROTECT(R_MakeExternalPtr(const_cast<double*>(&contextValue), R_NilValue,
                                             R_NilValue));
    SEXP result = stan4bart_makeCallbackPointer(copyDraw, context);
    UNPROTECT(1);
    return result;
  }
  if (std::strcmp(kind, "return") == 0)
    return stan4bart_makeCallbackPointer(returnAtFailure, R_NilValue);
  if (std::strcmp(kind, "negative") == 0)
    return stan4bart_makeCallbackPointer(failAtFailure, R_NilValue);
  if (std::strcmp(kind, "throw") == 0)
    return stan4bart_makeCallbackPointer(throwAtFailure, R_NilValue);
  if (std::strcmp(kind, "major") == 0) {
    char tag[64];
    std::snprintf(tag, sizeof tag, "%s%d", STAN4BART_CALLBACK_TAG_PREFIX,
                  STAN4BART_CALLBACK_MAJOR + 1);
    return R_MakeExternalPtrFn(reinterpret_cast<DL_FUNC>(reinterpret_cast<void (*)()>(&copyDraw)),
                               Rf_install(tag), R_NilValue);
  }
  Rf_error("internal error: no test callback '%s'", kind);
  return R_NilValue; // not reached
}
