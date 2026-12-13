/// \file callback_test.cpp
/// Compiled callbacks for stan4bart's own tests, built through callback.h as
/// a user's are, and pointers to them of each kind stan4bart's check of a
/// callback meets, so that no test compiles code.

#include <ext/Rinternals.h>

#include <algorithm> // min
#include <cstdio> // snprintf
#include <cstring> // memcpy, strcmp, strlen
#include <limits> // quiet_NaN
#include <stdexcept> // runtime_error

#include <stan4bart/callback.h>

namespace {
  /// What the copy callback's context points to.
  const double contextValue = 42.0;

  /// The chain and fit iteration, both from 0 in the draw, at which the
  /// failing callbacks fail: chain 2, iteration 10 as R's messages count.
  const std::size_t failureChain = 1;
  const std::size_t failureIteration = 9;

  /// Writes, while the result has room: the chain, the iteration, the warmup
  /// flag, the three lengths, the first and last training fits, the first
  /// test fit (NaN without test rows), the total length of the parameter
  /// names, the value the context points to (NaN without one), whether the
  /// result's structSize is this header's sizeof, then the parameters. A
  /// longer result's rest is left unwritten.
  int copyDraw(const stan4bart_draw& draw, stan4bart_draw_result& result) noexcept
  {
    const double notAvailable = std::numeric_limits<double>::quiet_NaN();
    std::size_t nameLength = 0;
    for (std::size_t i = 0; i < draw.numParameters; ++i)
      nameLength += std::strlen(draw.parameterNames[i]);
    const double values[] = {
      static_cast<double>(draw.chain),
      static_cast<double>(draw.iteration),
      STAN4BART_DRAW_HAS(&draw, isWarmup) ? static_cast<double>(draw.isWarmup != 0) : notAvailable,
      static_cast<double>(draw.numObservations),
      static_cast<double>(draw.numTestObservations),
      static_cast<double>(draw.numParameters),
      draw.yhatTrain[0],
      draw.yhatTrain[draw.numObservations - 1],
      draw.yhatTest != NULL ? draw.yhatTest[0] : notAvailable,
      static_cast<double>(nameLength),
      result.context != NULL ? *static_cast<const double*>(result.context) : notAvailable,
      static_cast<double>(result.structSize == sizeof(stan4bart_draw_result))
    };
    const std::size_t numValues = sizeof values / sizeof values[0];
    const std::size_t numWritten = std::min(result.length, numValues + draw.numParameters);
    for (std::size_t i = 0; i < numWritten; ++i)
      result.values[i] = i < numValues ? values[i] : draw.parameters[i - numValues];
    return 0;
  }

  bool failsAt(const stan4bart_draw& draw)
  {
    return draw.chain == failureChain && draw.iteration == failureIteration;
  }

  /// copyDraw, returning -1, the header's failure, at the failure's chain and
  /// iteration.
  int failAtFailure(const stan4bart_draw& draw, stan4bart_draw_result& result) noexcept
  {
    copyDraw(draw, result);
    return failsAt(draw) ? -1 : 0;
  }

  /// copyDraw, returning 3, a value the header reserves, at the failure's
  /// chain and iteration.
  int returnAtFailure(const stan4bart_draw& draw, stan4bart_draw_result& result) noexcept
  {
    copyDraw(draw, result);
    return failsAt(draw) ? 3 : 0;
  }

  /// copyDraw, throwing at the failure's chain and iteration, as a callback
  /// that breaks the contract does.
  int throwAtFailure(const stan4bart_draw& draw, stan4bart_draw_result& result)
  {
    copyDraw(draw, result);
    if (failsAt(draw)) throw std::runtime_error("a failure thrown for testing");
    return 0;
  }

  /// A pointer to copyDraw shaped as RcppXPtrUtils::cppXPtr() builds one: no
  /// tag, its address holding the function's, and the return type and
  /// arguments recorded as text, \p type and the \p numArguments of
  /// \p arguments. The function's address is held in R's memory.
  SEXP makeRecordedPointer(const char* type, const char* const* arguments,
                           std::size_t numArguments)
  {
    const stan4bart_callback function = copyDraw;
    SEXP address = PROTECT(Rf_allocVector(RAWSXP, sizeof function));
    std::memcpy(RAW(address), &function, sizeof function);
    SEXP result = PROTECT(R_MakeExternalPtr(RAW(address), R_NilValue, address));
    Rf_setAttrib(result, R_ClassSymbol, Rf_mkString("XPtr"));
    Rf_setAttrib(result, Rf_install("type"), Rf_mkString(type));
    Rf_setAttrib(result, Rf_install("fname"), Rf_mkString("copyDraw"));
    SEXP argumentsExpr = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(numArguments)));
    for (std::size_t i = 0; i < numArguments; ++i)
      SET_STRING_ELT(argumentsExpr, static_cast<R_xlen_t>(i), Rf_mkChar(arguments[i]));
    Rf_setAttrib(result, Rf_install("args"), argumentsExpr);
    UNPROTECT(3);
    return result;
  }

  /// A pointer to copyDraw tagged \p tag, holding the function's address as
  /// stan4bart_makeCallbackPointer's pointer does, or untagged for a NULL
  /// \p tag.
  SEXP makeTaggedPointer(const char* tag)
  {
    const stan4bart_callback function = copyDraw;
    SEXP address = PROTECT(Rf_allocVector(RAWSXP, sizeof function));
    std::memcpy(RAW(address), &function, sizeof function);
    SEXP result = R_MakeExternalPtr(RAW(address), tag == NULL ? R_NilValue : Rf_install(tag),
                                    address);
    UNPROTECT(1);
    return result;
  }
}

/// The pointer to the test callback \p kindExpr names. "copy", with a
/// context, from stan4bart_makeCallbackPointer; "recorded", "recorded-after"
/// and "recorded-unnamed", copy shaped as cppXPtr's pointer, its arguments
/// recorded as cppXPtr records them, the second with "T const&" and the third
/// with no parameter names and a leading "::"; "negative", "positive" and
/// "throw", which fail. And pointers stan4bart refuses: "context-numeric",
/// "context-list" and "context-function", copy with a context that is no
/// external pointer; "text", recording the
/// arguments of a C callback taking pointers; "recorded-double", recording
/// the return type double; "recorded-three", recording a third argument
/// after the two expected; "major", copy tagged with a
/// major one past this header's; "foreign", tagged as dbarts' compiled
/// callback; and "bare", with no tag and no attributes.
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
  if (std::strncmp(kind, "context-", 8) == 0) {
    const char* what = kind + 8;
    SEXP context = R_NilValue;
    if (std::strcmp(what, "numeric") == 0) context = Rf_allocVector(REALSXP, 3);
    else if (std::strcmp(what, "list") == 0) context = Rf_allocVector(VECSXP, 1);
    else if (std::strcmp(what, "function") == 0)
      context = Rf_findFun(Rf_install("mean"), R_BaseEnv);
    else Rf_error("internal error: no test callback '%s'", kind);
    PROTECT(context);
    SEXP result = stan4bart_makeCallbackPointer(copyDraw, context);
    UNPROTECT(1);
    return result;
  }
  if (std::strcmp(kind, "recorded") == 0) {
    const char* const arguments[] = { "const stan4bart_draw& draw", "stan4bart_draw_result& result" };
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "recorded-after") == 0) {
    const char* const arguments[] = { "stan4bart_draw const& d", "stan4bart_draw_result& r" };
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "recorded-unnamed") == 0) {
    const char* const arguments[] = { "const ::stan4bart_draw&", "::stan4bart_draw_result&" };
    return makeRecordedPointer("int", arguments, 2);
  }
  if (std::strcmp(kind, "negative") == 0)
    return stan4bart_makeCallbackPointer(failAtFailure, R_NilValue);
  if (std::strcmp(kind, "positive") == 0)
    return stan4bart_makeCallbackPointer(returnAtFailure, R_NilValue);
  if (std::strcmp(kind, "throw") == 0)
    return stan4bart_makeCallbackPointer(throwAtFailure, R_NilValue);
  if (std::strcmp(kind, "text") == 0) {
    const char* const arguments[] = { "void* context", "const stan4bart_draw* draw",
                                      "double* result", "size_t resultLength" };
    return makeRecordedPointer("int", arguments, 4);
  }
  if (std::strcmp(kind, "recorded-double") == 0) {
    const char* const arguments[] = { "const stan4bart_draw& draw", "stan4bart_draw_result& result" };
    return makeRecordedPointer("double", arguments, 2);
  }
  if (std::strcmp(kind, "recorded-three") == 0) {
    const char* const arguments[] = { "const stan4bart_draw& draw", "stan4bart_draw_result& result",
                                      "int extra" };
    return makeRecordedPointer("int", arguments, 3);
  }
  if (std::strcmp(kind, "major") == 0) {
    char tag[64];
    std::snprintf(tag, sizeof tag, "%s%d", STAN4BART_CALLBACK_TAG_PREFIX,
                  STAN4BART_CALLBACK_MAJOR + 1);
    return makeTaggedPointer(tag);
  }
  if (std::strcmp(kind, "foreign") == 0) return makeTaggedPointer("dbarts_fit_callback 1");
  if (std::strcmp(kind, "bare") == 0) return makeTaggedPointer(NULL);
  Rf_error("internal error: no test callback '%s'", kind);
  return R_NilValue; // not reached
}
