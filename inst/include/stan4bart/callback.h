#ifndef STAN4BART_CALLBACK_H
#define STAN4BART_CALLBACK_H

/// \file callback.h
/// A compiled callback for stan4bart: a C++ function that a fit calls at every
/// draw of every chain, in place of a callback written in R, on the thread
/// that runs the chain. Pass it to stan4bart() as `callback = pointer`,
/// with the count of values it writes at each draw as `n.callback.values`,
/// where pointer is the external pointer that RcppXPtrUtils::cppXPtr() or
/// stan4bart_makeCallbackPointer builds. Its type is stan4bart_callback:
/// \code
///   int f(const stan4bart_draw& draw, stan4bart_draw_result& result)
/// \endcode
///
/// VERSIONS. STAN4BART_CALLBACK_MAJOR moves on an incompatible change: a new
/// callback signature, or a field of stan4bart_draw or stan4bart_draw_result
/// removed, reordered or retyped. stan4bart_makeCallbackPointer's pointer
/// carries the major it was built against, and stan4bart refuses one whose
/// major is not its own; a pointer from cppXPtr records the types it was
/// compiled with, which stan4bart reads. STAN4BART_CALLBACK_MINOR moves when a
/// field is appended to either struct, below its marked boundary; a callback
/// built against an older header reads the prefix it knows, and one built
/// against a newer header tests a field of the draw it needs with
/// STAN4BART_DRAW_HAS, and one of the result by comparing result.structSize
/// with the field's end.
///
/// THE CONTRACT. The callback runs on one of stan4bart's threads whenever a
/// fit runs more than one chain at once, so it makes no R call of any kind:
/// no allocation, no printing, no error, no random numbers, no interrupt
/// check, and no Rcpp type that wraps an R object (Rcpp::NumericVector and its
/// siblings touch R on construction and destruction). The rule holds at every
/// thread count, so a callback that works at one works at all. Calls for
/// different chains may run at the same time and stan4bart takes no lock
/// around them: a callback that writes shared state through its context
/// synchronizes itself, while writes to result.values need no lock. Calls
/// within one chain come in iteration order.
///
/// RETURN. 0 continues, and a negative value reports the callback's failure;
/// positive values are reserved, for a later minor version to give a meaning.
/// For now any nonzero value stops every chain and the fit raises one R error
/// naming the chain, the iteration and the value. No C++ exception should
/// escape the callback: catch it inside the body and return a negative value.
/// stan4bart catches one that does escape and raises its message the same
/// way, but an exception need not unwind across separately built libraries
/// on every platform.
///
/// LIFETIME. The pointer holds the address of a function in the library that
/// defined it, so it is valid only while that library stays loaded: create it
/// in the session that fits, right before the fit, and after reinstalling
/// stan4bart restart R before creating it. A pointer restored from a saved
/// session points nowhere and is refused.

#include <stddef.h>

#define STAN4BART_CALLBACK_MAJOR 1
#define STAN4BART_CALLBACK_MINOR 0

#ifdef __cplusplus
extern "C" {
#endif

/// One draw of one chain, as the callback sees it, valid only during the
/// call. stan4bart sets structSize to its own sizeof, so a field appended
/// after the header the callback was built against is read only where
/// STAN4BART_DRAW_HAS says the fit's stan4bart fills it.
///
/// The values are those an R callback is passed: the BART fits less the
/// draw's offset, so the BART part of the expected value, on the linear
/// predictor's scale; the row of parametric values, diagnostics first, which
/// stan4bart stores as fit$parametric; and the chain and iteration, both counted
/// from 0 as C and C++ count, the iteration over the fit with the warmup draws
/// first. An R callback is passed the same two values counted from 1.
typedef struct stan4bart_draw_t {
  size_t structSize;       ///< stan4bart sets it to sizeof(stan4bart_draw)
  size_t chain;            ///< the draw's chain, from 0
  size_t iteration;        ///< from 0 at the first warmup draw
  int isWarmup;            ///< nonzero for a warmup draw
  size_t numObservations;  ///< the training rows
  size_t numTestObservations; ///< the test rows, 0 without them
  size_t numParameters;
  const double* yhatTrain;     ///< numObservations values
  const double* yhatTest;      ///< numTestObservations values, NULL without
  const double* parameters;    ///< numParameters values
  const char* const* parameterNames; ///< numParameters names, by position
  /* Field boundary of callback version 1.0: every later field is appended
     below this line, never above, and moves STAN4BART_CALLBACK_MINOR once a
     stan4bart carrying this header has been released; before that, an append
     extends version 1.0. The struct ends on a pointer, so it has no tail
     padding an appended field could fall into and STAN4BART_DRAW_HAS then
     wrongly report; whoever appends keeps it free of tail padding, since
     STAN4BART_DRAW_HAS depends on it. */
} stan4bart_draw;

/// True when the stan4bart that filled \p draw carries \p field. The sizeof
/// operand is not evaluated, so this reads nothing past the struct. It takes
/// a pointer, so a callback holding the reference writes
/// `STAN4BART_DRAW_HAS(&draw, isWarmup)`.
#define STAN4BART_DRAW_HAS(draw, field) \
  ((draw)->structSize >= offsetof(stan4bart_draw, field) + sizeof((draw)->field))

/// Where the callback writes the draw's values, valid only during the call.
/// values holds length doubles, the count given as n.callback.values, which
/// the fit keeps in fit$callback; a value the callback does not write is kept
/// as NA. context is the address held by the external pointer given to
/// stan4bart_makeCallbackPointer as its context, or NULL, as it is for a
/// pointer from cppXPtr.
typedef struct stan4bart_draw_result_t {
  size_t structSize;  ///< stan4bart sets it to sizeof(stan4bart_draw_result)
  size_t length;      ///< the values the callback writes
  double* values;     ///< length values, the draw's place in fit$callback
  void* context;      ///< the pointer's context, NULL without one
  /* Field boundary of callback version 1.0, as stan4bart_draw's: later
     fields are appended below this line, and the struct stays free of tail
     padding. */
} stan4bart_draw_result;

#ifdef __cplusplus
}

/// The compiled callback: C++, with references, the form cppXPtr compiles
/// (its argument list admits no pointer). Return 0 to continue.
typedef int (*stan4bart_callback)(const stan4bart_draw& draw, stan4bart_draw_result& result);
#endif

/// The text of the tag that marks a callback pointer with the major it was
/// built against.
#define STAN4BART_CALLBACK_TAG_PREFIX "stan4bart_callback "
#define STAN4BART_CALLBACK_STRINGIZE_(x) #x
#define STAN4BART_CALLBACK_STRINGIZE(x) STAN4BART_CALLBACK_STRINGIZE_(x)
#define STAN4BART_CALLBACK_TAG \
  STAN4BART_CALLBACK_TAG_PREFIX STAN4BART_CALLBACK_STRINGIZE(STAN4BART_CALLBACK_MAJOR)

#if defined(__cplusplus) && defined(R_INTERNALS_H_)
#include <string.h>

/// The external pointer to give stan4bart() as its callback, for code that
/// cppXPtr does not build: \p callback, tagged with this header's major.
/// \p context is an external pointer, which the result keeps alive and whose
/// held address the callback receives as result.context, or R_NilValue for a
/// NULL context; stan4bart() refuses any other context. As a pointer from cppXPtr, it points at a copy of the
/// function's address, here held in R's memory beside the context, so no
/// finalizer runs in the library that defines the callback. Include R's
/// headers (Rcpp.h, say) before this one to have it.
static inline SEXP stan4bart_makeCallbackPointer(stan4bart_callback callback, SEXP context)
{
  SEXP address = PROTECT(Rf_allocVector(RAWSXP, sizeof(stan4bart_callback)));
  memcpy(RAW(address), &callback, sizeof(stan4bart_callback));
  SEXP held = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(held, 0, address);
  SET_VECTOR_ELT(held, 1, context);
  SEXP result = R_MakeExternalPtr(RAW(address), Rf_install(STAN4BART_CALLBACK_TAG), held);
  UNPROTECT(2);
  return result;
}
#endif

#endif /* STAN4BART_CALLBACK_H */
