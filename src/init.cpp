#include <ext/Rinternals.h>
#include <R_ext/Arith.h> // R_NaReal
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

#ifdef HAVE_STD_SNPRINTF
// snprintf in c++11, before that have to use C version
#  include <cstdio>
using std::snprintf;
#else
#  include <stdio.h>
#endif

#include <algorithm> // min, find_if_not, remove_if
#include <cctype> // isalnum, isspace
#include <cmath> // sqrt, isfinite
#include <cstdint>
#include <cstring> // memcpy
#include <exception>
#include <memory> // unique_ptr
#include <numeric> // accumulate
#include <set> // external pointers set
#include <stdexcept> // runtime_error
#include <string>
#include <vector>

#define R_NO_REMAP_RMATH
#include <Rmath.h> // Rf_pnorm5, Rf_plogis
#include <rc/util.h>
#include <rc/bounds.h>

#include <dbarts/dbarts.h>
#include <stan4bart/callback.h>

#include "bart_util.hpp"
#include "parametric_sampler.hpp"
#include "response_link.hpp"
#include "walnuts_sampler.hpp"

// Gate surface (src/logdensity_export.cpp): internal .Call entries used by
// inst/tinytest/test-17-gradient.R and test-37-level-move.R.
extern "C" SEXP stan4bart_logdensity_grad(SEXP dataExpr, SEXP parExpr);
extern "C" SEXP stan4bart_stored_row(SEXP dataExpr, SEXP parExpr, SEXP saveRawExpr);
extern "C" SEXP stan4bart_initial_position(SEXP dataExpr, SEXP seedExpr, SEXP radiusExpr);
extern "C" SEXP stan4bart_unit_metric_step(SEXP dataExpr, SEXP parExpr);
extern "C" SEXP stan4bart_level_factor(SEXP dataExpr, SEXP parExpr, SEXP dExpr);
extern "C" SEXP stan4bart_ridge_move_check(SEXP dataExpr, SEXP parExpr, SEXP seedExpr);
extern "C" SEXP stan4bart_level_move_check(SEXP dataExpr, SEXP parExpr, SEXP seedExpr,
                                           SEXP shiftExpr);
// Test surface (src/callback_test.cpp): the compiled callbacks of
// inst/tinytest/test-36-compiled-callback.R.
extern "C" SEXP stan4bart_testCallback(SEXP kindExpr);

// Both Makevars pin CXX_STD = CXX20, so the C99 length modifier is always
// available. This used to branch on SIZEOF_SIZE_T for pre-C++11 compilers,
// which was doubly dead: the branch was unreachable, and init.cpp never
// included config.h, so SIZEOF_SIZE_T would have preprocessed to 0 anyway.
#define SIZE_T_SPECIFIER "%zu"

namespace {
  // stuff to handle external pointers
  typedef bool(*ExternalPointerComparator)(const SEXP&lhs, const SEXP& rhs);
  typedef std::set<SEXP, ExternalPointerComparator> PointerSet;
  
  PointerSet* activeSamplers;
  
  bool compareExternalPointers(const SEXP& lhs, const SEXP& rhs) {
    return R_ExternalPtrAddr(const_cast<SEXP>(lhs)) < R_ExternalPtrAddr(const_cast<SEXP>(rhs));
  }
  
  // The dbarts flat C API is reached through the same-name cached-pointer
  // stubs the header emits under DBARTS_USE_STUBS (set in PKG_CPPFLAGS): each
  // dbarts_sampler_* call below resolves its symbol through R_GetCCallable on
  // first use, so the consumer never restates a signature. The sweep hook and
  // the draw callback, which run on dbarts' worker threads, reach the sampler
  // only through the chain view and the draw they are handed, never a stub.

  enum UserOffsetType {
    OFFSET_DEFAULT = 0,
    OFFSET_FIXEF,
    OFFSET_RANEF,
    OFFSET_BART,
    OFFSET_PARAMETRIC
  };
  
  using stan4bart::ResponseLink;

  const char* const userOffsetTypeNames[] = {
    "default",
    "fixef",
    "ranef",
    "bart",
    "parametric"
  };
  
  // THE HANDLE: a dbarts_sampler* is the address in an R dbartsSampler
  // object's external pointer - the sampler is built in R, which takes every
  // model - read here with R_ExternalPtrAddr. A null address is the state a
  // saveRDS/readRDS round trip leaves behind, and is refused rather than
  // dereferenced - which is what makes the R-side liveness probe
  // (bart_pointer_is_live, generics.R) work.
  dbarts_sampler* bartSamplerFromExpression(SEXP samplerExpr, const char* name)
  {
    if (TYPEOF(samplerExpr) != EXTPTRSXP)
      Rf_error("%s: 'sampler' must be a dbarts sampler pointer", name);
    dbarts_sampler* result =
      static_cast<dbarts_sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (result == NULL)
      Rf_error("%s called on NULL external pointer", name);
    return result;
  }

  /// What the sampler is and holds, without the per-forest facts.
  dbarts_sampler_info bartSamplerInfo(const dbarts_sampler* sampler)
  {
    dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
    DBARTS_R_CHECK(dbarts_sampler_getInfo(sampler, &info));
    return info;
  }

  /// A compiled callback, the context it is passed and the count of values it
  /// writes at each draw; a NULL function where there is none.
  struct CompiledCallback {
    stan4bart_callback function;
    void* context;
    std::size_t length;

    CompiledCallback() : function(NULL), context(NULL), length(0) {}
  };

  /// One chain's parametric part, with the buffers its coupling to the BART
  /// chain of the same index reads and writes. Only the thread that owns the
  /// chain touches its record during a run, so no record is shared.
  struct ParametricChain {
    std::unique_ptr<stan4bart::ParametricSampler> sampler;
    /// The offset the BART chain draws against: the parametric mean, with the
    /// user's offset as its type says. The sweep hook writes it before each
    /// iteration's sweeps; the draw that ends them is recorded and handed
    /// off with it subtracted.
    std::vector<double> bartOffset;
    /// The parametric part's offset: the BART fit, with the user's offset as
    /// its type says.
    std::vector<double> stanOffset;
    /// Under the logit reference (Sampler::logitReference), the parametric
    /// part's response w (y - 1/2) / omega, from each draw's Polya-Gamma
    /// precisions omega; empty otherwise.
    std::vector<double> stanResponse;
    /// Under the logit reference, the parametric part's weights omega, the
    /// same precisions; empty otherwise.
    std::vector<double> stanWeights;
    /// Where the draw callback records the run in progress: valid only
    /// during the run whose list it was aimed at.
    stan4bart::BartResultBuffers results;
    /// The weighted root mean squared difference between each draw's expected
    /// value and the response over the rows, by the phase's iteration:
    /// written by the draw callback, which no ring or run length reaches, so a
    /// fit that keeps no draws has them too.
    std::vector<double> fitRmse;
    /// Where the fit keeps no parametric draws, each draw's
    /// Sampler::keptRows values of its row, by the phase's
    /// iteration: written as fitRmse is. Empty where the draws are kept.
    std::vector<double> keptParameters;
    /// Under QR = TRUE, the latest draw's row on the user's scale.
    std::vector<double> userRow;
    /// Where the compiled callback writes its results for the phase in
    /// progress, a result per iteration: set for the phase's runs and NULL
    /// outside them.
    double* compiledResults;
    /// Whether a failure stopped this chain in the run in progress.
    bool failed;
    /// That failure's message, empty when it could not be recorded.
    std::string error;
    /// Whether the chain still takes the shared level move: the option's
    /// value, cleared for the fit when the BART sampler answers that it does
    /// not support the move.
    bool levelMove;

    ParametricChain() : results(), compiledResults(NULL), failed(false), levelMove(false) {}
  };

  /// A fit: one dbarts sampler holding every chain, and each chain's
  /// parametric part. dbarts runs the chains on its own threads and calls the
  /// sweep hook and the draw callback below on the thread that owns each
  /// chain; everything those two touch is owned here, so an interrupt's jump
  /// out of a run strands nothing.
  struct Sampler {
    int defaultWarmup;
    int defaultIter;
    int verbose;
    int refresh;
    ResponseLink link;
    /// A reference for tests only: a logit fit whose parametric part
    /// conditions on the forest's Polya-Gamma precisions as a weighted
    /// Gaussian at sd 1, in place of the Bernoulli-logit likelihood with them
    /// integrated out.
    bool logitReference;
    const double* userOffset;
    UserOffsetType offsetType;
    /// The response the fit's in-sample error is taken against: the observed
    /// 0 or 1 of a binary fit, which its latents stand in for.
    std::vector<double> response;
    /// The weights the in-sample error is taken under, empty for none.
    std::vector<double> weights;
    /// What the in-sample error's weighted sum of squared differences is
    /// divided by: the weights' sum, or the number of rows without weights.
    double weightTotal;
    
    stan4bart::StanControl stanControl;
    
    dbarts_sampler* bartSampler;
    std::size_t numObservations;
    std::size_t numTestObservations;
    std::size_t numPredictors;
    /// Sweeps per BART draw (the control's n.thin): one Gibbs iteration.
    std::size_t bartThin;
    bool kIsSampled;
    bool keepTrees;
    
    bool keepFits;
    /// The rows of a parametric draw that hold the residual standard
    /// deviation, the fixed coefficients and the covariance factor, in row order:
    /// what a fit that keeps no draws keeps of them.
    std::vector<std::size_t> keptRows;
    /// Under QR = TRUE the parametric draw holds the coefficients of a rotated
    /// design, which it reads itself; everything handed to the user holds those
    /// of the user's columns. The square matrix, column by column, that takes
    /// the one to the other, empty without QR, and the row its coefficients
    /// start at.
    std::vector<double> coefficientMap;
    std::size_t coefficientRow, numCoefficients;
    SEXP callback;
    SEXP callbackEnv;
    /// Whether the callback takes 0.0-13's three arguments, the training
    /// fits, the test fits and the parametric values, in place of the draw.
    /// Deprecated.
    bool callbackTakesThree;
    /// The length of every callback result, fixed by the fit's first;
    /// SIZE_MAX before it.
    std::size_t callbackLength;

    /// The user's compiled callback, a NULL function without one. Taken
    /// after the creation draw, which is no draw of the fit.
    CompiledCallback compiledCallback;
    /// The parametric values' names, in a parameter row's order, as the
    /// compiled callback reads them: pointers into chain 0's names.
    std::vector<const char*> parameterNames;

    /// The iterations a run takes when no progress line or callback ends it
    /// sooner; 0 for a whole phase. Set only by tests, through the
    /// stan4bart.chunk option, since the length cannot move a draw.
    std::size_t chunkLength;
    /// The chain whose parametric step throws at its first iteration, or
    /// SIZE_MAX for none. Set only by tests, through the
    /// stan4bart.fail_chain option.
    std::size_t failChain;
    /// The chain whose sweep hook stops the run at its first iteration, or
    /// SIZE_MAX for none. Set only by tests, through the
    /// stan4bart.stop_chain option.
    std::size_t stopChain;

    std::vector<ParametricChain> chains;

    /// The phase in progress, set on the main thread before each run.
    bool isWarmup;
    /// The phase iteration of the run's first draw.
    std::size_t chunkBase;
    /// The draws each chain's buffers hold: phase iteration i is recorded in
    /// slot i modulo this, so a run no longer than it fills distinct slots.
    std::size_t storageLength;
    
    Sampler() :
      link(ResponseLink::identity), logitReference(false), userOffset(NULL), offsetType(OFFSET_DEFAULT),
      weightTotal(0.0),
      bartSampler(NULL),
      numObservations(0), numTestObservations(0), numPredictors(0),
      bartThin(1), kIsSampled(false), keepTrees(false), keepFits(true),
      coefficientRow(0), numCoefficients(0),
      callback(R_NilValue), callbackEnv(R_NilValue), callbackTakesThree(false),
      callbackLength(SIZE_MAX), compiledCallback(),
      chunkLength(0),
      failChain(SIZE_MAX), stopChain(SIZE_MAX), isWarmup(true), chunkBase(0), storageLength(1)
    {
    }
    /// Whether the response is 0 or 1, which has no residual standard
    /// deviation.
    bool responseIsBinary() const { return stan4bart::isBinary(link); }
    /// Whether the user's offset stands in for the BART part of the expected
    /// value.
    bool offsetReplacesBart() const {
      return userOffset != NULL && offsetType == OFFSET_BART;
    }
    ~Sampler() {
      // First, so that no run can reach the chains it would call into. The
      // status is dropped: this runs from a finalizer, where no R error may
      // be raised.
      if (bartSampler != NULL) static_cast<void>(dbarts_sampler_destroy(bartSampler));
    }
  };
  
  void initializeSamplerFromExpression(Sampler& sampler, SEXP commonControlExpr);

  /// The most iterations a run takes when the user's R callback is given. R
  /// runs only on the main thread, so the callback reads a run's draws from
  /// each chain's buffers after it returns. At keep_fits = TRUE those hold the
  /// phase and a run takes up to 100 iterations. At keep_fits = FALSE they
  /// hold the run, sized to keep every chain's training and test fits near a
  /// million doubles and never below one draw: a run's length cannot move a
  /// draw, and where it shrinks the rows are many, so each iteration's work
  /// dwarfs the extra joins.
  std::size_t callbackRunLength(const Sampler& sampler)
  {
    const std::size_t maxLength = 100;
    if (sampler.keepFits) return maxLength;
    const std::size_t bufferLength = 1000000;
    const std::size_t drawLength =
      (sampler.numObservations + sampler.numTestObservations) * sampler.chains.size();
    return std::min(maxLength, std::max(static_cast<std::size_t>(1), bufferLength / drawLength));
  }

  /// Chain c's parametric seed: the drawn seed with its bits flipped by a mix
  /// of c. The mix of 0 is 0, so chain 0 takes the seed itself and a
  /// one-chain fit keeps its draws, and every chain's stream depends on the
  /// seed and its index alone, whatever the chain count.
  unsigned int chainSeed(unsigned int seed, std::size_t chain)
  {
    // the 64-bit finalizer of MurmurHash3
    std::uint64_t mix = static_cast<std::uint64_t>(chain);
    mix ^= mix >> 33;
    mix *= UINT64_C(0xff51afd7ed558ccd);
    mix ^= mix >> 33;
    mix *= UINT64_C(0xc4ceb9fe1a85ec53);
    mix ^= mix >> 33;
    return seed ^ static_cast<unsigned int>(mix);
  }

  /// Records message as the chain's failure and returns the sign rule's
  /// failure, for the main thread to raise after the run.
  int recordFailure(ParametricChain& chain, const char* message) noexcept
  {
    chain.failed = true;
    try {
      chain.error = message;
    } catch (...) {
      // out of memory: the failure stands, its message unrecorded
    }
    return -1;
  }

  /// The fit's iteration of the phase's iteration \p iter: counted from 1 at
  /// the first warmup draw, as the R callback and the messages in R tell it;
  /// the compiled callback's draw counts from 0.
  std::size_t fitIteration(const Sampler& sampler, std::size_t iter)
  {
    return iter + 1 + (sampler.isWarmup ? 0 : static_cast<std::size_t>(sampler.defaultWarmup));
  }

  /// Records the compiled callback's failure at the fit's \p iteration as the
  /// chain's: "the compiled callback <what> at iteration <iteration>", then
  /// ": <detail>" and " <note>" for each that is not NULL.
  int recordCallbackFailure(ParametricChain& chain, std::size_t iteration, const char* what,
                            const char* detail, const char* note) noexcept
  {
    try {
      std::string message = std::string("the compiled callback ") + what + " at iteration " +
        std::to_string(iteration);
      if (detail != NULL) message.append(": ").append(detail);
      if (note != NULL) message.append(" ").append(note);
      return recordFailure(chain, message.c_str());
    } catch (...) {
      // out of memory: the failure stands, its message unrecorded
      return recordFailure(chain, "");
    }
  }

  /// Hands a BART draw to the chain's parametric part: fit, the draw less the
  /// offset it was drawn under, becomes its offset, and a probit response's
  /// latents its response. A logit response's parametric part reads the
  /// observed 0 or 1 and latents is NULL, except under the logit reference
  /// (Sampler::logitReference), where latents are the Polya-Gamma precisions
  /// omega the draw's trees were drawn from. A row of weight w stands for w
  /// observations and its omega is the sum of their precisions, so omega is the
  /// row's weight as it comes and w (y - 1/2) / omega its response. Throws
  /// where a row of nonzero weight has no positive, finite precision.
  void handOff(const Sampler& sampler, ParametricChain& chain, const double* fit,
               const double* latents)
  {
    std::size_t n = sampler.numObservations;
    if (sampler.offsetReplacesBart()) {
      // the user's offset replaces the BART part
      std::memcpy(chain.stanOffset.data(), sampler.userOffset, n * sizeof(double));
    } else {
      std::memcpy(chain.stanOffset.data(), fit, n * sizeof(double));
      if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_DEFAULT)
        for (std::size_t j = 0; j < n; ++j) chain.stanOffset[j] += sampler.userOffset[j];
    }
    chain.sampler->setOffset(chain.stanOffset.data());
    if (sampler.logitReference) {
      if (latents == NULL)
        throw std::runtime_error("the BART sampler handed over no Polya-Gamma precisions");
      // a row of weight 0 carries nothing the likelihood reads
      for (std::size_t j = 0; j < n; ++j) {
        const double w = sampler.weights.empty() ? 1.0 : sampler.weights[j];
        if (w == 0.0) {
          chain.stanWeights[j] = 0.0;
          chain.stanResponse[j] = 0.0;
          continue;
        }
        if (!(latents[j] > 0.0) || !std::isfinite(latents[j]))
          throw std::runtime_error("the BART sampler handed over a Polya-Gamma precision that is not "
                                   "positive and finite");
        chain.stanWeights[j] = latents[j];
        chain.stanResponse[j] = w * (sampler.response[j] - 0.5) / latents[j];
      }
      chain.sampler->setWeights(chain.stanWeights.data());
      chain.sampler->setResponse(chain.stanResponse.data());
    } else if (latents != NULL) {
      chain.sampler->setResponse(latents);
    }
  }

  /// The chain's BART offset from its current parametric draw. A user offset
  /// replaces the parts its type names, and the parts drawn fill the rest.
  void setBartOffset(const Sampler& sampler, ParametricChain& chain)
  {
    std::size_t n = sampler.numObservations;
    const stan4bart::ParametricSampler& parametric(*chain.sampler);
    double* offset = chain.bartOffset.data();
    if (sampler.userOffset == NULL) {
      parametric.getParametricMean(offset);
      return;
    }
    switch (sampler.offsetType) {
      case OFFSET_DEFAULT:
      parametric.getParametricMean(offset);
      for (std::size_t j = 0; j < n; ++j) offset[j] += sampler.userOffset[j];
      break;

      case OFFSET_BART:
      parametric.getParametricMean(offset);
      break;

      case OFFSET_RANEF:
      parametric.getParametricMean(offset, true, false);
      for (std::size_t j = 0; j < n; ++j) offset[j] += sampler.userOffset[j];
      break;

      case OFFSET_FIXEF:
      parametric.getParametricMean(offset, false, true);
      for (std::size_t j = 0; j < n; ++j) offset[j] += sampler.userOffset[j];
      break;

      case OFFSET_PARAMETRIC:
      std::memcpy(offset, sampler.userOffset, n * sizeof(double));
      break;
    }
  }

  /// The shared level move, at the top of the chain's parametric step. A
  /// constant added to the forest and taken off the group intercepts leaves
  /// the likelihood alone, so the two blocks trade that level only slowly;
  /// the BART sampler draws it from the forest's leaf prior and the factor
  /// the chain's effects give it, moves its leaves, fits and offset, and
  /// returns the amount S its fit rose by, which the parametric part takes
  /// off its effects and adds to its offset. Draws nothing when the chain
  /// has no block with a level direction. A factor that is not finite (a
  /// group scale underflowed), or that the BART sampler finds not finite on
  /// its own scale, skips the move for this iteration, which leaves the
  /// posterior alone; an unsupported model ends it for the fit. Throws on
  /// any other status.
  void drawSharedLevel(ParametricChain& chain, dbarts_chain_view* view)
  {
    if (!DBARTS_HAS_FIELD(dbarts_chain_view, view, drawSharedLevelShift)) {
      chain.levelMove = false;
      return;
    }
    stan4bart::ParametricSampler& parametric(*chain.sampler);
    double precision, location;
    if (!parametric.levelFactor(&precision, &location)) {
      chain.levelMove = false;
      return;
    }
    if (!std::isfinite(precision) || !std::isfinite(location)) return;

    double shift = 0.0;
    switch (view->drawSharedLevelShift(view, precision, location, &shift)) {
      case DBARTS_OK:
      if (shift != 0.0) parametric.levelShift(shift);
      return;

      case DBARTS_UNSUPPORTED:
      chain.levelMove = false;
      return;

      case DBARTS_INVALID_ARGUMENT:
      return;

      default:
      throw std::runtime_error("the BART sampler's shared level move failed");
    }
  }

  /// levelMoveSupported's status before its probe has run: positive, so no
  /// status a chain view answers.
  const int probeNotRun = 1;

  /// The sweep hook of levelMoveSupported: asks the first chain's first sweep
  /// for the shared level move at a flat factor and keeps the status it
  /// answers in \p context, an int; DBARTS_UNSUPPORTED where the view has no
  /// such member.
  int probeLevelMove(void* context, dbarts_chain_view* view, std::size_t sweepIndex,
                     int /* isBurnIn */) noexcept
  {
    if (view->chainIndex != 0 || sweepIndex != 0) return 0;
    int& status(*static_cast<int*>(context));
    if (!DBARTS_HAS_FIELD(dbarts_chain_view, view, drawSharedLevelShift)) {
      status = DBARTS_UNSUPPORTED;
      return 0;
    }
    double shift;
    status = view->drawSharedLevelShift(view, 0.0, 0.0, &shift);
    return 0;
  }

  /// The sweep hook. Before the first sweep of each iteration's n.thin it
  /// takes the chain's parametric step, which in sampling starts with the
  /// shared level move and the scale's ridge move, and puts the BART chain
  /// on what that drew: the parametric mean as its offset and, for a
  /// continuous response, the residual standard deviation. Nothing here
  /// calls R.
  int stepParametric(void* context, dbarts_chain_view* view, std::size_t sweepIndex,
                     int /* isBurnIn */) noexcept
  {
    Sampler& sampler(*static_cast<Sampler*>(context));
    if (sweepIndex % sampler.bartThin != 0) return 0;
    if (view->chainIndex == sampler.stopChain) return 1;
    ParametricChain& chain(sampler.chains[view->chainIndex]);
    try {
      if (view->chainIndex == sampler.failChain)
        // padded past 255 characters, so a test sees that no message is cut
        throw std::runtime_error("a failure forced for testing" + std::string(300, '.'));
      stan4bart::ParametricSampler& parametric(*chain.sampler);
      // First the level, sampling only, from the effects as the last
      // transition left them: a move placed after the transitions would hand
      // the BART chain an offset from before the move against moved leaves.
      if (!sampler.isWarmup && chain.levelMove) drawSharedLevel(chain, view);
      // The random-effect scale's ridge is exactly traversable: rescaling a
      // block's tau and dividing that block's standardized effects by the
      // same factor leaves the linear predictor and the likelihood alone, so
      // the conditional along the curve is one-dimensional, log-concave and
      // free of any data term. One slice draw per block per iteration, here
      // rather than among the transitions: it is the direction WALNUTS cannot
      // travel. Sampling only - warmup runs AdaptiveWalnuts, which cannot be
      // rebuilt from a running state without resetting Adam and the mass
      // estimator.
      if (!sampler.isWarmup && sampler.stanControl.ridge_move)
        parametric.ridgeMove();
      // skip transitions per iteration, of which the last is read out: this
      // thins the parametric block without changing the stored draw count,
      // and reaches what the ridge move does not, the residual sd among it.
      // Warmup takes one whatever the skip: the parametric block must not
      // outrun the still-growing forest, or the group intercepts absorb the
      // response mean and give it back over thousands of sweeps.
      const int numTransitions = sampler.isWarmup ? 1 : sampler.stanControl.skip;
      for (int transition = 0; transition < numTransitions; ++transition)
        parametric.run(sampler.isWarmup);

      // read from the row just written, so before the writer moves on
      setBartOffset(sampler, chain);
      if (!sampler.responseIsBinary() && view->setSigma(view, parametric.getSigma()) < 0)
        return recordFailure(chain, "the parametric part drew a residual standard deviation "
                                "that is not finite and positive");
      parametric.sample_writer.increment();
      if (view->setOffset(view, chain.bartOffset.data()) < 0)
        return recordFailure(chain, "the parametric part drew a mean that is not finite");
    } catch (const std::exception& e) {
      return recordFailure(chain, e.what());
    } catch (...) {
      return recordFailure(chain, "a C++ exception of unknown type");
    }
    return 0;
  }

  /// The weighted root mean squared difference between a draw's expected
  /// value and the response, over the rows: sqrt(sum(w * r^2) / sum(w)), so
  /// a row of weight 0 drops out. train is the draw's fit with the offset it
  /// was drawn under, which is the expected value on the linear predictor's
  /// scale but for a user offset that replaces the BART part: the parametric
  /// mean and that offset then. A binary fit's expected value is the
  /// probability, by the inverse of its link.
  double inSampleRmse(const Sampler& sampler, const ParametricChain& chain, const double* train) noexcept
  {
    const std::size_t n = sampler.numObservations;
    const double* response = sampler.response.data();
    const double* weights = sampler.weights.empty() ? NULL : sampler.weights.data();
    const bool replacesBart = sampler.offsetReplacesBart();
    double sum = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      double expected = replacesBart ? chain.bartOffset[j] + sampler.userOffset[j] : train[j];
      if (sampler.link == ResponseLink::probit) expected = Rf_pnorm5(expected, 0.0, 1.0, 1, 0);
      else if (sampler.link == ResponseLink::logit) expected = Rf_plogis(expected, 0.0, 1.0, 1, 0);
      const double difference = expected - response[j];
      const double weight = weights != NULL ? weights[j] : 1.0;
      sum += weight * difference * difference;
    }
    return std::sqrt(sum / sampler.weightTotal);
  }

  /// Writes the parametric draw \p row to \p out with its coefficients taken
  /// to the user's columns. \p out is not \p row.
  void copyOnUserScale(const Sampler& sampler, const double* row, double* out) noexcept
  {
    std::memcpy(out, row, sampler.parameterNames.size() * sizeof(double));
    if (sampler.coefficientMap.empty()) return;
    const std::size_t first = sampler.coefficientRow;
    const std::size_t numCoefficients = sampler.numCoefficients;
    for (std::size_t k = 0; k < numCoefficients; ++k) out[first + k] = 0.0;
    for (std::size_t l = 0; l < numCoefficients; ++l)
      for (std::size_t k = 0; k < numCoefficients; ++k)
        out[first + k] += row[first + l] * sampler.coefficientMap[k + l * numCoefficients];
  }

  /// The chain's parametric row \p slot on the user's scale: the stored row
  /// itself without QR.
  const double* userParameters(const Sampler& sampler, ParametricChain& chain, std::size_t slot) noexcept
  {
    const double* row = chain.sampler->parameterRow(slot);
    if (sampler.coefficientMap.empty()) return row;
    copyOnUserScale(sampler, row, chain.userRow.data());
    return chain.userRow.data();
  }

  /// Calls the user's compiled callback on the draw of chain \p chainIndex at
  /// the phase's iteration \p iter, read from the chain's buffers at \p slot
  /// as the R callback reads it, its result going to the iteration's place in
  /// the chain's compiled results. Returns 0, or the sign rule's failure with
  /// the chain's failure recorded where the callback returns nonzero or
  /// throws.
  int callCompiledCallback(const Sampler& sampler, ParametricChain& chain, std::size_t chainIndex,
                           std::size_t iter, std::size_t slot) noexcept
  {
    stan4bart_draw draw;
    draw.structSize = sizeof(stan4bart_draw);
    // counted from 0 here, as C and C++ count; R and the messages count from 1
    const std::size_t iteration = fitIteration(sampler, iter);
    draw.chain = chainIndex;
    draw.iteration = iteration - 1;
    draw.numObservations = sampler.numObservations;
    draw.numTestObservations = sampler.numTestObservations;
    draw.numParameters = sampler.parameterNames.size();
    draw.yhatTrain = chain.results.train + slot * sampler.numObservations;
    draw.yhatTest = chain.results.test == NULL ? NULL :
      chain.results.test + slot * sampler.numTestObservations;
    draw.parameters = userParameters(sampler, chain, slot);
    draw.parameterNames = sampler.parameterNames.data();
    draw.isWarmup = sampler.isWarmup;

    const CompiledCallback& callback(sampler.compiledCallback);
    stan4bart_draw_result result;
    result.structSize = sizeof(stan4bart_draw_result);
    result.length = callback.length;
    result.values = chain.compiledResults + iter * callback.length;
    result.context = callback.context;

    int status;
    try {
      status = callback.function(draw, result);
    } catch (const std::exception& e) {
      return recordCallbackFailure(chain, iteration, "threw", e.what(), NULL);
    } catch (...) {
      return recordCallbackFailure(chain, iteration, "threw",
                                   "a C++ exception of unknown type", NULL);
    }
    if (status == 0) return 0;
    char returned[32];
    snprintf(returned, sizeof returned, "returned %d", status);
    return recordCallbackFailure(chain, iteration, returned, NULL,
                                 status > 0 ? "(positive values are reserved)" : NULL);
  }

  /// The draw callback, at the draw that ends each iteration: records it, the
  /// fit less the offset it was drawn under, its in-sample error and, where
  /// the fit keeps no draws, the parametric draw's kept rows; hands
  /// it to the chain's parametric part and then calls the user's compiled
  /// callback, if any, on it. This runs on dbarts' worker threads, where
  /// nothing may call R but Rf_pnorm5 and Rf_plogis (in inSampleRmse), which
  /// allocate nothing and signal nothing at scale 1.
  int recordDraw(void* context, const dbarts_draw* draw) noexcept
  {
    Sampler& sampler(*static_cast<Sampler*>(context));
    ParametricChain& chain(sampler.chains[draw->chainIndex]);
    const std::size_t iter = sampler.chunkBase + draw->drawIndex;
    const std::size_t slot = iter % sampler.storageLength;
    try {
      const std::size_t n = sampler.numObservations;
      const stan4bart::BartResultBuffers& results(chain.results);

      double* fit = results.train + slot * n;
      for (std::size_t j = 0; j < n; ++j) fit[j] = draw->train[j] - chain.bartOffset[j];
      if (results.test != NULL)
        std::memcpy(results.test + slot * sampler.numTestObservations, draw->test,
                    sampler.numTestObservations * sizeof(double));
      results.sigma[slot] = draw->sigma;
      if (results.k != NULL) results.k[slot] = draw->k;
      std::memcpy(results.varcount + slot * sampler.numPredictors, draw->varcount,
                  sampler.numPredictors * sizeof(std::uint32_t));

      chain.fitRmse[iter] = inSampleRmse(sampler, chain, draw->train);
      if (!chain.keptParameters.empty()) {
        const std::size_t numRows = sampler.keptRows.size();
        const double* row = userParameters(sampler, chain, slot);
        double* kept = chain.keptParameters.data() + iter * numRows;
        for (std::size_t i = 0; i < numRows; ++i) kept[i] = row[sampler.keptRows[i]];
      }

      handOff(sampler, chain, fit, draw->latents);
    } catch (const std::exception& e) {
      return recordFailure(chain, e.what());
    } catch (...) {
      return recordFailure(chain, "a C++ exception of unknown type");
    }
    if (sampler.compiledCallback.function == NULL) return 0;
    return callCompiledCallback(sampler, chain, draw->chainIndex, iter, slot);
  }

  /// One allocateBartResultsExpr list per chain, for numSamples draws, with
  /// each chain's draw callback aimed at its own; unprotected on return. Sets
  /// \c sampler.storageLength to numSamples, the ring the draws are written to.
  SEXP allocateChainResults(Sampler& sampler, std::size_t numSamples)
  {
    sampler.storageLength = numSamples;
    SEXP resultsExpr = PROTECT(rc_newList(sampler.chains.size()));
    for (std::size_t c = 0; c < sampler.chains.size(); ++c) {
      SET_VECTOR_ELT(resultsExpr, c, stan4bart::allocateBartResultsExpr(
        sampler.numObservations, sampler.numPredictors, sampler.numTestObservations,
        numSamples, sampler.kIsSampled));
      sampler.chains[c].results = stan4bart::bartResultBuffers(VECTOR_ELT(resultsExpr, c));
    }
    UNPROTECT(1);
    return resultsExpr;
  }

  /// The chain's kept parametric rows over the phase's \p numIter
  /// iterations, a matrix with a row per parameter named as in a parametric
  /// draw, unprotected on return.
  SEXP createKeptParametersExpr(const Sampler& sampler, const ParametricChain& chain, int numIter)
  {
    const std::size_t numRows = sampler.keptRows.size();
    SEXP result = PROTECT(rc_newReal(chain.keptParameters.size()));
    rc_setDims(result, static_cast<int>(numRows), numIter, -1);
    std::memcpy(REAL(result), chain.keptParameters.data(),
                chain.keptParameters.size() * sizeof(double));
    SEXP dimNames = PROTECT(rc_newList(2));
    SEXP rowNames = rc_newCharacter(numRows);
    SET_VECTOR_ELT(dimNames, 0, rowNames);
    for (std::size_t i = 0; i < numRows; ++i)
      SET_STRING_ELT(rowNames, i, Rf_mkChar(sampler.parameterNames[sampler.keptRows[i]]));
    rc_setDimNames(result, dimNames);
    UNPROTECT(2);
    return result;
  }

  /// Raises the failure of the lowest-numbered chain that failed, if any did,
  /// as an error of the fit rather than of the internal call.
  void raiseChainFailure(const Sampler& sampler)
  {
    for (std::size_t c = 0; c < sampler.chains.size(); ++c) {
      const ParametricChain& chain(sampler.chains[c]);
      if (chain.failed)
        Rf_errorcall(R_NilValue, "chain " SIZE_T_SPECIFIER ": %s", c + 1,
                     chain.error.empty() ? "a failure whose message could not be recorded"
                                         : chain.error.c_str());
    }
  }

  /// Raises a run that did not end in DBARTS_OK, whose results are not to be
  /// used. A run that the hook or the draw callback failed raises the chain's
  /// own account of it; an interrupt or a failure of the sampler raises as
  /// dbarts states it; and a run stopped early, which no fit asks for, is an
  /// error.
  void raiseRunFailure(const Sampler& sampler, dbarts_status status)
  {
    if (status == DBARTS_CALLBACK_FAILED) raiseChainFailure(sampler);
    DBARTS_R_CHECK(status);
    if (status != DBARTS_OK) Rf_error("internal error: the BART run stopped early");
  }

  /// Points every chain's compiled results at nothing.
  void clearCompiledResults(Sampler& sampler)
  {
    for (ParametricChain& chain : sampler.chains) chain.compiledResults = NULL;
  }

  /// Runs every chain for \p numSamples draws and raises a run that did not
  /// succeed (raiseRunFailure). A jump out of the run, an interrupt's or a
  /// failure's, first clears every chain's compiled results, since the
  /// vectors they point into belong to the phase the jump abandons.
  void runChains(Sampler& sampler, std::size_t numSamples, SEXP unwindToken)
  {
    struct Run {
      Sampler* sampler;
      std::size_t numSamples;
    } run = { &sampler, numSamples };
    R_UnwindProtect(
      [](void* data) -> SEXP {
        const Run& run(*static_cast<const Run*>(data));
        raiseRunFailure(*run.sampler,
                        dbarts_sampler_run(run.sampler->bartSampler, 0, run.numSamples, NULL));
        return R_NilValue;
      }, &run,
      [](void* data, Rboolean jump) {
        if (jump) clearCompiledResults(*static_cast<Sampler*>(data));
      }, &sampler, unwindToken);
  }

  /// A callback's results over numIter iterations, shaped and named after its
  /// first, unprotected on return.
  SEXP allocateCallbackResults(SEXP firstResult, int numIter);

  /// The positions of the draw list's fields. 0.0-13's deprecated form passes
  /// the first DRAW_NUM_THREE_ARGUMENTS of them as its arguments.
  enum DrawField {
    DRAW_YHAT_TRAIN = 0,
    DRAW_YHAT_TEST,
    DRAW_PARAMETERS,
    DRAW_CHAIN,
    DRAW_ITERATION,
    DRAW_IS_WARMUP,
    DRAW_NUM_FIELDS,
    DRAW_NUM_THREE_ARGUMENTS = DRAW_CHAIN
  };

  /// The draw list's names, indexed by DrawField: those of stan4bart_draw.
  const char* const drawFieldNames[DRAW_NUM_FIELDS] = {
    "yhatTrain", "yhatTest", "parameters", "chain", "iteration", "isWarmup"
  };

  /// The user's callback call, built once per run, and the names it reuses.
  /// Each evaluation puts fresh values in the call's argument cells, since
  /// the callback may keep what it is given: the draw, a list with the
  /// fields of stan4bart_draw that R vectors do not carry in their lengths
  /// and names, or, in 0.0-13's deprecated form, the training fits, the test
  /// fits and the parametric values.
  struct CallbackCall {
    SEXP call;
    SEXP arguments;
    SEXP drawNames;
    SEXP parameterNames;
  };

  /// Builds the callback call for a run. Returns, unprotected, a list from
  /// which everything in \p result is reachable.
  SEXP buildCallbackCall(const Sampler& sampler, CallbackCall& result);

  /// Evaluates the user's callback on the chain's draw at the phase's
  /// iteration \p iter, read from the chain's buffers, and stores what it
  /// returns in the chain's element of \p callbackResults. Every result has
  /// the length of the fit's first, or the fit stops.
  void evaluateCallback(Sampler& sampler, const CallbackCall& call, std::size_t chainIndex,
                        int iter, int numIter, SEXP callbackResults);

  /// Raises an R error, naming the value \p name, where \p pointerExpr is not
  /// a compiled callback this stan4bart can call: an external pointer that
  /// stan4bart_makeCallbackPointer built against this major version of
  /// callback.h, or one that cppXPtr built with the type stan4bart_callback
  /// names. A pointer restored from a saved session points nowhere and is
  /// refused, as is one whose context is neither NULL nor an external pointer.
  void checkCompiledCallback(SEXP pointerExpr, const char* name);

  /// The compiled callback held by \p pointerExpr, which
  /// checkCompiledCallback has accepted, writing \p length values at each
  /// draw.
  CompiledCallback decodeCompiledCallback(SEXP pointerExpr, std::size_t length);
}

extern "C" {
  static void samplerFinalizer(SEXP samplerExpr);
  
  // bartSamplerExpr is the external pointer of the dbartsSampler the R side
  // built from the (control, model, data) triple it already assembles, with
  // every chain of the fit; this reads the handle out of it and never creates
  // a sampler of its own. The control still rides along for what the handle
  // cannot report, keepTrees and n.thin.
  static SEXP createSampler(SEXP bartSamplerExpr, SEXP bartControlExpr,
                            SEXP stanDataExpr, SEXP stanControlExpr,
                            SEXP commonControlExpr)
  {
    // The external pointer owns the sampler from the start, so a raise below
    // leaves it to the finalizer. The handle is only valid while the R
    // sampler object's own external pointer lives, so that goes in the
    // protection slot: it is then reachable from this pointer, and dbarts'
    // holder finalizer cannot run before this sampler's own (which calls
    // dbarts_sampler_destroy).
    Sampler* samplerPtr;
    SEXP result;
    {
      std::unique_ptr<Sampler> owner(new Sampler);
      result = PROTECT(R_MakeExternalPtr(owner.get(), R_NilValue, bartSamplerExpr));
      R_RegisterCFinalizerEx(result, samplerFinalizer, static_cast<Rboolean>(FALSE));
      activeSamplers->insert(result);
      samplerPtr = owner.release();
    }
    Sampler& sampler(*samplerPtr);
    
    initializeSamplerFromExpression(sampler, commonControlExpr);
    
    const double* bart_offset_init = REAL(rc_getListElement(commonControlExpr, "bart_offset_init"));
    double sigma_init = rc_getDouble(rc_getListElement(commonControlExpr, "sigma_init"), "sigma_init",
      RC_VALUE | RC_GT, 0.0, RC_VALUE | RC_DEFAULT, 1.0,
      RC_END);

    stan4bart::initializeStanControlFromExpression(sampler.stanControl, stanControlExpr);
    if (sampler.stanControl.skip == R_NaInt) {
      sampler.stanControl.skip = (2000 - sampler.defaultWarmup) / 1000;
      if (sampler.stanControl.skip < 1) sampler.stanControl.skip = 1;
    }
    
    // tree storage is turned on only for the recorded sampling run
    sampler.keepTrees = rc_getBool(
      Rf_getAttrib(bartControlExpr, Rf_install("keepTrees")), "keepTrees",
      RC_NA | RC_NO, RC_END);
    sampler.bartThin = static_cast<std::size_t>(rc_getInt(
      Rf_getAttrib(bartControlExpr, Rf_install("n.thin")), "n.thin",
      RC_VALUE | RC_GEQ, 1, RC_END));

    dbarts_sampler* bartSampler = bartSamplerFromExpression(bartSamplerExpr,
                                                            "stan4bart_create");
    const dbarts_sampler_info info = bartSamplerInfo(bartSampler);
    std::size_t numChains = info.numChains;
    std::size_t n = info.numObservations;
    sampler.numObservations = n;
    sampler.numTestObservations = info.numTestObservations;
    sampler.numPredictors = info.numPredictors;
    sampler.kIsSampled = info.kIsSampled != 0;
    if (sampler.response.size() != n)
      Rf_error("internal error: the response has " SIZE_T_SPECIFIER " values for " SIZE_T_SPECIFIER " rows",
               sampler.response.size(), n);

    // Every family draws the parametric conditional with WALNUTS over the
    // hand-derived target. Probit is the Gaussian model with actual_aux == 1
    // and the aux dimension absent, conditioned on the latents each draw
    // hands over; logit has no aux dimension either and conditions on the
    // observed response under the Bernoulli-logit likelihood. Each chain's
    // generator is seeded from the fit's seed and the chain's index
    // (chainSeed).
    sampler.chains.resize(numChains);
    for (std::size_t c = 0; c < numChains; ++c) {
      ParametricChain& chain(sampler.chains[c]);
      chain.sampler.reset(new stan4bart::WalnutsSampler(
        stanDataExpr, chainSeed(sampler.stanControl.random_seed, c),
        sampler.stanControl.init_radius, sampler.defaultWarmup,
        sampler.stanControl.adapt_delta, sampler.stanControl.save_raw));
      chain.sampler->setVerbose(sampler.verbose);
      chain.bartOffset.resize(n);
      chain.stanOffset.resize(n);
      if (sampler.logitReference) {
        chain.stanResponse.resize(n);
        chain.stanWeights.resize(n);
      }
      chain.levelMove = sampler.stanControl.level_move;
    }
    for (const std::string& name : sampler.chains[0].sampler->sample_writer.names)
      sampler.parameterNames.push_back(name.c_str());
    static const char thetaPrefix[] = "theta_L.";
    for (std::size_t i = 0; i < sampler.parameterNames.size(); ++i) {
      const char* name = sampler.parameterNames[i];
      if (std::strcmp(name, "aux.1") == 0 ||
          std::strncmp(name, "beta.", 5) == 0 || std::strncmp(name, "gamma.", 6) == 0 ||
          std::strncmp(name, thetaPrefix, sizeof thetaPrefix - 1) == 0)
        sampler.keptRows.push_back(i);
    }
    if (!sampler.coefficientMap.empty()) {
      for (std::size_t i = sampler.parameterNames.size(); i > 0; --i)
        if (std::strncmp(sampler.parameterNames[i - 1], "beta.", 5) == 0) {
          sampler.coefficientRow = i - 1;
          ++sampler.numCoefficients;
        }
      if (sampler.numCoefficients * sampler.numCoefficients != sampler.coefficientMap.size())
        Rf_error("internal error: the coefficient map does not match the coefficients");
      for (ParametricChain& chain : sampler.chains)
        chain.userRow.resize(sampler.parameterNames.size());
    }
    // only now that nothing above can refuse does the fit take the engine
    sampler.bartSampler = bartSampler;
    
    // a verbose control prints the initial summary during creation
    DBARTS_R_CHECK(dbarts_sampler_setVerbose(bartSampler, 0, 100));
    DBARTS_R_CHECK(dbarts_sampler_setTreeStorage(bartSampler, 0, 0));
    
    // every chain starts from the one offset
    double* initialOffset = sampler.chains[0].bartOffset.data();
    if (sampler.userOffset != NULL) {
      if (sampler.offsetType != OFFSET_BART) {
        std::memcpy(initialOffset, sampler.userOffset, n * sizeof(double));
        
        if (bart_offset_init != NULL && sampler.offsetType == OFFSET_DEFAULT)
          for (std::size_t i = 0; i < n; ++i) initialOffset[i] += bart_offset_init[i];
      } else if (bart_offset_init != NULL) {
        std::memcpy(initialOffset, bart_offset_init, n * sizeof(double));
      } else {
        for (std::size_t i = 0; i < n; ++i) initialOffset[i] = 0.0;
      }
    } else {
      if (bart_offset_init != NULL) {
        std::memcpy(initialOffset, bart_offset_init, n * sizeof(double));
      } else {
        for (std::size_t i = 0; i < n; ++i) initialOffset[i] = 0.0;
      }
    }
    for (std::size_t c = 1; c < numChains; ++c)
      sampler.chains[c].bartOffset = sampler.chains[0].bartOffset;
    
    // The response range is fixed before creation, on the R side, and shared
    // by every chain: no offset set here or in a sweep re-derives it.
    DBARTS_R_CHECK(dbarts_sampler_setOffset(bartSampler, initialOffset, false));
    if (!sampler.responseIsBinary())
      DBARTS_R_CHECK(dbarts_sampler_setSigma(bartSampler, sigma_init));

    DBARTS_R_CHECK(dbarts_sampler_sampleTreesFromPrior(bartSampler));

    // Each iteration runs on the chain's own thread: the hook takes the
    // parametric step and the draw callback records the draw and hands it
    // back. The callback reads the channels recorded and those the hand-off
    // needs, and the run stores nothing of its own. Every chain first draws
    // once with the callback alone registered, which takes the first
    // hand-off; the draw is recorded into a one-draw list and dropped.
    unsigned int channels = DBARTS_DRAW_TRAIN | DBARTS_DRAW_VARCOUNT;
    if (sampler.numTestObservations > 0) channels |= DBARTS_DRAW_TEST;
    if (sampler.link == ResponseLink::probit || sampler.logitReference) channels |= DBARTS_DRAW_LATENTS;
    DBARTS_R_CHECK(dbarts_sampler_setDrawCallback(bartSampler, recordDraw, &sampler, channels));
    PROTECT(allocateChainResults(sampler, 1));
    for (ParametricChain& chain : sampler.chains) chain.fitRmse.assign(1, 0.0);
    raiseRunFailure(sampler, dbarts_sampler_run(bartSampler, 0, 1, NULL));

    SEXP compiledExpr = rc_getListElement(commonControlExpr, "compiled_callback");
    if (compiledExpr != R_NilValue)
      sampler.compiledCallback = decodeCompiledCallback(compiledExpr, static_cast<std::size_t>(
        rc_getInt(rc_getListElement(commonControlExpr, "callback_length"), "callback_length",
          RC_VALUE | RC_GEQ, 1, RC_END)));

    if (dbarts_sampler_setSweepHook(bartSampler, stepParametric, &sampler) != DBARTS_OK)
      Rf_error("internal error: the BART sampler does not take a chain's own offset");

    UNPROTECT(2);
    
    return result;
  }
  
  /// Replays every chain's kept trees over \p x_testExpr, a real matrix of the
  /// sampler's predictors: rows x draws x chains, on the original response
  /// scale, since the restored state carries the fit's transform. dbarts
  /// partitions the replay by (chain, draw), so the result is bitwise the same
  /// at every \p numThreadsExpr. A null \p x_testExpr returns NULL once the
  /// handle is known to be live, which is the R-side liveness probe.
  static SEXP predictBART(SEXP bartSamplerExpr, SEXP x_testExpr, SEXP numThreadsExpr)
  {
    dbarts_sampler* fit = bartSamplerFromExpression(bartSamplerExpr, "predictBART");

    if (Rf_isNull(x_testExpr)) return R_NilValue;

    if (!Rf_isReal(x_testExpr)) Rf_error("x.test must be of type real");

    const dbarts_sampler_info info = bartSamplerInfo(fit);

    rc_assertDimConstraints(x_testExpr, "dimensions of x_test", RC_LENGTH | RC_EQ, rc_asRLength(2),
                            RC_NA,
                            RC_VALUE | RC_EQ, static_cast<int>(info.numPredictors),
                            RC_END);
    int numThreads = rc_getInt(numThreadsExpr, "num_threads", RC_VALUE | RC_GEQ, 1, RC_END);
    int* dims = INTEGER(Rf_getAttrib(x_testExpr, R_DimSymbol));

    size_t numChains = info.numChains;
    size_t numSamples = info.numSavedSamples;
    // without kept draws dbarts would write the live trees' n x chains values
    if (numSamples == 0) Rf_error("internal error: the BART sampler holds no kept trees");
    size_t numTestObservations = static_cast<size_t>(dims[0]);

    SEXP result = PROTECT(Rf_allocVector(REALSXP, numTestObservations * numSamples * numChains));
    rc_setDims(result, static_cast<int>(numTestObservations), static_cast<int>(numSamples),
               static_cast<int>(numChains), -1);

    dbarts_predictor_source x_test = dbarts_dense_predictor_source(
      REAL(x_testExpr), numTestObservations, info.numPredictors);
    DBARTS_R_CHECK(dbarts_sampler_predict(fit, &x_test, NULL, static_cast<size_t>(numThreads),
                                          REAL(result)));

    UNPROTECT(1);

    return result;
  }
  
  static SEXP printTrees(SEXP bartSamplerExpr, SEXP chainIndicesExpr, SEXP sampleIndicesExpr, SEXP treeIndicesExpr)
  {
    dbarts_sampler* fit = bartSamplerFromExpression(bartSamplerExpr, "printTrees");
    
    // the BART component is a single forest, so every forest-indexed entry
    // below names forest 0
    dbarts_forest_info forest = DBARTS_FOREST_INFO_INIT;
    dbarts_sampler_info info = DBARTS_SAMPLER_INFO_INIT;
    info.forests = &forest;
    info.forestsLength = 1;
    DBARTS_R_CHECK(dbarts_sampler_getInfo(fit, &info));

    size_t numChains  = info.numChains;
    size_t numSamples = info.numSavedSamples;
    size_t numTrees   = forest.numTrees;

    size_t numChainIndices  = Rf_isNull(chainIndicesExpr)  ? numChains  : rc_getLength(chainIndicesExpr);
    size_t numSampleIndices = Rf_isNull(sampleIndicesExpr) ? numSamples : rc_getLength(sampleIndicesExpr);
    size_t numTreeIndices   = Rf_isNull(treeIndicesExpr)   ? numTrees   : rc_getLength(treeIndicesExpr);

    if (numChainIndices > numChains)
      Rf_error(SIZE_T_SPECIFIER " chains specified but only " SIZE_T_SPECIFIER " in sampler", numChainIndices, numChains);
    if (numSampleIndices > numSamples)
      Rf_error(SIZE_T_SPECIFIER " samples specified but only " SIZE_T_SPECIFIER " in sampler", numSampleIndices, numSamples);
    if (numTreeIndices > numTrees)
      Rf_error(SIZE_T_SPECIFIER " trees specified but only " SIZE_T_SPECIFIER " in sampler", numTreeIndices, numTrees);
    
    size_t* chainIndices  = new size_t[numChainIndices];
    size_t* sampleIndices = new size_t[numSamples];
    size_t* treeIndices   = new size_t[numTreeIndices];
    
    if (Rf_isNull(chainIndicesExpr)) {
      for (size_t i = 0; i < numChains; ++i) chainIndices[i] = i;
    } else {
      int* i_chainIndices = INTEGER(chainIndicesExpr);
      for (size_t i = 0; i < numChainIndices; ++i) chainIndices[i] = static_cast<size_t>(i_chainIndices[i] - 1);
    }
    
    if (Rf_isNull(sampleIndicesExpr)) {
      for (size_t i = 0; i < numSamples; ++i) sampleIndices[i] = i;
    } else {
      int* i_sampleIndices = INTEGER(sampleIndicesExpr);
      for (size_t i = 0; i < numSampleIndices; ++i) sampleIndices[i] = static_cast<size_t>(i_sampleIndices[i] - 1);
    }
    
    if (Rf_isNull(treeIndicesExpr)) {
      for (size_t i = 0; i < numTrees; ++i) treeIndices[i] = i;
    } else {
      int* i_treeIndices = INTEGER(treeIndicesExpr);
      for (size_t i = 0; i < numTreeIndices; ++i) treeIndices[i] = static_cast<size_t>(i_treeIndices[i] - 1);
    }
    
    // the status is raised after the index arrays are freed, since the raise
    // jumps past anything after it
    const dbarts_status status = dbarts_sampler_printTrees(fit, 0, chainIndices, numChainIndices,
      sampleIndices, numSampleIndices, treeIndices, numTreeIndices, 0);

    delete [] treeIndices;
    delete [] sampleIndices;
    delete [] chainIndices;

    DBARTS_R_CHECK(status);

    return R_NilValue;
  }
  
  static SEXP run(SEXP samplerExpr, SEXP numIterExpr, SEXP isWarmupExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("run called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    
    int numIter    = rc_getInt(numIterExpr, "num_iter", RC_VALUE | RC_GEQ, 1, RC_END);
    bool isWarmup  = rc_getBool(isWarmupExpr, "warmup", RC_NA | RC_NO, RC_END);
    std::size_t numChains = sampler.chains.size();
    bool hasRCallback = sampler.callback != R_NilValue;

    CallbackCall callbackCall;
    SEXP callbackResults = R_NilValue;
    unsigned int protectCount = 0;
    if (hasRCallback) {
      PROTECT(buildCallbackCall(sampler, callbackCall));
      // one per chain, allocated at its first result
      callbackResults = PROTECT(rc_newList(numChains));
      protectCount += 2;
    } else if (sampler.compiledCallback.function != NULL) {
      // one per chain, which its draw callback writes
      callbackResults = PROTECT(rc_newList(numChains));
      ++protectCount;
      const std::size_t length = sampler.compiledCallback.length;
      for (std::size_t c = 0; c < numChains; ++c) {
        SEXP results = rc_newReal(length * static_cast<std::size_t>(numIter));
        SET_VECTOR_ELT(callbackResults, c, results);
        std::fill_n(REAL(results), length * static_cast<std::size_t>(numIter), NA_REAL);
        rc_setDims(results, static_cast<int>(length), numIter, -1);
        sampler.chains[c].compiledResults = REAL(results);
      }
    }
    
    // Each chain's buffers hold the phase's draws when the fit keeps them,
    // else a callback's run of them, which it reads when the run returns, or
    // else the latest draw alone. The draws land in R vectors PROTECTed here,
    // so a jump mid-phase - the raise of a run that did not succeed, or a
    // warning a handler turns into an error - leaves nothing for this frame to
    // free.
    const std::size_t runLength = hasRCallback ? callbackRunLength(sampler) : 0;
    std::size_t numStorageSamples = sampler.keepFits ? static_cast<std::size_t>(numIter) :
      hasRCallback ? std::min(static_cast<std::size_t>(numIter), runLength) : 1;
    SEXP bartResultsExpr = PROTECT(allocateChainResults(sampler, numStorageSamples));
    SEXP unwindToken = PROTECT(R_MakeUnwindCont());
    protectCount += 2;
    for (std::size_t c = 0; c < numChains; ++c) {
      ParametricChain& chain(sampler.chains[c]);
      chain.sampler->sample_writer.resize(chain.sampler->num_pars, numStorageSamples);
      chain.fitRmse.assign(static_cast<std::size_t>(numIter), 0.0);
      chain.keptParameters.assign(sampler.keepFits ? 0 :
        static_cast<std::size_t>(numIter) * sampler.keptRows.size(), 0.0);
      chain.failed = false;
      chain.error.clear();
    }
    
    if (sampler.keepTrees)
      DBARTS_R_CHECK(dbarts_sampler_setTreeStorage(sampler.bartSampler, isWarmup ? 0 : 1,
        isWarmup ? 0 : static_cast<std::size_t>(numIter)));
    
    if (sampler.verbose > 0)
      Rprintf("starting %s, %d draws\n", isWarmup ? "warmup" : "sampling", numIter);
    
    // One dbarts run takes the whole phase, unless a progress line or the
    // callback is due sooner: a run's length cannot move a draw. Each line
    // prints before the iteration it counts runs, so a run ends there. After
    // each run the R callback sees every chain's draws of it, chain by chain;
    // a compiled one has seen them already, in the draw callback.
    sampler.isWarmup = isWarmup;
    bool printsProgress = sampler.refresh > 0 && sampler.verbose > 1;
    int iter = 0;
    while (iter < numIter) {
      if (printsProgress && (iter + 1) % sampler.refresh == 0)
        Rprintf("  iter %.3d / %.3d\n", iter + 1, numIter);

      int end = numIter;
      if (sampler.chunkLength > 0)
        end = std::min(end, iter + static_cast<int>(sampler.chunkLength));
      if (printsProgress)
        end = std::min(end, ((iter + 1) / sampler.refresh + 1) * sampler.refresh - 1);
      if (hasRCallback)
        end = std::min(end, iter + static_cast<int>(runLength));

      sampler.chunkBase = static_cast<std::size_t>(iter);
      runChains(sampler, static_cast<std::size_t>(end - iter), unwindToken);

      if (hasRCallback)
        for (std::size_t c = 0; c < numChains; ++c)
          for (int i = iter; i < end; ++i)
            evaluateCallback(sampler, callbackCall, c, i, numIter, callbackResults);
      iter = end;
    }
    clearCompiledResults(sampler);
    
    SEXP resultExpr = PROTECT(rc_newList(numChains));
    ++protectCount;
    // per chain, list(stan, bart, kept_pars, callback, fit_rmse): the
    // first two where the fits are kept, the kept parametric rows where they
    // are not and the model has any, and the callback's where there is one
    const bool hasCallback = callbackResults != R_NilValue;
    for (std::size_t c = 0; c < numChains; ++c) {
      const ParametricChain& chain(sampler.chains[c]);
      const bool hasKept = !chain.keptParameters.empty();
      const std::size_t length = (sampler.keepFits ? 2 : 0) + (hasKept ? 1 : 0) +
        (hasCallback ? 1 : 0) + 1;
      SEXP chainExpr = PROTECT(rc_newList(length));
      SEXP namesExpr = PROTECT(rc_newCharacter(length));
      std::size_t i = 0;
      if (sampler.keepFits) {
        SEXP stanExpr = createStanResultsExpr(chain.sampler->sample_writer);
        SET_VECTOR_ELT(chainExpr, i, stanExpr);
        // the sampler's own rows stay as it reads them
        if (!sampler.coefficientMap.empty())
          for (std::size_t j = 0; j < chain.sampler->sample_writer.num_samples; ++j)
            copyOnUserScale(sampler, chain.sampler->parameterRow(j),
                            REAL(stanExpr) + j * sampler.parameterNames.size());
        SET_STRING_ELT(namesExpr, i++, Rf_mkChar("stan"));
        SET_VECTOR_ELT(chainExpr, i, VECTOR_ELT(bartResultsExpr, c));
        SET_STRING_ELT(namesExpr, i++, Rf_mkChar("bart"));
      }
      if (hasKept) {
        SET_VECTOR_ELT(chainExpr, i, createKeptParametersExpr(sampler, chain, numIter));
        SET_STRING_ELT(namesExpr, i++, Rf_mkChar("kept_pars"));
      }
      if (hasCallback) {
        SET_VECTOR_ELT(chainExpr, i, VECTOR_ELT(callbackResults, c));
        SET_STRING_ELT(namesExpr, i++, Rf_mkChar("callback"));
      }
      SEXP errorExpr = rc_newReal(static_cast<std::size_t>(numIter));
      std::memcpy(REAL(errorExpr), chain.fitRmse.data(), static_cast<std::size_t>(numIter) * sizeof(double));
      SET_VECTOR_ELT(chainExpr, i, errorExpr);
      SET_STRING_ELT(namesExpr, i, Rf_mkChar("fit_rmse"));
      rc_setNames(chainExpr, namesExpr);
      SET_VECTOR_ELT(resultExpr, c, chainExpr);
      UNPROTECT(2);
    }
    
    UNPROTECT(protectCount);
    
    return resultExpr;
  }
  
  static SEXP printInitialSummary(SEXP samplerExpr) {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("printInitialSummary called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    
    // the bart initial summary prints during creation under a verbose
    // control; only the parametric control and the user offset remain here
    Rprintf("stan control:\n");
    printStanControl(sampler.stanControl);

    if (sampler.userOffset != NULL) {
      Rprintf("\nuser offset: %f", sampler.userOffset[0]);
      for (size_t i = 1; i < (sampler.numObservations < 5 ? sampler.numObservations : 5); ++i)
        Rprintf(", %f", sampler.userOffset[i]);
      if (sampler.numObservations > 5) Rprintf("...");
      Rprintf("\n");
      if (sampler.offsetType != OFFSET_DEFAULT) Rprintf("  type: %s\n", userOffsetTypeNames[sampler.offsetType]);
    }
    
    return R_NilValue;
  }
  
  static SEXP disengageAdaptation(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("disengageAdaptation called on NULL external pointer");

    for (ParametricChain& chain : samplerPtr->chains) chain.sampler->freeze();

    return R_NilValue;
  }

  // Each chain's frozen adaptation summaries (tuned step size + diagonal
  // inverse mass), captured by WALNUTS at freeze(), as a list of one
  // list(step_size, inv_mass) per chain; the R warmup-off storage policy
  // surfaces these in place of full per-draw warmup. Valid only after
  // disengageAdaptation has run.
  static SEXP getAdaptationInfo(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("getAdaptationInfo called on NULL external pointer");
    Sampler& sampler(*samplerPtr);

    SEXP result = PROTECT(rc_newList(sampler.chains.size()));
    SEXP namesExpr = PROTECT(rc_newCharacter(2));
    SET_STRING_ELT(namesExpr, 0, Rf_mkChar("step_size"));
    SET_STRING_ELT(namesExpr, 1, Rf_mkChar("inv_mass"));
    for (std::size_t c = 0; c < sampler.chains.size(); ++c) {
      const stan4bart::ParametricSampler& parametric(*sampler.chains[c].sampler);
      SEXP chainExpr = rc_newList(2);
      SET_VECTOR_ELT(result, c, chainExpr);
      rc_setNames(chainExpr, namesExpr);
      SET_VECTOR_ELT(chainExpr, 0, Rf_ScalarReal(parametric.getStepSize()));
      SET_VECTOR_ELT(chainExpr, 1, rc_newReal(parametric.getAdaptDim()));
      parametric.getInvMass(REAL(VECTOR_ELT(chainExpr, 1)));
    }

    UNPROTECT(2);
    return result;
  }

  // Each chain's cumulative leapfrog gradient-evaluation count of the
  // parametric target. Read once after the warmup run and again after the
  // sampling run; the two deltas over their transition counts give mean
  // leapfrog per transition per phase (fit$adaptation$mean_leapfrog).
  // Draw-neutral - a plain counter read.
  static SEXP getEvalCount(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("getEvalCount called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    // R has no 64-bit integer SEXP; a double holds the count exactly well past
    // any realizable eval total (2^53 leapfrog steps).
    SEXP result = PROTECT(rc_newReal(sampler.chains.size()));
    for (std::size_t c = 0; c < sampler.chains.size(); ++c)
      REAL(result)[c] = static_cast<double>(sampler.chains[c].sampler->getEvalCount());
    UNPROTECT(1);
    return result;
  }

  /// Test-only: whether the BART sampler \p bartSamplerExpr takes the shared
  /// level move (drawSharedLevel), TRUE where it answers DBARTS_OK and FALSE
  /// where it answers DBARTS_UNSUPPORTED. Runs one draw with the move asked
  /// at a flat factor, with no level lowered to match, so the sampler is one
  /// built for the question and dropped after it.
  static SEXP levelMoveSupported(SEXP bartSamplerExpr)
  {
    dbarts_sampler* bartSampler = bartSamplerFromExpression(bartSamplerExpr, "levelMoveSupported");
    int status = probeNotRun;
    if (dbarts_sampler_setSweepHook(bartSampler, probeLevelMove, &status) != DBARTS_OK)
      Rf_error("internal error: the BART sampler takes no sweep hook");
    // a warning after the run can jump out of it; the hook, which holds this
    // frame's status, is cleared on either way out
    struct Probe {
      dbarts_sampler* sampler;
      dbarts_status ran;
      dbarts_status cleared;
    } probe = { bartSampler, DBARTS_OK, DBARTS_OK };
    SEXP unwindToken = PROTECT(R_MakeUnwindCont());
    R_UnwindProtect(
      [](void* data) -> SEXP {
        Probe& probe(*static_cast<Probe*>(data));
        probe.ran = dbarts_sampler_run(probe.sampler, 0, 1, NULL);
        return R_NilValue;
      }, &probe,
      [](void* data, Rboolean /* jump */) {
        Probe& probe(*static_cast<Probe*>(data));
        probe.cleared = dbarts_sampler_setSweepHook(probe.sampler, NULL, NULL);
      }, &probe, unwindToken);
    UNPROTECT(1);
    DBARTS_R_CHECK(probe.ran);
    DBARTS_R_CHECK(probe.cleared);
    if (probe.ran != DBARTS_OK) Rf_error("internal error: the BART run stopped early");
    if (status == probeNotRun)
      Rf_error("internal error: the BART sampler ran no sweep for the level move's probe");
    if (status != DBARTS_OK && status != DBARTS_UNSUPPORTED)
      Rf_error("internal error: the shared level move answered %d", status);
    return Rf_ScalarLogical(status == DBARTS_OK);
  }

  /// Raises stan4bart()'s refusal of \p pointerExpr, its callback, where it
  /// is not a compiled callback this stan4bart can call; returns NULL
  /// otherwise.
  static SEXP checkCallback(SEXP pointerExpr)
  {
    checkCompiledCallback(pointerExpr, "callback");
    return R_NilValue;
  }

} // extern "C"

namespace {

void initializeSamplerFromExpression(Sampler& sampler, SEXP commonControlExpr)
{
  sampler.defaultWarmup = rc_getInt(rc_getListElement(commonControlExpr, "warmup"), "warmup",
    RC_VALUE | RC_DEFAULT, 1000,
    RC_END);
  sampler.defaultIter = rc_getInt(rc_getListElement(commonControlExpr, "iter"), "iter",
    RC_VALUE | RC_DEFAULT, 2000,
    RC_END);
  sampler.verbose = rc_getInt(rc_getListElement(commonControlExpr, "verbose"), "verbose",
    RC_VALUE | RC_DEFAULT, 0,
    RC_END);
  sampler.refresh = rc_getInt(rc_getListElement(commonControlExpr, "refresh"), "refresh",
    RC_VALUE | RC_GEQ, 0,
    RC_NA | RC_YES, RC_END);
  if (!stan4bart::responseLinkFromCode(rc_getInt(rc_getListElement(commonControlExpr, "link"), "link",
                                                  RC_END), sampler.link))
    Rf_error("internal error: the control's link must be 0, 1 or 2");
  
  SEXP offsetExpr = rc_getListElement(commonControlExpr, "offset");
  sampler.userOffset = offsetExpr == R_NilValue || rc_getLength(offsetExpr) == 0 || !Rf_isReal(offsetExpr) ? NULL : REAL(offsetExpr);
  
  SEXP responseExpr = rc_getListElement(commonControlExpr, "response");
  if (!Rf_isReal(responseExpr)) Rf_error("internal error: the response is not a real vector");
  sampler.response.assign(REAL(responseExpr), REAL(responseExpr) + rc_getLength(responseExpr));

  SEXP logitReferenceExpr = rc_getListElement(commonControlExpr, "logit_reference");
  sampler.logitReference = logitReferenceExpr != R_NilValue && Rf_asLogical(logitReferenceExpr) == TRUE &&
    sampler.link == ResponseLink::logit;

  SEXP weightsExpr = rc_getListElement(commonControlExpr, "weights");
  if (weightsExpr != R_NilValue && rc_getLength(weightsExpr) > 0) {
    if (!Rf_isReal(weightsExpr) || rc_getLength(weightsExpr) != sampler.response.size())
      Rf_error("internal error: the weights are not a real vector on the response's rows");
    sampler.weights.assign(REAL(weightsExpr), REAL(weightsExpr) + rc_getLength(weightsExpr));
  }
  sampler.weightTotal = sampler.weights.empty() ? static_cast<double>(sampler.response.size()) :
    std::accumulate(sampler.weights.begin(), sampler.weights.end(), 0.0);

  sampler.offsetType = static_cast<UserOffsetType>(
    rc_getInt(rc_getListElement(commonControlExpr, "offset_type"), "offset_type",
     RC_VALUE | RC_DEFAULT, static_cast<int>(OFFSET_DEFAULT),
     RC_END));
  
  if (sampler.refresh == R_NaInt)
    sampler.refresh = 200;

  sampler.keepFits = rc_getBool(rc_getListElement(commonControlExpr, "keep_fits"), "keepFits",
    RC_NA | RC_NO, RC_END);
  SEXP coefficientMapExpr = rc_getListElement(commonControlExpr, "coef_map");
  if (coefficientMapExpr != R_NilValue) {
    if (!Rf_isReal(coefficientMapExpr)) Rf_error("internal error: the coefficient map is not a real matrix");
    const double* map = REAL(coefficientMapExpr);
    sampler.coefficientMap.assign(map, map + Rf_xlength(coefficientMapExpr));
  }
  sampler.callback = rc_getListElement(commonControlExpr, "callback");
  if (sampler.callback != R_NilValue && !Rf_isFunction(sampler.callback))
    Rf_error("callback must be a function or NULL");
  sampler.callbackEnv = rc_getListElement(commonControlExpr, "callbackEnv");
  if (sampler.callbackEnv != R_NilValue && !Rf_isEnvironment(sampler.callbackEnv))
    Rf_error("callbackEnv must be an environment or NULL");
  sampler.callbackTakesThree = rc_getBool(rc_getListElement(commonControlExpr, "callback_three"),
    "callback_three", RC_NA | RC_NO, RC_END);

  sampler.chunkLength = static_cast<std::size_t>(
    rc_getInt(rc_getListElement(commonControlExpr, "chunk"), "chunk",
      RC_VALUE | RC_GEQ, 0, RC_VALUE | RC_DEFAULT, 0, RC_END));
  int failChain = rc_getInt(rc_getListElement(commonControlExpr, "fail_chain"), "fail_chain",
    RC_VALUE | RC_GEQ, 0, RC_VALUE | RC_DEFAULT, 0, RC_END);
  sampler.failChain = failChain > 0 ? static_cast<std::size_t>(failChain - 1) : SIZE_MAX;
  int stopChain = rc_getInt(rc_getListElement(commonControlExpr, "stop_chain"), "stop_chain",
    RC_VALUE | RC_GEQ, 0, RC_END);
  sampler.stopChain = stopChain > 0 ? static_cast<std::size_t>(stopChain - 1) : SIZE_MAX;
}

/// The text a cppXPtr pointer records for a reference argument, \p text, as
/// the declaration written "const T&" or "T&": read up to and including its
/// last '&', so that the parameter name, given or not, is dropped; "T const&"
/// read as "const T&"; a leading "::" on the type's name dropped; and white
/// space removed. Text with no '&' is kept whole, which no expected argument
/// then matches.
std::string normalizeRecordedArgument(const char* text)
{
  std::string type(text);
  const std::size_t ampersand = type.rfind('&');
  const bool isReference = ampersand != std::string::npos;
  if (isReference) type.erase(ampersand);

  const auto isSpace = [](char c) { return std::isspace(static_cast<unsigned char>(c)) != 0; };
  const auto isIdentifier = [](char c) {
    return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
  };
  const auto trim = [&isSpace](std::string& s) {
    s.erase(s.begin(), std::find_if_not(s.begin(), s.end(), isSpace));
    s.erase(std::find_if_not(s.rbegin(), s.rend(), isSpace).base(), s.end());
  };
  trim(type);
  bool isConst = false;
  if (type.compare(0, 5, "const") == 0 && (type.size() == 5 || !isIdentifier(type[5]))) {
    isConst = true;
    type.erase(0, 5);
  } else if (type.size() > 5 && type.compare(type.size() - 5, 5, "const") == 0 &&
             !isIdentifier(type[type.size() - 6])) {
    isConst = true;
    type.erase(type.size() - 5);
  }
  trim(type);
  if (type.compare(0, 2, "::") == 0) type.erase(0, 2);
  type.erase(std::remove_if(type.begin(), type.end(), isSpace), type.end());
  return (isConst ? "const " : "") + type + (isReference ? "&" : "");
}

/// Whether the type and argument texts cppXPtr records, \p typeExpr and
/// \p argsExpr, name stan4bart_callback's type, up to the spellings
/// normalizeRecordedArgument reads alike. cppXPtr records the return type's
/// words one space apart, and cannot compile one with "static" or "inline".
/// Writes the signature as recorded to \p recorded.
bool recordedTypeMatches(SEXP typeExpr, SEXP argsExpr, std::string& recorded)
{
  static const char* const expectedArguments[] = {
    "const stan4bart_draw&", "stan4bart_draw_result&"
  };
  const std::size_t numExpected = sizeof expectedArguments / sizeof expectedArguments[0];
  const char* type = CHAR(STRING_ELT(typeExpr, 0));
  const std::size_t numArguments = static_cast<std::size_t>(XLENGTH(argsExpr));
  recorded.assign(type).append(" f(");
  bool matches = std::strcmp(type, "int") == 0 && numArguments == numExpected;
  for (std::size_t i = 0; i < numArguments; ++i) {
    const char* argument = CHAR(STRING_ELT(argsExpr, static_cast<R_xlen_t>(i)));
    if (i > 0) recorded.append(", ");
    recorded.append(argument);
    if (i < numExpected)
      matches = matches && normalizeRecordedArgument(argument) == expectedArguments[i];
  }
  recorded.append(")");
  return matches;
}

/// The context held by a pointer from stan4bart_makeCallbackPointer, which holds the
/// function's address and the context; cppXPtr's holds nothing, and has R_NilValue for a
/// context.
SEXP heldCallbackContext(SEXP pointerExpr)
{
  SEXP heldExpr = R_ExternalPtrProtected(pointerExpr);
  return TYPEOF(heldExpr) == VECSXP && XLENGTH(heldExpr) == 2 ? VECTOR_ELT(heldExpr, 1) :
    R_NilValue;
}

/// What \p expr is, in the words of an R user and with its article.
const char* describeType(SEXP expr)
{
  switch (TYPEOF(expr)) {
    case LGLSXP: return "a logical vector";
    case INTSXP:
    case REALSXP: return "a numeric vector";
    case CPLXSXP: return "a complex vector";
    case STRSXP: return "a character vector";
    case RAWSXP: return "a raw vector";
    case VECSXP: return Rf_inherits(expr, "data.frame") ? "a data frame" : "a list";
    case CLOSXP:
    case BUILTINSXP:
    case SPECIALSXP: return "a function";
    case ENVSXP: return "an environment";
    case SYMSXP: return "a name";
    case LANGSXP: return "a call";
    case S4SXP: return "an S4 object";
    default: return "an object of another kind";
  }
}

void checkCompiledCallback(SEXP pointerExpr, const char* name)
{
  if (TYPEOF(pointerExpr) != EXTPTRSXP)
    Rf_errorcall(R_NilValue, "'%s' must be an external pointer to a compiled callback", name);
  if (R_ExternalPtrAddr(pointerExpr) == NULL)
    Rf_errorcall(R_NilValue, "'%s' points to no function, as a pointer restored from a saved "
                 "session does; create it again in this session", name);

  SEXP tagExpr = R_ExternalPtrTag(pointerExpr);
  const char* tag = TYPEOF(tagExpr) == SYMSXP ? CHAR(PRINTNAME(tagExpr)) : NULL;
  const std::size_t prefixLength = std::strlen(STAN4BART_CALLBACK_TAG_PREFIX);
  if (tag != NULL && std::strncmp(tag, STAN4BART_CALLBACK_TAG_PREFIX, prefixLength) == 0) {
    if (std::strcmp(tag, STAN4BART_CALLBACK_TAG) != 0)
      Rf_errorcall(R_NilValue, "'%s' was built against version %s of stan4bart's callback.h, "
                   "and this stan4bart takes version %d; rebuild it against the installed "
                   "stan4bart", name, tag + prefixLength, STAN4BART_CALLBACK_MAJOR);
    SEXP contextExpr = heldCallbackContext(pointerExpr);
    if (contextExpr != R_NilValue && TYPEOF(contextExpr) != EXTPTRSXP)
      Rf_errorcall(R_NilValue, "the context of '%s' must be an external pointer or NULL; it is %s",
                   name, describeType(contextExpr));
    return;
  }

  // cppXPtr leaves no tag and records the types as text
  SEXP typeExpr = Rf_getAttrib(pointerExpr, Rf_install("type"));
  SEXP argsExpr = Rf_getAttrib(pointerExpr, Rf_install("args"));
  if (tagExpr == R_NilValue && Rf_isString(typeExpr) && XLENGTH(typeExpr) == 1 &&
      Rf_isString(argsExpr)) {
    std::string recorded;
    if (!recordedTypeMatches(typeExpr, argsExpr, recorded))
      Rf_errorcall(R_NilValue, "'%s' was compiled as '%s', and stan4bart calls "
                   "'int f(const stan4bart_draw& draw, stan4bart_draw_result& result)'", name,
                   recorded.c_str());
    return;
  }

  Rf_errorcall(R_NilValue, "'%s' is an external pointer that stan4bart cannot call; build one "
               "with RcppXPtrUtils::cppXPtr() or with stan4bart_makeCallbackPointer() from "
               "stan4bart/callback.h", name);
}

CompiledCallback decodeCompiledCallback(SEXP pointerExpr, std::size_t length)
{
  CompiledCallback result;
  // the address holds the function's, in R's memory or on cppXPtr's heap
  std::memcpy(&result.function, R_ExternalPtrAddr(pointerExpr), sizeof(stan4bart_callback));
  // the check has left the context NULL or an external pointer
  SEXP contextExpr = heldCallbackContext(pointerExpr);
  result.context = contextExpr == R_NilValue ? NULL : R_ExternalPtrAddr(contextExpr);
  result.length = length;
  return result;
}

SEXP allocateCallbackResults(SEXP firstResult, int numIter)
{
  std::size_t length = rc_getLength(firstResult);
  SEXP result = PROTECT(rc_newReal(length * numIter));
  SEXP existingDims = rc_getDims(firstResult);
  if (existingDims != R_NilValue) {
    SEXP dims = PROTECT(rc_newInteger(rc_getLength(existingDims) + 1));
    for (std::size_t i = 0 ; i < rc_getLength(existingDims); ++i)
      INTEGER(dims)[i] = INTEGER(existingDims)[i];
    INTEGER(dims)[rc_getLength(existingDims)] = numIter;
    Rf_setAttrib(result, R_DimSymbol, dims);
    UNPROTECT(1);
  } else {
    rc_setDims(result, static_cast<int>(length), numIter, -1);
  }
  if (rc_getNames(firstResult) != R_NilValue) {
    SEXP dimNames = PROTECT(rc_newList(rc_getLength(rc_getDims(result))));
    rc_setDimNames(result, dimNames);
    UNPROTECT(1);
    SET_VECTOR_ELT(dimNames, 0, rc_getNames(firstResult));
    SET_VECTOR_ELT(dimNames, 1, R_NilValue);
  } else if (rc_getDimNames(firstResult) != R_NilValue) {
    SEXP dimNames = PROTECT(rc_newList(rc_getLength(rc_getDims(result))));
    rc_setDimNames(result, dimNames);
    UNPROTECT(1);
    SEXP existingDimNames = rc_getDimNames(firstResult);
    for (std::size_t i = 0 ; i < rc_getLength(existingDimNames); ++i)
      SET_VECTOR_ELT(dimNames, i, VECTOR_ELT(existingDimNames, i));
    SET_VECTOR_ELT(dimNames, rc_getLength(existingDimNames), R_NilValue);
    
    SEXP existingDimNamesNames = rc_getNames(existingDimNames);
    if (existingDimNamesNames != R_NilValue) {
      SEXP dimNamesNames = PROTECT(rc_newCharacter(rc_getLength(rc_getDims(result))));
      for (std::size_t i = 0; i < rc_getLength(existingDimNamesNames); ++i) {
        SET_STRING_ELT(dimNamesNames, i, STRING_ELT(existingDimNamesNames, i));
      }
      SET_STRING_ELT(dimNamesNames, rc_getLength(existingDimNamesNames), PROTECT(Rf_mkChar("iterations")));
      rc_setNames(dimNames, dimNamesNames);
      UNPROTECT(2);
    }
  }
  UNPROTECT(1);
  return result;
}

SEXP buildCallbackCall(const Sampler& sampler, CallbackCall& result)
{
  SEXP holder = PROTECT(rc_newList(3));
  result.parameterNames = rc_newCharacter(sampler.parameterNames.size());
  SET_VECTOR_ELT(holder, 1, result.parameterNames);
  for (std::size_t i = 0; i < sampler.parameterNames.size(); ++i)
    SET_STRING_ELT(result.parameterNames, i, Rf_mkChar(sampler.parameterNames[i]));

  result.drawNames = rc_newCharacter(DRAW_NUM_FIELDS);
  SET_VECTOR_ELT(holder, 2, result.drawNames);
  for (int i = 0; i < DRAW_NUM_FIELDS; ++i)
    SET_STRING_ELT(result.drawNames, i, Rf_mkChar(drawFieldNames[i]));

  static_assert(DRAW_NUM_THREE_ARGUMENTS == 3, "Rf_lang4 below takes three arguments");
  result.call = sampler.callbackTakesThree ?
    Rf_lang4(sampler.callback, R_NilValue, R_NilValue, R_NilValue) :
    Rf_lang2(sampler.callback, R_NilValue);
  SET_VECTOR_ELT(holder, 0, result.call);
  result.arguments = CDR(result.call);
  UNPROTECT(1);
  return holder;
}

void evaluateCallback(Sampler& sampler, const CallbackCall& call, std::size_t chainIndex,
                      int iter, int numIter, SEXP callbackResults)
{
  const ParametricChain& chain(sampler.chains[chainIndex]);
  const std::size_t slot = static_cast<std::size_t>(iter) % sampler.storageLength;
  const int iteration = static_cast<int>(fitIteration(sampler, static_cast<std::size_t>(iter)));

  // a list holding the draw's values, which the call protects once set
  SEXP values = PROTECT(rc_newList(sampler.callbackTakesThree ? DRAW_NUM_THREE_ARGUMENTS
                                                              : DRAW_NUM_FIELDS));
  SEXP train = rc_newReal(sampler.numObservations);
  SET_VECTOR_ELT(values, DRAW_YHAT_TRAIN, train);
  std::memcpy(REAL(train), chain.results.train + slot * sampler.numObservations,
              sampler.numObservations * sizeof(double));
  if (sampler.numTestObservations > 0) {
    SEXP test = rc_newReal(sampler.numTestObservations);
    SET_VECTOR_ELT(values, DRAW_YHAT_TEST, test);
    std::memcpy(REAL(test), chain.results.test + slot * sampler.numTestObservations,
                sampler.numTestObservations * sizeof(double));
  }
  SEXP parameters = rc_newReal(Rf_xlength(call.parameterNames));
  SET_VECTOR_ELT(values, DRAW_PARAMETERS, parameters);
  copyOnUserScale(sampler, chain.sampler->parameterRow(slot), REAL(parameters));
  rc_setNames(parameters, call.parameterNames);

  if (sampler.callbackTakesThree) {
    SEXP cell = call.arguments;
    for (int i = 0; i < DRAW_NUM_THREE_ARGUMENTS; ++i, cell = CDR(cell))
      SETCAR(cell, VECTOR_ELT(values, i));
  } else {
    SET_VECTOR_ELT(values, DRAW_CHAIN, Rf_ScalarInteger(static_cast<int>(chainIndex + 1)));
    SET_VECTOR_ELT(values, DRAW_ITERATION, Rf_ScalarInteger(iteration));
    SET_VECTOR_ELT(values, DRAW_IS_WARMUP, Rf_ScalarLogical(sampler.isWarmup));
    rc_setNames(values, call.drawNames);
    SETCAR(call.arguments, values);
  }
  UNPROTECT(1);

  PROTECT_INDEX resultIndex;
  SEXP iterResult = Rf_eval(call.call, sampler.callbackEnv);
  PROTECT_WITH_INDEX(iterResult, &resultIndex);
  if (Rf_isFactor(iterResult))
    Rf_errorcall(R_NilValue, "callback returned a factor at chain " SIZE_T_SPECIFIER
                 ", iteration %d; it must return a numeric vector or NULL",
                 chainIndex + 1, iteration);
  switch (TYPEOF(iterResult)) {
    case NILSXP:
    case REALSXP:
    break;
    case INTSXP:
    case LGLSXP:
    REPROTECT(iterResult = Rf_coerceVector(iterResult, REALSXP), resultIndex);
    break;
    default:
    Rf_errorcall(R_NilValue, "callback returned a %s at chain " SIZE_T_SPECIFIER
                 ", iteration %d; it must return a numeric vector or NULL",
                 Rf_type2char(TYPEOF(iterResult)), chainIndex + 1, iteration);
  }

  // the results are sized by the first, so every later one must match it
  const std::size_t length = static_cast<std::size_t>(Rf_xlength(iterResult));
  if (sampler.callbackLength == SIZE_MAX) sampler.callbackLength = length;
  if (length != sampler.callbackLength)
    Rf_errorcall(R_NilValue, "callback returned " SIZE_T_SPECIFIER " %s at chain "
                 SIZE_T_SPECIFIER ", iteration %d, where its first result had "
                 SIZE_T_SPECIFIER "; every result must have the same length",
                 length, length == 1 ? "value" : "values", chainIndex + 1, iteration,
                 sampler.callbackLength);

  if (length > 0) {
    SEXP results = VECTOR_ELT(callbackResults, chainIndex);
    if (results == R_NilValue) {
      results = allocateCallbackResults(iterResult, numIter);
      SET_VECTOR_ELT(callbackResults, chainIndex, results);
    }
    std::memcpy(REAL(results) + static_cast<std::size_t>(iter) * length, REAL(iterResult),
                length * sizeof(double));
  }
  UNPROTECT(1);
}

}

#if __cplusplus >= 202002L
#  include <bit>
#else
#  include <cstring>

namespace std {

#  if __cplusplus >= 201103L
#    include <type_traits>

template <class To, class From>
typename std::enable_if<
  sizeof(To) == sizeof(From) &&
  std::is_trivially_copyable<From>::value &&
  std::is_trivially_copyable<To>::value,
  To>::type
// constexpr support needs compiler magic
bit_cast(const From& src) noexcept
{
  static_assert(std::is_trivially_constructible<To>::value,
    "This implementation additionally requires destination type to be trivially constructible");

  To dst;
  memcpy(&dst, &src, sizeof(To));
  return dst;
}

#  else

// We are only using this to cast function pointers, which are trivially copiable.
// is_trivially_copyable is compiler specific and isn't worth trying to drop in
// an implementation.
template <class To, class From>
To
bit_cast(const From& src)
{
  To dst;
  memcpy(&dst, &src, sizeof(To));
  return dst;
}

#  endif

}

#endif

namespace {

  // Load-time version handshake, run before any other dbarts entry point so a
  // mismatch is the first failure seen. major must match (incompatible-change
  // component) and the installed minor must be at least the one stan4bart was
  // built against (additive component). The stubs resolve each symbol through
  // R_GetCCallable on first call, so against a pre-rework dbarts these accessor
  // lookups themselves fail here with a missing-symbol error.
  void checkDbartsAPIVersion()
  {
    int major = dbarts_apiMajorVersion();
    int minor = dbarts_apiMinorVersion();
    if (major != DBARTS_C_API_MAJOR || minor < DBARTS_C_API_MINOR)
      Rf_error("stan4bart was built against dbarts C API version %d.%d but the "
               "installed dbarts provides %d.%d, or the two carry different "
               "entry-point signatures; reinstall or rebuild stan4bart against "
               "the installed dbarts",
               DBARTS_C_API_MAJOR, DBARTS_C_API_MINOR, major, minor);
  }
}

extern "C" {

static void samplerFinalizer(SEXP samplerExpr)
{
  Sampler* sampler = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
  
  if (sampler == NULL) return;
  
  if (activeSamplers->find(samplerExpr) == activeSamplers->end()) return;
  
  activeSamplers->erase(samplerExpr);
  
  delete sampler;
  
  R_ClearExternalPtr(samplerExpr);
}

static SEXP finalize(void)
{
  for (PointerSet::iterator it = activeSamplers->begin(); it != activeSamplers->end(); ) {
    SEXP samplerExpr = *it;
    Sampler* sampler = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    
    delete sampler;
    PointerSet::iterator prev = it;
    ++it;
    activeSamplers->erase(prev);
    R_ClearExternalPtr(samplerExpr);
  }
      
  delete activeSamplers;
  
  return R_NilValue;
}

} // extern "C"

namespace {
  /// The .Call boundary of one entry point: calls it and turns a C++ exception
  /// it lets out into an R error. Nothing else catches one - R's own frames
  /// lie between an entry point and any C++ caller - so without this an
  /// exception thrown anywhere below, the parametric model's refusal of a
  /// non-finite log density among them, ends the R process. The message is
  /// copied out and the handler left before the error is raised: Rf_error
  /// leaves by a long jump, which must not cross a live exception.
  template <auto function> struct Guarded;
  template <typename... Arguments, SEXP (*function)(Arguments...)>
  struct Guarded<function> {
    static SEXP call(Arguments... arguments) {
      static char message[1024];
      try {
        return function(arguments...);
      } catch (const std::exception& e) {
        snprintf(message, sizeof message, "%s", e.what());
      } catch (...) {
        snprintf(message, sizeof message, "%s", "a C++ exception of unknown type");
      }
      Rf_error("%s", message);
      return R_NilValue; // not reached
    }
  };
}

extern "C" {

#define DEF_FUNC(_N_, _F_, _A_) { _N_, std::bit_cast<DL_FUNC>(&Guarded<&_F_>::call), _A_ }

static R_CallMethodDef R_callMethods[] = {
  DEF_FUNC("stan4bart_create", createSampler, 5),
  DEF_FUNC("stan4bart_run", run, 3),
  DEF_FUNC("stan4bart_printInitialSummary", printInitialSummary, 1),
  DEF_FUNC("stan4bart_disengageAdaptation", disengageAdaptation, 1),
  DEF_FUNC("stan4bart_getAdaptationInfo", getAdaptationInfo, 1),
  DEF_FUNC("stan4bart_getEvalCount", getEvalCount, 1),
  DEF_FUNC("stan4bart_finalize", finalize, 0),
  DEF_FUNC("stan4bart_predictBART", predictBART, 3),
  DEF_FUNC("stan4bart_printTrees", printTrees, 4),
  DEF_FUNC("stan4bart_checkCallback", checkCallback, 1),
  DEF_FUNC("stan4bart_testCallback", stan4bart_testCallback, 1),
  DEF_FUNC("stan4bart_logdensity_grad", stan4bart_logdensity_grad, 2),
  DEF_FUNC("stan4bart_stored_row", stan4bart_stored_row, 3),
  DEF_FUNC("stan4bart_initial_position", stan4bart_initial_position, 3),
  DEF_FUNC("stan4bart_unit_metric_step", stan4bart_unit_metric_step, 2),
  DEF_FUNC("stan4bart_level_factor", stan4bart_level_factor, 3),
  DEF_FUNC("stan4bart_level_move_check", stan4bart_level_move_check, 4),
  DEF_FUNC("stan4bart_ridge_move_check", stan4bart_ridge_move_check, 3),
  DEF_FUNC("stan4bart_level_move_supported", levelMoveSupported, 1),
  {NULL, NULL, 0}
};

#undef DEF_FUNC

void attribute_visible R_init_stan4bart(DllInfo *info) {
  R_registerRoutines(info, NULL, R_callMethods, NULL, NULL);
  R_useDynamicSymbols(info, static_cast<Rboolean>(FALSE));
  
  checkDbartsAPIVersion();

  activeSamplers = new PointerSet(&compareExternalPointers);
}

} // extern "C"

