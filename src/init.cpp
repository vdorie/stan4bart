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

#include <algorithm> // min
#include <cstdint>
#include <cstring> // memcpy
#include <exception>
#include <memory> // unique_ptr
#include <set> // external pointers set
#include <stdexcept> // runtime_error
#include <vector>

#include <rc/util.h>
#include <rc/bounds.h>

#include <dbarts/dbarts.h>

#include "bart_util.hpp"
#include "parametric_sampler.hpp"
#include "walnuts_sampler.hpp"

// Gate surface (src/logdensity_export.cpp): internal .Call entries used by
// inst/tinytest/test-17-gradient.R.
extern "C" SEXP stan4bart_logdensity_grad(SEXP dataExpr, SEXP parExpr);
extern "C" SEXP stan4bart_initial_position(SEXP dataExpr, SEXP seedExpr, SEXP radiusExpr);
extern "C" SEXP stan4bart_unit_metric_step(SEXP dataExpr, SEXP parExpr);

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
  
  const char* const userOffsetTypeNames[] = {
    "default",
    "fixef",
    "ranef",
    "bart",
    "parametric"
  };
  
  // THE HANDLE: a dbarts_sampler* is the address in an R dbartsSampler
  // object's external pointer (dbarts.h has no creation entry), read here with
  // R_ExternalPtrAddr. A null address is the state a saveRDS/readRDS round trip
  // leaves behind, and is refused rather than dereferenced - which is what
  // makes the R-side liveness probe (bart_pointer_is_live, generics.R) work.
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
    /// Where the draw callback records the phase in progress.
    stan4bart::BartResultBuffers results;
    /// The message of the failure that stopped this chain, empty when none
    /// has: a fixed buffer, so that recording it cannot throw.
    char error[256];

    ParametricChain() : results() { error[0] = '\0'; }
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
    bool responseIsBinary;
    const double* userOffset;
    UserOffsetType offsetType;
    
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
    SEXP callback;
    SEXP callbackEnv;

    /// The iterations a run takes when no progress line or callback ends it
    /// sooner; 0 for a whole phase. Set only by tests, through the
    /// stan4bart.chunk option, since the length cannot move a draw.
    std::size_t chunkLength;
    /// The chain whose parametric step throws at its first iteration, or
    /// SIZE_MAX for none. Set only by tests, through the
    /// stan4bart.fail_chain option.
    std::size_t failChain;

    std::vector<ParametricChain> chains;

    /// The phase in progress, set on the main thread before each run.
    bool isWarmup;
    /// The phase iteration of the run's first draw.
    std::size_t chunkBase;
    
    Sampler() :
      userOffset(NULL), offsetType(OFFSET_DEFAULT), bartSampler(NULL),
      numObservations(0), numTestObservations(0), numPredictors(0),
      bartThin(1), kIsSampled(false), keepTrees(false), keepFits(true),
      callback(R_NilValue), callbackEnv(R_NilValue), chunkLength(0),
      failChain(SIZE_MAX), isWarmup(true), chunkBase(0)
    {
    }
    ~Sampler() {
      // first, so that no run can reach the chains it would call into
      if (bartSampler != NULL) dbarts_sampler_destroy(bartSampler);
    }
  };
  
  void initializeSamplerFromExpression(Sampler& sampler, SEXP commonControlExpr);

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
    snprintf(chain.error, sizeof chain.error, "%s", message);
    return -1;
  }

  /// Hands a BART draw to the chain's parametric part: fit, the draw less the
  /// offset it was drawn under, becomes its offset, and a binary response's
  /// latents its response. latents is NULL off a binary response.
  void handOff(const Sampler& sampler, ParametricChain& chain, const double* fit,
               const double* latents)
  {
    std::size_t n = sampler.numObservations;
    if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_BART) {
      // the user's offset replaces the BART part
      std::memcpy(chain.stanOffset.data(), sampler.userOffset, n * sizeof(double));
    } else {
      std::memcpy(chain.stanOffset.data(), fit, n * sizeof(double));
      if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_DEFAULT)
        for (std::size_t j = 0; j < n; ++j) chain.stanOffset[j] += sampler.userOffset[j];
    }
    chain.sampler->setOffset(chain.stanOffset.data());
    if (latents != NULL) chain.sampler->setResponse(latents);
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

  /// The sweep hook. Before the first sweep of each iteration's n.thin it
  /// takes the chain's parametric step and puts the BART chain on what that
  /// drew: the parametric mean as its offset and, for a continuous response,
  /// the residual standard deviation. Nothing here calls R.
  int stepParametric(void* context, dbarts_chain_view* view, std::size_t sweepIndex,
                     int /* isBurnIn */) noexcept
  {
    Sampler& sampler(*static_cast<Sampler*>(context));
    if (sweepIndex % sampler.bartThin != 0) return 0;
    ParametricChain& chain(sampler.chains[view->chainIndex]);
    try {
      if (view->chainIndex == sampler.failChain)
        throw std::runtime_error("a failure forced for testing");
      stan4bart::ParametricSampler& parametric(*chain.sampler);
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
      if (!sampler.responseIsBinary && view->setSigma(view, parametric.getSigma()) < 0)
        return recordFailure(chain, "the parametric part drew a residual standard deviation "
                                "that is not finite and positive");
      if (sampler.keepFits) parametric.sample_writer.increment();
      if (view->setOffset(view, chain.bartOffset.data()) < 0)
        return recordFailure(chain, "the parametric part drew a mean that is not finite");
    } catch (const std::exception& e) {
      return recordFailure(chain, e.what());
    } catch (...) {
      return recordFailure(chain, "a C++ exception of unknown type");
    }
    return 0;
  }

  /// The draw callback, at the draw that ends each iteration: records it, the
  /// fit less the offset it was drawn under, and hands it to the chain's
  /// parametric part. Nothing here calls R.
  int recordDraw(void* context, const dbarts_draw* draw) noexcept
  {
    Sampler& sampler(*static_cast<Sampler*>(context));
    ParametricChain& chain(sampler.chains[draw->chainIndex]);
    try {
      const std::size_t n = sampler.numObservations;
      const std::size_t slot = sampler.keepFits ? sampler.chunkBase + draw->drawIndex : 0;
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

      handOff(sampler, chain, fit, draw->latents);
    } catch (const std::exception& e) {
      return recordFailure(chain, e.what());
    } catch (...) {
      return recordFailure(chain, "a C++ exception of unknown type");
    }
    return 0;
  }

  /// Raises the failure of the lowest-numbered chain that failed, if any did.
  void raiseChainFailure(const Sampler& sampler)
  {
    for (std::size_t c = 0; c < sampler.chains.size(); ++c)
      if (sampler.chains[c].error[0] != '\0')
        Rf_error("chain " SIZE_T_SPECIFIER ": %s", c + 1, sampler.chains[c].error);
  }

  /// A callback's results over numIter iterations, shaped and named after its
  /// first, unprotected on return.
  SEXP allocateCallbackResults(SEXP firstResult, int numIter);

  /// Evaluates the user's callback on the chain's draw at the phase's
  /// iteration iter and stores what it returns in the chain's slot of
  /// callbackResults. The arguments are the callback call's own vectors.
  void evaluateCallback(const Sampler& sampler, std::size_t chainIndex, int iter, int numIter,
                        SEXP callbackClosure, SEXP yhatTrain, SEXP yhatTest, SEXP stanPars,
                        SEXP callbackResults);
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
    std::size_t numChains = dbarts_sampler_numChains(bartSampler);
    std::size_t n = dbarts_sampler_numObservations(bartSampler);
    sampler.numObservations = n;
    sampler.numTestObservations =
      dbarts_sampler_numTestObservations(bartSampler);
    sampler.numPredictors = dbarts_sampler_numPredictors(bartSampler);

    // Both families draw the parametric conditional with WALNUTS over the
    // hand-derived target: binary is the same model with actual_aux == 1 and
    // the aux dimension absent, conditioned on the probit latents each draw
    // hands over. Each chain's generator is seeded from the fit's seed and
    // the chain's index (chainSeed).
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
    }
    // only now that nothing above can refuse does the fit take the engine
    sampler.bartSampler = bartSampler;
    
    // a verbose control prints the initial summary during creation
    dbarts_sampler_setVerbose(bartSampler, 0, 100);
    dbarts_sampler_setTreeStorage(bartSampler, 0, 0);
    sampler.kIsSampled = dbarts_sampler_kIsSampled(bartSampler) != 0;
    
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
    dbarts_sampler_setOffset(bartSampler, initialOffset, false);
    if (!sampler.responseIsBinary)
      dbarts_sampler_setSigma(bartSampler, sigma_init);

    dbarts_sampler_sampleTreesFromPrior(bartSampler);
    
    // Every chain draws once before running, with no hook registered, and
    // takes its first hand-off here. Only the training fits are needed, on
    // R's transient stack, so a raise from the run frees them with the call.
    double* firstDraws = reinterpret_cast<double*>(R_alloc(n * numChains, sizeof(double)));
    dbarts_results firstResults = DBARTS_RESULTS_INIT;
    firstResults.train = firstDraws;
    dbarts_sampler_run(bartSampler, 0, 1, &firstResults);
    
    double* latents = NULL;
    if (sampler.responseIsBinary) {
      latents = reinterpret_cast<double*>(R_alloc(n * numChains, sizeof(double)));
      dbarts_sampler_getLatents(bartSampler, latents);
    }
    for (std::size_t c = 0; c < numChains; ++c) {
      ParametricChain& chain(sampler.chains[c]);
      double* fit = firstDraws + c * n;
      for (std::size_t j = 0; j < n; ++j) fit[j] -= chain.bartOffset[j];
      handOff(sampler, chain, fit, latents != NULL ? latents + c * n : NULL);
    }

    // From here on each iteration runs on the chain's own thread: the hook
    // takes the parametric step and the draw callback records the draw and
    // hands it back. The callback reads the channels recorded and those the
    // hand-off needs, and the run stores nothing of its own.
    if (dbarts_sampler_setSweepHook(bartSampler, stepParametric, &sampler) == 0)
      Rf_error("internal error: the BART sampler does not take a chain's own offset");
    unsigned int channels = DBARTS_DRAW_TRAIN | DBARTS_DRAW_VARCOUNT;
    if (sampler.numTestObservations > 0) channels |= DBARTS_DRAW_TEST;
    if (sampler.responseIsBinary) channels |= DBARTS_DRAW_LATENTS;
    dbarts_sampler_setDrawCallback(bartSampler, recordDraw, &sampler, channels);

    UNPROTECT(1);
    
    return result;
  }
  
  static SEXP predictBART(SEXP bartSamplerExpr, SEXP x_testExpr, SEXP offset_testExpr)
  {
    dbarts_sampler* fit = bartSamplerFromExpression(bartSamplerExpr, "predictBART");
        
    if (Rf_isNull(x_testExpr)) return R_NilValue;
    
    if (!Rf_isReal(x_testExpr)) Rf_error("x.test must be of type real");
    
    rc_assertDimConstraints(x_testExpr, "dimensions of x_test", RC_LENGTH | RC_EQ, rc_asRLength(2),
                            RC_NA,
                            RC_VALUE | RC_EQ, static_cast<int>(dbarts_sampler_numPredictors(fit)),
                            RC_END);
    int* dims = INTEGER(Rf_getAttrib(x_testExpr, R_DimSymbol));
    
    size_t numChains = dbarts_sampler_numChains(fit);
    size_t numSavedSamples = dbarts_sampler_numSavedSamples(fit);
    bool usesSavedTrees = numSavedSamples > 0;
    size_t numSamples = usesSavedTrees ? numSavedSamples : 1;
    size_t numTestObservations = static_cast<size_t>(dims[0]);
    
    double* testOffset = NULL;
    if (!Rf_isNull(offset_testExpr)) {
      if (!Rf_isReal(offset_testExpr)) Rf_error("offset.test must be of type real");
      if (rc_getLength(offset_testExpr) != 1 || !ISNA(REAL(offset_testExpr)[0])) {
        if (rc_getLength(offset_testExpr) != numTestObservations) Rf_error("length of offset.test must equal number of rows in x.test");
        testOffset = REAL(offset_testExpr);
      }
    }
    
    SEXP result = PROTECT(Rf_allocVector(REALSXP, numTestObservations * numSamples * numChains));
    if (usesSavedTrees) {
      if (numChains <= 1)
        rc_setDims(result, static_cast<int>(numTestObservations), static_cast<int>(numSamples), -1);
      else
        rc_setDims(result, static_cast<int>(numTestObservations), static_cast<int>(numSamples), static_cast<int>(numChains), -1);
    } else {
      if (numChains > 1)
        rc_setDims(result, static_cast<int>(numTestObservations), static_cast<int>(numChains), -1);
    }
    
    // predictions arrive on the original response scale: the restored state
    // carries the fit's transform, so no R-side rescaling remains
    dbarts_predictor_source x_test = dbarts_dense_predictor_source(
      REAL(x_testExpr), numTestObservations, dbarts_sampler_numPredictors(fit));
    dbarts_sampler_predict(fit, &x_test, testOffset, 0, REAL(result));
    
    UNPROTECT(1);
    
    return result;
  }
  
  static SEXP printTrees(SEXP bartSamplerExpr, SEXP chainIndicesExpr, SEXP sampleIndicesExpr, SEXP treeIndicesExpr)
  {
    dbarts_sampler* fit = bartSamplerFromExpression(bartSamplerExpr, "printTrees");
    
    size_t numChains  = dbarts_sampler_numChains(fit);
    size_t numSamples = dbarts_sampler_numSavedSamples(fit);
    // the BART component is a single forest, so every forest-indexed entry
    // below names forest 0
    size_t numTrees   = dbarts_sampler_numTrees(fit, 0);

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
    
    dbarts_sampler_printTrees(fit, 0, chainIndices, numChainIndices, sampleIndices, numSampleIndices, treeIndices, numTreeIndices, 0);

    delete [] treeIndices;
    delete [] sampleIndices;
    delete [] chainIndices;
    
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
    bool hasCallback = sampler.callback != R_NilValue;

    SEXP callbackClosure = R_NilValue;
    SEXP yhat_train = R_NilValue;
    SEXP yhat_test = R_NilValue;
    SEXP stan_pars = R_NilValue;
    SEXP callbackResults = R_NilValue;
    unsigned int protectCount = 0;
    if (hasCallback) {
      const stan4bart::ParametricSampler& parametric(*sampler.chains[0].sampler);
      yhat_train = PROTECT(rc_newReal(sampler.numObservations));
      ++protectCount;
      if (sampler.numTestObservations > 0) {
        yhat_test = PROTECT(rc_newReal(sampler.numTestObservations));
        ++protectCount;
      }
      stan_pars = PROTECT(rc_newReal(parametric.num_pars));
      ++protectCount;
      SEXP stan_par_names = PROTECT(rc_newCharacter(parametric.num_pars));
      ++protectCount;
      std::size_t pos = 0;
      for (std::size_t i = 0; i < parametric.sample_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(parametric.sample_names[i].c_str()));
      for (std::size_t i = 0; i < parametric.sampler_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(parametric.sampler_names[i].c_str()));
      for (std::size_t i = 0; i < parametric.constrained_param_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(parametric.constrained_param_names[i].c_str()));
      rc_setNames(stan_pars, stan_par_names);
        
      callbackClosure = PROTECT(Rf_lang4(sampler.callback, yhat_train, yhat_test, stan_pars));
      ++protectCount;
      // one per chain, allocated at the callback's first result
      callbackResults = PROTECT(rc_newList(numChains));
      ++protectCount;
    }
    
    // The draws land in R vectors PROTECTed here, so a dbarts entry that
    // raises mid-phase - an interrupt, or a warning a handler turns into an
    // error - leaves nothing for this frame to free.
    std::size_t numStorageSamples = sampler.keepFits ? numIter : 1;
    SEXP bartResultsExpr = PROTECT(rc_newList(numChains));
    ++protectCount;
    for (std::size_t c = 0; c < numChains; ++c) {
      SET_VECTOR_ELT(bartResultsExpr, c, stan4bart::allocateBartResultsExpr(
        sampler.numObservations, sampler.numPredictors, sampler.numTestObservations,
        numStorageSamples, sampler.kIsSampled));
      ParametricChain& chain(sampler.chains[c]);
      chain.results = stan4bart::bartResultBuffers(VECTOR_ELT(bartResultsExpr, c));
      chain.sampler->sample_writer.resize(chain.sampler->num_pars, numStorageSamples);
      chain.error[0] = '\0';
    }
    
    if (sampler.keepTrees)
      dbarts_sampler_setTreeStorage(sampler.bartSampler, isWarmup ? 0 : 1,
                                   isWarmup ? 0 : static_cast<std::size_t>(numIter));
    
    if (sampler.verbose > 0)
      Rprintf("starting %s, %d draws\n", isWarmup ? "warmup" : "sampling", numIter);
    
    // One dbarts run takes the whole phase, unless a progress line or the
    // callback is due sooner: a run's length cannot move a draw. Each line
    // prints before the iteration it counts runs, so a run ends there.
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
      if (hasCallback) end = iter + 1;

      sampler.chunkBase = static_cast<std::size_t>(iter);
      dbarts_sampler_run(sampler.bartSampler, 0, static_cast<std::size_t>(end - iter), NULL);
      raiseChainFailure(sampler);

      if (hasCallback)
        for (std::size_t c = 0; c < numChains; ++c)
          evaluateCallback(sampler, c, iter, numIter, callbackClosure, yhat_train, yhat_test,
                           stan_pars, callbackResults);
      iter = end;
    }
    
    // per chain, list(stan, bart, callback) with the callback's only where
    // there is one, or list(callback) when the fits are not kept
    SEXP resultExpr = PROTECT(rc_newList(numChains));
    ++protectCount;
    static const char* const chainResultNames[] = { "stan", "bart", "callback" };
    std::size_t first = sampler.keepFits ? 0 : 2;
    std::size_t last = sampler.keepFits && !hasCallback ? 2 : 3;
    for (std::size_t c = 0; c < numChains; ++c) {
      SEXP chainExpr = rc_newList(last - first);
      SET_VECTOR_ELT(resultExpr, c, chainExpr);
      SEXP namesExpr = PROTECT(rc_newCharacter(last - first));
      for (std::size_t i = first; i < last; ++i)
        SET_STRING_ELT(namesExpr, i - first, Rf_mkChar(chainResultNames[i]));
      rc_setNames(chainExpr, namesExpr);
      UNPROTECT(1);
      if (sampler.keepFits) {
        SET_VECTOR_ELT(chainExpr, 0, createStanResultsExpr(sampler.chains[c].sampler->sample_writer));
        SET_VECTOR_ELT(chainExpr, 1, VECTOR_ELT(bartResultsExpr, c));
      }
      if (last == 3)
        SET_VECTOR_ELT(chainExpr, 2 - first,
                       hasCallback ? VECTOR_ELT(callbackResults, c) : R_NilValue);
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
  sampler.responseIsBinary = rc_getBool(rc_getListElement(commonControlExpr, "is_binary"), "responseIsBinary",
    RC_NA | RC_NO, RC_END);
  
  SEXP offsetExpr = rc_getListElement(commonControlExpr, "offset");
  sampler.userOffset = offsetExpr == R_NilValue || rc_getLength(offsetExpr) == 0 || !Rf_isReal(offsetExpr) ? NULL : REAL(offsetExpr);
  
  sampler.offsetType = static_cast<UserOffsetType>(
    rc_getInt(rc_getListElement(commonControlExpr, "offset_type"), "offset_type",
     RC_VALUE | RC_DEFAULT, static_cast<int>(OFFSET_DEFAULT),
     RC_END));
  
  if (sampler.refresh == R_NaInt)
    sampler.refresh = 200;

  sampler.keepFits = rc_getBool(rc_getListElement(commonControlExpr, "keep_fits"), "keepFits",
    RC_NA | RC_NO, RC_END);
  sampler.callback = rc_getListElement(commonControlExpr, "callback");
  if (sampler.callback != R_NilValue && !Rf_isFunction(sampler.callback))
    Rf_error("callback must be a function or NULL");
  sampler.callbackEnv = rc_getListElement(commonControlExpr, "callbackEnv");
  if (sampler.callbackEnv != R_NilValue && !Rf_isEnvironment(sampler.callbackEnv))
    Rf_error("callbackEnv must be an environment or NULL");

  sampler.chunkLength = static_cast<std::size_t>(
    rc_getInt(rc_getListElement(commonControlExpr, "chunk"), "chunk",
      RC_VALUE | RC_GEQ, 0, RC_VALUE | RC_DEFAULT, 0, RC_END));
  int failChain = rc_getInt(rc_getListElement(commonControlExpr, "fail_chain"), "fail_chain",
    RC_VALUE | RC_GEQ, 0, RC_VALUE | RC_DEFAULT, 0, RC_END);
  sampler.failChain = failChain > 0 ? static_cast<std::size_t>(failChain - 1) : SIZE_MAX;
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

void evaluateCallback(const Sampler& sampler, std::size_t chainIndex, int iter, int numIter,
                      SEXP callbackClosure, SEXP yhatTrain, SEXP yhatTest, SEXP stanPars,
                      SEXP callbackResults)
{
  const ParametricChain& chain(sampler.chains[chainIndex]);
  std::size_t slot = sampler.keepFits ? static_cast<std::size_t>(iter) : 0;
  std::memcpy(REAL(yhatTrain), chain.results.train + slot * sampler.numObservations,
              sampler.numObservations * sizeof(double));
  if (yhatTest != R_NilValue)
    std::memcpy(REAL(yhatTest), chain.results.test + slot * sampler.numTestObservations,
                sampler.numTestObservations * sizeof(double));
  // the row the iteration's parametric step wrote, behind the writer when it
  // moves on
  chain.sampler->copyOutParameters(REAL(stanPars), sampler.keepFits ? -1 : 0);

  SEXP iterResult = PROTECT(Rf_eval(callbackClosure, sampler.callbackEnv));
  if (iterResult != R_NilValue && rc_getLength(iterResult) > 0) {
    std::size_t length = rc_getLength(iterResult);
    SEXP results = VECTOR_ELT(callbackResults, chainIndex);
    if (results == R_NilValue) {
      results = allocateCallbackResults(iterResult, numIter);
      SET_VECTOR_ELT(callbackResults, chainIndex, results);
    }
    std::memcpy(REAL(results) + iter * length, REAL(iterResult), length * sizeof(double));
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
  DEF_FUNC("stan4bart_logdensity_grad", stan4bart_logdensity_grad, 2),
  DEF_FUNC("stan4bart_initial_position", stan4bart_initial_position, 3),
  DEF_FUNC("stan4bart_unit_metric_step", stan4bart_unit_metric_step, 2),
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

