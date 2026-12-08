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

#include <cstdint>
#include <cstring> // memcpy
#include <exception>
#include <memory> // unique_ptr
#include <new> // placement new
#include <set> // external pointers set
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
  // first use, so the consumer never restates a signature.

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
  
  enum ResultsType {
    RESULTS_BOTH = 0,
    RESULTS_BART,
    RESULTS_STAN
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
  
  struct Sampler {
    int defaultWarmup;
    int defaultIter;
    int verbose;
    int refresh;
    bool responseIsBinary;
    const double* userOffset;
    UserOffsetType offsetType;
    
    stan4bart::StanControl stanControl;
    // the parametric conditional's sampler: the WALNUTS-backed WalnutsSampler
    // for both response families.
    stan4bart::ParametricSampler* paramSampler;
    
    dbarts_sampler* bartSampler;
    std::size_t numObservations;
    std::size_t numTestObservations;
    bool kIsSampled;
    bool keepTrees;
    
    double* bartOffset;
    double* stanOffset;
    double* bartLatents;
    
    bool keepFits;
    SEXP callback;
    SEXP callbackEnv;
    
    Sampler() :
      paramSampler(NULL), bartSampler(NULL),
      numObservations(0), numTestObservations(0), kIsSampled(false),
      keepTrees(false), bartOffset(NULL), stanOffset(NULL), bartLatents(NULL)
    {
    }
    ~Sampler() {
      delete [] bartLatents;
      delete [] stanOffset;
      delete [] bartOffset;

      if (bartSampler != NULL) {
        dbarts_sampler_destroy(bartSampler);
        bartSampler = NULL;
      }

      delete paramSampler;
    }
  };
  
  void initializeSamplerFromExpression(Sampler& sampler, SEXP commonControlExpr);

}

extern "C" {
  static void samplerFinalizer(SEXP samplerExpr);
  
  // bartSamplerExpr is the external pointer of the dbartsSampler the R side
  // built from the (control, model, data) triple it already assembles; this
  // reads the handle out of it and never creates a sampler of its own. The
  // control still rides along for the one attribute the handle cannot report,
  // keepTrees.
  static SEXP createSampler(SEXP bartSamplerExpr, SEXP bartControlExpr,
                            SEXP stanDataExpr, SEXP stanControlExpr,
                            SEXP commonControlExpr)
  {
    std::unique_ptr<Sampler> samplerPtr(new Sampler);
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
    
    // Both families draw the parametric conditional with WALNUTS over the
    // hand-derived target: binary is the same model with actual_aux == 1
    // and the aux dimension absent, conditioned on the probit latents that
    // setResponse refreshes each sweep. The WALNUTS rng is seeded from the
    // same per-chain seed Stan used (control.stan$seed), so reproducibility
    // (test-05-rng) is preserved.
    sampler.paramSampler = new stan4bart::WalnutsSampler(stanDataExpr, sampler.stanControl.random_seed,
                                                         sampler.stanControl.init_radius, sampler.defaultWarmup,
                                                         sampler.stanControl.adapt_delta,
                                                         sampler.stanControl.save_raw);
    sampler.paramSampler->setVerbose(sampler.verbose);
    
    // a verbose control prints the initial summary during creation; tree
    // storage is turned on only for the recorded sampling run
    sampler.keepTrees = rc_getBool(
      Rf_getAttrib(bartControlExpr, Rf_install("keepTrees")), "keepTrees",
      RC_NA | RC_NO, RC_END);
    sampler.bartSampler = bartSamplerFromExpression(bartSamplerExpr,
                                                    "stan4bart_create");
    dbarts_sampler_setVerbose(sampler.bartSampler, 0, 100);
    dbarts_sampler_setTreeStorage(sampler.bartSampler, 0, 0);
    sampler.kIsSampled = dbarts_sampler_kIsSampled(sampler.bartSampler) != 0;
    sampler.numObservations =
      dbarts_sampler_numObservations(sampler.bartSampler);
    sampler.numTestObservations =
      dbarts_sampler_numTestObservations(sampler.bartSampler);
    
    size_t n = sampler.numObservations;
    sampler.bartOffset = new double[n];
    sampler.stanOffset = new double[n];
    if (sampler.responseIsBinary)
      sampler.bartLatents = new double[n];
    
    if (sampler.userOffset != NULL) {
      if (sampler.offsetType != OFFSET_BART) {
        std::memcpy(sampler.bartOffset, sampler.userOffset, n * sizeof(double));
        
        if (bart_offset_init != NULL && sampler.offsetType == OFFSET_DEFAULT)
          for (size_t i = 0; i < n; ++i) sampler.bartOffset[i] += bart_offset_init[i];
      } else if (bart_offset_init != NULL) {
        std::memcpy(sampler.bartOffset, bart_offset_init, n * sizeof(double));
      } else {
        for (size_t i = 0; i < n; ++i) sampler.bartOffset[i] = 0.0;
      }
    } else {
      if (bart_offset_init != NULL) {
        std::memcpy(sampler.bartOffset, bart_offset_init, n * sizeof(double));
      } else {
        for (size_t i = 0; i < n; ++i) sampler.bartOffset[i] = 0.0;
      }
    }
    
    // The response range is fixed before creation, on the R side, and shared
    // by every chain: no offset set here or in a sweep re-derives it.
    dbarts_sampler_setOffset(sampler.bartSampler, sampler.bartOffset, false);
    if (!sampler.responseIsBinary)
      dbarts_sampler_setSigma(sampler.bartSampler, sigma_init);

    // the entry points that draw bracket R's RNG state internally
    dbarts_sampler_sampleTreesFromPrior(sampler.bartSampler);
    
    // draw once before running; only the training fits are needed
    // on R's transient stack, so a raise from the run frees it with the call
    double* firstDraw = reinterpret_cast<double*>(R_alloc(n, sizeof(double)));
    dbarts_results firstResults = {};
    firstResults.structSize = sizeof(firstResults);
    firstResults.train = firstDraw;
    dbarts_sampler_run(sampler.bartSampler, 0, 1, &firstResults);
    
    for (size_t j = 0; j < n; ++j) firstDraw[j] -= sampler.bartOffset[j];
    
    if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_BART) {
      // Override with user supplied bart offset
      std::memcpy(sampler.stanOffset, sampler.userOffset, n * sizeof(double));
    } else {
      std::memcpy(sampler.stanOffset, firstDraw, n * sizeof(double));
      if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_DEFAULT)
        for (size_t j = 0; j < n; ++j)
          sampler.stanOffset[j] += sampler.userOffset[j];
    }
    
    sampler.paramSampler->setOffset(sampler.stanOffset);
    if (sampler.responseIsBinary) {
      dbarts_sampler_getLatents(sampler.bartSampler, sampler.bartLatents);
      sampler.paramSampler->setResponse(sampler.bartLatents);
    }

    // the handle is only valid while the R sampler object's own external
    // pointer lives, so pin it in the protection slot: it is then reachable
    // from this pointer, and dbarts's holder finalizer cannot run before this
    // sampler's own (which calls dbarts_sampler_destroy)
    SEXP result = PROTECT(R_MakeExternalPtr(samplerPtr.get(), R_NilValue, bartSamplerExpr));
    samplerPtr.release();
    R_RegisterCFinalizerEx(result, samplerFinalizer, static_cast<Rboolean>(FALSE));
    

    activeSamplers->insert(result);

    UNPROTECT(1);
    
    return result;
  }
  
  static SEXP getParametricMean(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("getParametricMean called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    
    sampler.paramSampler->sample_writer.decrement();
    SEXP result = PROTECT(rc_newReal(sampler.numObservations));

    sampler.paramSampler->getParametricMean(REAL(result));
    sampler.paramSampler->sample_writer.increment();
    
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
  
  static SEXP run(SEXP samplerExpr, SEXP numIterExpr, SEXP isWarmupExpr, SEXP resultsTypeExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("run called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    
    int numIter    = rc_getInt(numIterExpr, "num_iter", RC_VALUE | RC_GEQ, 1, RC_END);
    bool isWarmup  = rc_getBool(isWarmupExpr, "warmup", RC_NA | RC_NO, RC_END);
    
    ResultsType resultsType = static_cast<ResultsType>(rc_getInt(resultsTypeExpr, "results_type",
     RC_VALUE | RC_DEFAULT, static_cast<int>(RESULTS_BOTH),
     RC_END));

    SEXP callbackClosure = R_NilValue;
    SEXP yhat_train = R_NilValue;
    SEXP yhat_test = R_NilValue;
    SEXP stan_pars = R_NilValue;
    SEXP callbackResults = R_NilValue;
    size_t callbackResultLength = 0;
    unsigned int protectCount = 0;
    if (sampler.callback != R_NilValue) {
      yhat_train = PROTECT(rc_newReal(sampler.numObservations));
      ++protectCount;
      if (sampler.numTestObservations > 0) {
        yhat_test = PROTECT(rc_newReal(sampler.numTestObservations));
        ++protectCount;
      }
      stan_pars = PROTECT(rc_newReal(sampler.paramSampler->num_pars));
      ++protectCount;
      SEXP stan_par_names = PROTECT(rc_newCharacter(sampler.paramSampler->num_pars));
      ++protectCount;
      size_t pos = 0;
      for (size_t i = 0; i < sampler.paramSampler->sample_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(sampler.paramSampler->sample_names[i].c_str()));
      for (size_t i = 0; i < sampler.paramSampler->sampler_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(sampler.paramSampler->sampler_names[i].c_str()));
      for (size_t i = 0; i < sampler.paramSampler->constrained_param_names.size(); ++i)
        SET_STRING_ELT(stan_par_names, pos++, Rf_mkChar(sampler.paramSampler->constrained_param_names[i].c_str()));
      rc_setNames(stan_pars, stan_par_names);
        
      callbackClosure = PROTECT(Rf_lang4(sampler.callback, yhat_train, yhat_test, stan_pars));
      ++protectCount;
    }
    
    // allocate storage for results: the BART draws land in the R list that
    // is returned, PROTECTed here, so a dbarts entry that raises mid-loop -
    // an interrupt, or a warning a handler turns into an error - leaves
    // nothing for this frame to free
    size_t numStorageSamples = sampler.keepFits ? numIter : 1;

    SEXP bartResultsExpr = R_NilValue;
    stan4bart::IterableBartResults* bartSamples = NULL;
    if (resultsType == RESULTS_BOTH || resultsType == RESULTS_BART) {
      size_t numPredictors = dbarts_sampler_numPredictors(sampler.bartSampler);
      bartResultsExpr = PROTECT(stan4bart::allocateBartResultsExpr(
        sampler.numObservations, numPredictors, sampler.numTestObservations,
        numStorageSamples, sampler.kIsSampled));
      ++protectCount;
      bartSamples = static_cast<stan4bart::IterableBartResults*>(
        static_cast<void*>(R_alloc(1, sizeof(stan4bart::IterableBartResults))));
      new (bartSamples) stan4bart::IterableBartResults(
        bartResultsExpr, sampler.numObservations, numPredictors,
        sampler.numTestObservations, numStorageSamples, sampler.kIsSampled);
    }
    if (resultsType == RESULTS_BOTH || resultsType == RESULTS_STAN)
      sampler.paramSampler->sample_writer.resize(sampler.paramSampler->num_pars, numStorageSamples);
    
    size_t n = sampler.numObservations;
    
    if (sampler.keepTrees)
      dbarts_sampler_setTreeStorage(sampler.bartSampler, isWarmup ? 0 : 1,
                                   isWarmup ? 0 : static_cast<size_t>(numIter));
    
    if (sampler.verbose > 0)
      Rprintf("starting %s, %d draws, %s\n", isWarmup ? "warmup" : "sampling", numIter,
              resultsType == RESULTS_BOTH ? "both BART and Stan" : (resultsType == RESULTS_BART ? "BART only" : "Stan only"));
    
    for (int iter = 0; iter < numIter; ++iter) {
      if (sampler.refresh > 0 && sampler.verbose > 1 && (iter + 1) % sampler.refresh == 0)
          Rprintf("  iter %.3d / %.3d\n", iter + 1, numIter);
      
      // order of update matters - need to store a parametric components that go with a bart prediction
      // or else when they're added together they won't be consistent with `predict`
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_STAN) {
        // Rprintf("running stan\n");
        // The random-effect scale's ridge is exactly traversable: rescaling
        // a block's tau and dividing that block's standardized effects by the
        // same factor leaves the linear predictor and the likelihood alone,
        // so the conditional along the curve is one-dimensional, log-concave,
        // and free of any data term. One slice draw per block per sweep, here
        // rather than inside the transition loop: it is the direction WALNUTS
        // cannot travel, and one exact draw of it is all that is wanted.
        // Sampling only - warmup runs AdaptiveWalnuts, which cannot be rebuilt
        // from a running state without resetting Adam and the mass estimator.
        if (!isWarmup && sampler.stanControl.ridge_move)
          sampler.paramSampler->ridgeMove();

        // stanControl.skip parametric transitions per BART sweep: only the
        // last one is read out, so this thins the parametric block within the
        // sweep without changing the stored draw count. It is the escape
        // hatch for whatever the ridge move above does not reach - the
        // residual sd, which pays the two-block alternation whether or not
        // there is a random-effect block at all.
        // Warmup takes one transition per sweep whatever the skip: the
        // parametric block must not outrun the still-growing forest, or the
        // group intercepts absorb the response mean and give it back over
        // thousands of sweeps.
        const int numStanIters = isWarmup ? 1 : sampler.stanControl.skip;
        for (int stanIter = 0; stanIter < numStanIters; ++stanIter)
          sampler.paramSampler->run(isWarmup);

        if (sampler.userOffset == NULL) {
          // Rprintf("getting stan para mean\n");
          sampler.paramSampler->getParametricMean(sampler.bartOffset);
        } else {
          // The user offset can be used to replace parts of the model for debugging purposes.
          // We only add in the remaining parts.
          switch (sampler.offsetType) {
            case OFFSET_DEFAULT:
            sampler.paramSampler->getParametricMean(sampler.bartOffset);
            for (size_t j = 0; j < n; ++j) sampler.bartOffset[j] += sampler.userOffset[j];
            break;

            case OFFSET_BART:
            sampler.paramSampler->getParametricMean(sampler.bartOffset);
            break;

            case OFFSET_RANEF:
            sampler.paramSampler->getParametricMean(sampler.bartOffset,
                                                    true, false);
            for (size_t j = 0; j < n; ++j) sampler.bartOffset[j] += sampler.userOffset[j];
            break;

            case OFFSET_FIXEF:
            sampler.paramSampler->getParametricMean(sampler.bartOffset,
                                                    false, true);
            for (size_t j = 0; j < n; ++j) sampler.bartOffset[j] += sampler.userOffset[j];
            break;

            case OFFSET_PARAMETRIC:
            // Replaces the whole Stan part.
            std::memcpy(sampler.bartOffset, sampler.userOffset, n * sizeof(double));
            break;
          }
        }
        if (!sampler.responseIsBinary) {
          // Rprintf("getting sigma\n");
          double sigma = sampler.paramSampler->getSigma();
          dbarts_sampler_setSigma(sampler.bartSampler, sigma);
        }
        
        /* if (!isWarmup) {
          if (stanSampler->isDivergentTransition()) {
            R_ShowMessage("bad things happened!\n")
          }
        } */
        
        // Rprintf("incrementing sampling\n");
        if (sampler.keepFits)
          sampler.paramSampler->sample_writer.increment();
        
        // Rprintf("setting bart offset\n");
        dbarts_sampler_setOffset(sampler.bartSampler, sampler.bartOffset, false);
      }
      
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_BART) {
        
        // Rprintf("sampling bart\n");
        dbarts_sampler_run(sampler.bartSampler, 0, 1, &bartSamples->current);
        double* trainingSample = const_cast<double*>(bartSamples->current.train);
        
        // bart with an offset will produce predictions that have the offset added;
        // in order to just get the tree predictions, subtract out that offset
        for (size_t j = 0; j < n; ++j)
          trainingSample[j] -= sampler.bartOffset[j];
        
        if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_BART) {
          // Override with user supplied bart offset
          std::memcpy(sampler.stanOffset, sampler.userOffset, n * sizeof(double));
        } else {
          std::memcpy(sampler.stanOffset, trainingSample, n * sizeof(double));
          if (sampler.userOffset != NULL && sampler.offsetType == OFFSET_DEFAULT)
            for (size_t j = 0; j < n; ++j)
              sampler.stanOffset[j] += sampler.userOffset[j];
        }
        
        // Rprintf("setting stan offset\n");
        sampler.paramSampler->setOffset(sampler.stanOffset);
        if (sampler.responseIsBinary) {
          // Rprintf("getting latents\n");
          dbarts_sampler_getLatents(sampler.bartSampler, sampler.bartLatents);
          sampler.paramSampler->setResponse(sampler.bartLatents);
        }
        
        if (sampler.callback != R_NilValue) {
          std::memcpy(REAL(yhat_train), trainingSample, n * sizeof(double));
          if (yhat_test != R_NilValue)
            std::memcpy(REAL(yhat_test), bartSamples->current.test, sampler.numTestObservations * sizeof(double));
          sampler.paramSampler->copyOutParameters(REAL(stan_pars), sampler.keepFits ? -1 : 0);

          SEXP callbackIterResult = PROTECT(Rf_eval(callbackClosure, sampler.callbackEnv));
          bool resultAllocated = false;
          if (callbackIterResult != R_NilValue && rc_getLength(callbackIterResult) > 0) {
            callbackResultLength = rc_getLength(callbackIterResult);
            if (callbackResults == R_NilValue) {
              callbackResults = PROTECT(rc_newReal(callbackResultLength * numIter));
              resultAllocated = true;
              ++protectCount;
              SEXP existingDims = rc_getDims(callbackIterResult);
              if (existingDims != R_NilValue) {
                SEXP dims = PROTECT(rc_newInteger(rc_getLength(existingDims) + 1));
                for (size_t i = 0 ; i < rc_getLength(existingDims); ++i)
                  INTEGER(dims)[i] = INTEGER(existingDims)[i];
                INTEGER(dims)[rc_getLength(existingDims)] = numIter;
                Rf_setAttrib(callbackResults, R_DimSymbol, dims);
                UNPROTECT(1);
              } else {
                rc_setDims(callbackResults, static_cast<int>(callbackResultLength), numIter, -1);
              }
              if (rc_getNames(callbackIterResult) != R_NilValue) {
                SEXP dimNames = PROTECT(rc_newList(rc_getLength(rc_getDims(callbackResults))));
                rc_setDimNames(callbackResults, dimNames);
                UNPROTECT(1);
                SET_VECTOR_ELT(dimNames, 0, rc_getNames(callbackIterResult));
                SET_VECTOR_ELT(dimNames, 1, R_NilValue);
              } else if (rc_getDimNames(callbackIterResult) != R_NilValue) {
                SEXP dimNames = PROTECT(rc_newList(rc_getLength(rc_getDims(callbackResults))));
                rc_setDimNames(callbackResults, dimNames);
                UNPROTECT(1);
                SEXP existingDimNames = rc_getDimNames(callbackIterResult);
                for (size_t i = 0 ; i < rc_getLength(existingDimNames); ++i)
                  SET_VECTOR_ELT(dimNames, i, VECTOR_ELT(existingDimNames, i));
                SET_VECTOR_ELT(dimNames, rc_getLength(existingDimNames), R_NilValue);
                
                SEXP existingDimNamesNames = rc_getNames(existingDimNames);
                if (existingDimNamesNames != R_NilValue) {
                  SEXP dimNamesNames = PROTECT(rc_newCharacter(rc_getLength(rc_getDims(callbackResults))));
                  for (size_t i = 0; i < rc_getLength(existingDimNamesNames); ++i) {
                    SET_STRING_ELT(dimNamesNames, i, STRING_ELT(existingDimNamesNames, i));
                  }
                  SET_STRING_ELT(dimNamesNames, rc_getLength(existingDimNamesNames), PROTECT(Rf_mkChar("iterations")));
                  rc_setNames(dimNames, dimNamesNames);
                  UNPROTECT(2);
                }
              }
            }
            std::memcpy(REAL(callbackResults) + iter * callbackResultLength,
                        const_cast<const double*>(REAL(callbackIterResult)),
                        callbackResultLength * sizeof(double));
          }
          // We aren't balanced if it is our first result, so we have to unprotect
          // something that isn't the most recent on the stack.
          if (resultAllocated)
            UNPROTECT_PTR(callbackIterResult);
          else
            UNPROTECT(1);
        }

        // Rprintf("increment bart pointers\n");
        if (sampler.keepFits)
          bartSamples->incrementPointers();
      }
    }
    
    SEXP resultExpr = R_NilValue;
    // Rprintf("writing results\n");
    if (sampler.keepFits) {
      if (bartSamples != NULL) bartSamples->resetPointers();
      
      size_t resultsLength = (resultsType == RESULTS_BOTH ? 2 : 1) + 
                             (sampler.callback != R_NilValue ? 1 : 0);
      resultExpr = PROTECT(rc_newList(resultsLength));
      ++protectCount;
      int pos = 0;
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_STAN)
        SET_VECTOR_ELT(resultExpr, pos++, createStanResultsExpr(sampler.paramSampler->sample_writer));
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_BART)
        SET_VECTOR_ELT(resultExpr, pos++, bartResultsExpr);
      if (sampler.callback != R_NilValue)
        SET_VECTOR_ELT(resultExpr, pos, callbackResults);
      
      SEXP namesExpr = PROTECT(rc_newCharacter(rc_getLength(resultExpr)));
      pos = 0;
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_STAN)
        SET_STRING_ELT(namesExpr, pos++, Rf_mkChar("stan"));
      if (resultsType == RESULTS_BOTH || resultsType == RESULTS_BART)
        SET_STRING_ELT(namesExpr, pos++, Rf_mkChar("bart"));
      if (sampler.callback != R_NilValue)
        SET_STRING_ELT(namesExpr, pos, Rf_mkChar("callback"));
      
      rc_setNames(resultExpr, namesExpr);
      UNPROTECT(1);
    } else {
      resultExpr = PROTECT(rc_newList(1));
      ++protectCount;
      SET_VECTOR_ELT(resultExpr, 0, callbackResults);
      SEXP namesExpr = PROTECT(rc_newCharacter(rc_getLength(resultExpr)));
      SET_STRING_ELT(namesExpr, 0, Rf_mkChar("callback"));

      rc_setNames(resultExpr, namesExpr);
      UNPROTECT(1);
    }
    
    UNPROTECT(protectCount);
    
    return(resultExpr);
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
    Sampler& sampler(*samplerPtr);

    sampler.paramSampler->freeze();

    return R_NilValue;
  }

  // The frozen adaptation summaries (tuned step size + diagonal inverse mass),
  // captured by WALNUTS at freeze(); the R warmup-off storage policy surfaces
  // these in place of full per-draw warmup. Valid only after
  // disengageAdaptation has run.
  static SEXP getAdaptationInfo(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("getAdaptationInfo called on NULL external pointer");
    Sampler& sampler(*samplerPtr);

    int n = sampler.paramSampler->getAdaptDim();
    SEXP stepSizeExpr = PROTECT(Rf_ScalarReal(sampler.paramSampler->getStepSize()));
    SEXP invMassExpr = PROTECT(rc_newReal(n));
    sampler.paramSampler->getInvMass(REAL(invMassExpr));

    SEXP result = PROTECT(rc_newList(2));
    SET_VECTOR_ELT(result, 0, stepSizeExpr);
    SET_VECTOR_ELT(result, 1, invMassExpr);
    SEXP namesExpr = PROTECT(rc_newCharacter(2));
    SET_STRING_ELT(namesExpr, 0, Rf_mkChar("step_size"));
    SET_STRING_ELT(namesExpr, 1, Rf_mkChar("inv_mass"));
    rc_setNames(result, namesExpr);

    UNPROTECT(4);
    return result;
  }

  // The parametric target's cumulative leapfrog gradient-evaluation count. Read
  // once after the warmup run and again after the sampling run; the two deltas
  // over their transition counts give mean leapfrog per transition per phase
  // (fit$adaptation$mean_leapfrog). Draw-neutral - a plain counter read.
  static SEXP getEvalCount(SEXP samplerExpr)
  {
    Sampler* samplerPtr = static_cast<Sampler*>(R_ExternalPtrAddr(samplerExpr));
    if (samplerPtr == NULL) Rf_error("getEvalCount called on NULL external pointer");
    Sampler& sampler(*samplerPtr);
    // R has no 64-bit integer SEXP; a double holds the count exactly well past
    // any realizable eval total (2^53 leapfrog steps).
    return Rf_ScalarReal(static_cast<double>(sampler.paramSampler->getEvalCount()));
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
  DEF_FUNC("stan4bart_run", run, 4),
  DEF_FUNC("stan4bart_printInitialSummary", printInitialSummary, 1),
  DEF_FUNC("stan4bart_disengageAdaptation", disengageAdaptation, 1),
  DEF_FUNC("stan4bart_getAdaptationInfo", getAdaptationInfo, 1),
  DEF_FUNC("stan4bart_getEvalCount", getEvalCount, 1),
  DEF_FUNC("stan4bart_finalize", finalize, 0),
  DEF_FUNC("stan4bart_predictBART", predictBART, 3),
  DEF_FUNC("stan4bart_getParametricMean", getParametricMean, 1),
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

