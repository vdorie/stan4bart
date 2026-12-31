\name{NEWS}
\title{stan4bart News}
\encoding{UTF-8}
\section{CHANGES IN VERSION 0.0-14}{
  \subsection{UPGRADING}{
    \itemize{
      \item Requires \pkg{dbarts} (>= 1.0-0) and a C++20 compiler. Results
            differ from earlier versions, including under a fixed seed.
      \item \code{library(stan4bart)} no longer attaches \pkg{dbarts}. A
            script that calls \pkg{dbarts}' functions, as \code{bart2()} or
            \code{bart()}, needs \code{library(dbarts)} as well, or
            \code{dbarts::bart2()}. \code{extract()} is still there with
            \pkg{stan4bart} alone.
      \item Stan is no longer used. The parametric component is drawn with the
            WALNUTS sampler from the Walnutpie library. The priors, \code{QR},
            \code{adapt_delta} and \code{init_r} are now arguments of
            \code{stan4bart()}, named as in \pkg{rstanarm}; \code{stan_args}
            is deprecated and routes its entries to them with a warning.
            The NUTS tuning arguments
            (\code{adapt_gamma}, \code{adapt_kappa}, \code{adapt_t0},
            \code{adapt_init_buffer}, \code{adapt_term_buffer},
            \code{adapt_window}, \code{stepsize}, \code{stepsize_jitter},
            \code{max_treedepth}) are ignored with a warning, and
            \code{prior_intercept} is dropped with a warning.
      \item What was named \code{stan} for the parametric part is now named
            \code{parametric}: \code{skip = c(bart = 1, parametric = 3)},
            \code{extract(fit, "parametric")}, \code{fit$parametric} and
            \code{fit$warmup$parametric}. The old names still work, each with
            a warning once per session, and will be removed in a future
            release. \code{names(fit)} has the new name alone. Fits saved by
            0.0-13 can be read by either name.
      \item \code{skip} with a name for one of its two elements, as in
            \code{c(bart = 1, 3)}, now stops. 0.0-13 dropped the element
            without a name and used 1 in its place.
      \item \code{bart_args} follows \pkg{dbarts} 1.0-0: \code{node.prior} is
            now \code{leaf.prior} (an error naming the new spelling),
            and the residual model arguments (\code{sigma},
            \code{resid.prior}, \code{resid.dist}) are refused. A name in \code{bart_args} that
            nothing recognizes is now an error; before it was silently ignored.
            So is one \code{stan4bart} sets itself or that could not apply
            (\code{n.samples}, \code{n.burn}, \code{n.chains},
            \code{n.thin}, \code{seed}, \code{rngSeed}, \code{family},
            \code{n.threads}, \code{updateState},
            \code{verbose}, \code{printEvery}, \code{printCutoffs},
            \code{control}, \code{data}, \code{parentEnv},
            \code{keepTrainingFits}, \code{keepFits} and the cutoff and
            sparse-layout settings), with the message naming where to set it;
            such an entry was dropped without a word, except
            \code{keepTrainingFits}, \code{verbose}, \code{printEvery} and
            \code{printCutoffs}, which were passed on (the last three printed
            the sampler's progress), and \code{rngSeed}, which was taken into the one BART control every chain's sampler is
            built from, so that every chain's BART part ran one random stream.
            The seed is \code{stan4bart}'s own \code{seed} argument, which seeds
            both components; \code{store = "trees"} or \code{keep_fits = FALSE}
            replace \code{keepTrainingFits = FALSE}. \code{k} given with
            \code{leaf.prior} is refused in the words \pkg{dbarts} uses.
      \item \code{n.cuts} in \code{bart_args} can give its values by name, as
            in \code{n.cuts = c(x1 = 10, .default = 100)}. A name that no
            predictor has, and a predictor left without a value, stop the fit.
            0.0-13 ignored the names and used the values in order, repeating
            them if there were too few.
      \item \code{prior = student_t(df)} now needs \code{df} of at least 1.
            A smaller \code{df}, including one passed through \code{stan_args} as in 0.0-13
            (\code{stan_args = list(prior = student_t(0.5))}), stops with
            \dQuote{student_t() needs df of at least 1}. As in 0.0-13 and
            \pkg{rstanarm}, the coefficients are drawn through an
            approximation to the t distribution, which below 1 is no longer
            close to the t and below about 0.32 folds back on itself, so such
            a fit could leave a chain far from the posterior without a
            warning. Fits with \code{df} of 1 and above are unchanged, and
            \code{prior_aux = student_t(df)}, which uses the t density
            itself, still takes any positive \code{df}.
      \item Warmup draws are no longer stored by default. A per-chain summary
            of the sampler tuning is returned as \code{adaptation} instead;
            use \code{save_warmup = TRUE} to keep the draws.
      \item For a binary response, \code{weights} that are all 0 or 1 now select
            the rows in use and any other weights are an error. The response
            of a row of weight 0 may be any finite number: a response of 0s and 1s
            on the other rows is binary, where 0.0-13 fit it as continuous.
      \item The default \code{na.action} is now \code{dbarts::na.keepPredictors},
            as in \code{bart()}: a row missing only a \code{bart()} predictor is
            kept and its missing value is routed by the trees. In 0.0-13 a
            missing \code{bart()} predictor, fixed effect or group stopped the
            fit, and a missing response fit one row fewer with the results
            unpadded; those fits now run, and a row missing the response, a
            fixed effect or a group is missing in \code{fitted()},
            \code{residuals()} and \code{extract()}. \code{na.action = na.omit}
            gives the shorter results of 0.0-13. A missing weight or offset
            stops the fit only on a row it keeps; a dropped row takes its
            weight and offset with it.
      \item Chains run on threads in one \pkg{dbarts} sampler rather than on
            a cluster of processes. \code{cores} is the thread count, and
            its default is \code{getOption("mc.cores")} when set, else the
            machine's cores up to \code{chains}, and at most 2 under
            \command{R CMD check}; it was \code{getOption("mc.cores", 1L)}.
            Draws no longer depend on \code{cores}, and chain 1 is the
            one-chain fit at the same seed. Predictions from the kept trees,
            and the BART fits \code{store = "trees"} recomputes, run across
            the chains on threads, as many as \code{getOption("mc.cores")}
            gives when set and otherwise as \code{cores} has by default,
            read when they run rather than kept with the fit;
            \code{bart_args = list(predictParallelCutoff = )} is passed on to
            them.
      \item A chain that fails stops the fit with an error naming the chain;
            where chains ran in parallel it used to warn and rerun every
            chain serially.
      \item A \code{callback} written in R now takes one argument, the
            draw: a list of the training fits (\code{yhatTrain}), the test
            fits or \code{NULL} (\code{yhatTest}), the named parametric
            values (\code{parameters}), the chain number (\code{chain}), the
            iteration counted from the first warmup draw (\code{iteration})
            and whether the draw is a warmup draw (\code{isWarmup}), the names
            a compiled callback reads. A function of exactly three arguments
            is still passed the training fits, the test fits and the
            parametric values, as in 0.0-13, with a warning that this form is
            deprecated; it will be refused from 0.0-15. A callback sees each
            chain's draws in order, with the chains' draws interleaved, where
            a serial fit ran chain 1 to the end first.
    }
  }
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{callback} takes a compiled C++ function, as an external
            pointer built in the session that fits by
            \code{RcppXPtrUtils::cppXPtr()} or by the header's
            \code{stan4bart_makeCallbackPointer()}, with the number of values
            it writes at each draw as the new \code{n.callback.values}. It sees
            what an R callback sees and is called at each draw on the thread
            that runs the chain, so the chains do not stop for it. The header
            \file{stan4bart/callback.h} declares its type and the draw it
            reads. \pkg{RcppXPtrUtils} and \pkg{Rcpp} are now suggested, for
            the help's example.
      \item \code{mvbart} fits BART to correlated continuous outcomes with
            a shared predictor set, each outcome with its own forest (the
            suBART of Esser et al.), with \code{extract}, \code{fitted},
            \code{residuals} and \code{predict} methods. Its \code{bart_args}
            takes the forest settings \code{stan4bart} takes (\code{power},
            \code{base}, \code{split.probs}, \code{leaf.prior} or \code{k},
            \code{monotone}, \code{interactions}, \code{blocks}), applied to
            every outcome's forest. The errors' covariance takes Esser et
            al.'s half-\eqn{t} prior by default, \code{prior = half_t()};
            \code{prior = inv_wishart()} gives each error variance
            \code{bart}'s prior instead, which the help recommends from the
            package authors' own simulations. Both are read inside the
            argument, as \code{stan4bart}'s priors are.
      \item After each fit, the split rank-normalized R-hat is computed for
            \code{sigma}, each grouping factor's standard deviations and the
            fit, each draw's in-sample root mean squared error, weighted by
            \code{weights}, which the fit keeps as \code{fit_rmse};
            \code{summary()} prints them. A fit made with
            \code{keep_fits = FALSE} keeps the draws of \code{sigma} and of
            the random effects' covariance factor, about 32 KB each at 1000
            draws in each of 4 chains, so it is checked the same way and
            \code{extract()} gives \code{sigma} and \code{Sigma}.
      \item \code{store = "trees"} keeps the trees rather than the full matrix
            of BART fits, which shrinks large fit objects considerably;
            \code{extract}, \code{fitted} and \code{predict} work either way.
      \item \code{predict} takes a \code{na.action} for the rows of
            \code{newdata} that have a missing value, as \code{predict} of a
            \code{bart} fit does; a function of your own may fill them in.
      \item \code{print}, \code{summary} and \code{residuals} methods for
            fitted models; the first two say so when the parametric sampler
            took many steps per draw.
      \item The parametric element of \code{skip} now takes several
            parametric transitions per BART sweep, which improves mixing of the
            random effect standard deviations. The default is still 1.
      \item \code{max_energy_error} is a new argument of \code{stan4bart()}: how
            large an error one step of the parametric sampler may make before it
            is taken again in smaller ones. The posterior is the same at any
            value, and few models need another than the default, 1.
      \item The help of \code{stan4bart} has a section, \dQuote{Tuning the
            sampler}, on what to look at after a fit and what to change when
            it has not converged.
      \item Factors in the \code{bart} component are split by level subsets
            rather than indicator columns, so \code{extract(type = "varcount")}
            reports one row per factor.
      \item A continuous fit's BART component is calibrated to one response
            range, fixed before sampling and shared by every chain. The new
            \code{bart_range} argument sets it: \code{"mixed"}, the default,
            estimates it from an initial mixed model that holds the BART
            predictors as linear terms; \code{"lm"} from that fit without the
            random terms; \code{"response"} takes the response's own range;
            and a pair \code{c(lower, upper)} is used as given. An estimated
            range is never wider than the response's own. A model column that
            takes one value in each category of a BART factor is given the
            slope of the line through the initial fit's category totals, so
            the range does not depend on the order of the category names,
            except in the cases the help names. The fit records the range as
            \code{range.bart}, with \code{range.route}, \code{range.fallback}
            and \code{range.info}, and \code{summary()} prints it. The
            \code{share} field of \code{range.info} names, for each
            \code{bart()} factor, the model columns that took the category
            share (\code{"shared"}) and those left at the first fit's
            coefficient (\code{"withheld"}).
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{init_r} can be a whole number such as \code{1L}, which was
            ignored in favor of the default, 2; the draws of such a fit change. A
            value of \code{init_r} or \code{adapt_delta} that is not one number
            in range, such as \code{"a"} or \code{NA}, is an error, where most
            were ignored silently.
      \item The coefficient priors \code{hs}, \code{hs_plus}, \code{laplace},
            \code{lasso} and \code{product_normal} now work, for continuous
            and binary responses. In 0.0-13, for a continuous response,
            \code{hs} and \code{hs_plus} ran and gave wrong answers,
            \code{laplace} and \code{lasso} ended the R session, and
            \code{product_normal} was right; for a binary response all but
            \code{product_normal} ended the session. A call that used
            \code{hs} or \code{hs_plus} should be run again. An argument that
            does not fit its prior is refused, as in
            \dQuote{hs() needs slab_df to be one positive number}.
            \code{hs(slab_scale = Inf)} is the horseshoe without a slab.
      \item A prior written without a scale now follows the data, as the
            default prior does. \code{prior = normal()} has scale 2.5 times
            the standard deviation of the response over that of each
            predictor, and \code{prior_aux = normal()}, on sigma, the standard
            deviation of the response. So have \code{student_t()} and
            \code{cauchy()}, and \code{prior_aux = exponential()} has 1 over
            it as its rate. In 0.0-13 these calls, written with \pkg{rstanarm}
            attached, had 2.5 or 1 as it is, which with a response in the tens
            of thousands pulled every coefficient, or sigma, to nearly zero
            under \code{normal()}. They give other results now, also where
            \pkg{rstanarm} is attached, since the names are \pkg{stan4bart}'s
            own functions in these arguments. \code{autoscale = FALSE} gives
            the old reading, and so does a prior written
            \code{rstanarm::normal()}. A scale or rate that is written is read
            as written, as before. \code{hs()}, \code{hs_plus()} and
            \code{product_normal()} gain \code{autoscale}. \code{print()} and
            \code{summary()} show the priors of the coefficients and of sigma,
            with the scales used.
      \item A fit kept with \code{bart_args = list(keepTrees = TRUE)} and
            saved with \code{saveRDS()} predicts and gives its trees when read
            back. 0.0-13 held the trees only in the session that made the fit,
            and a fit read back stopped with "predictBART called on NULL
            external pointer". The saved fit holds every chain's trees and one
            copy of the BART data. A fit saved by 0.0-13 cannot recover its
            trees, and says to refit.
      \item A fit made with \code{keep_fits = FALSE} and
            \code{bart_args = list(keepTrees = TRUE)} gives its BART component
            from its kept trees, as \code{store = "trees"} does:
            \code{predict()}, \code{extract()} and \code{fitted()} with
            \code{type = "indiv.bart"}, at new rows and at the training rows.
            The other types read the draws such a fit does not store, as do
            \code{as.matrix()} and \code{as.array()}, and each call says so.
            0.0-13 stopped with "argument must be coercible to
            non-negative integer" or "non-character object(s)".
      \item A \code{callback} result whose length differs from the first
            stops the fit with an error naming the chain and iteration; 0.0-13
            stored it out of place, a longer one past the space the first had
            set and a shorter one leaving part of that space unwritten. An integer or logical result is kept as numbers,
            where 0.0-13 stopped with "REAL() can only be applied to a
            'numeric'". A \code{yhat.train}, \code{yhat.test} or
            \code{stan_pars} that a callback keeps keeps its values; 0.0-13
            overwrote them at the next draw. A \code{callback} that cannot
            take the draw is refused without the call into
            \code{stan4bart_fit}, which 0.0-13 named.
      \item \code{extract(type = "callback")} returns the results of the
            fit's \code{callback}. 0.0-13 said the fit had no callback
            function, or with kept trees stopped with "object of type
            'externalptr' is not subsettable".
      \item Random effects of test rows and of \code{predict()}'s new rows are
            matched to their grouping levels by name. When the grouping factor
            listed a level that no fitted row holds, such as one held only by
            rows missing the response, before a level the fit holds, the rows
            of the later levels took another level's effect in 0.0-13. The
            level no fitted row holds is a new level, drawn or set to 0 by
            \code{sample_new_levels}.
      \item With two terms on one grouping factor, as \code{(x || g)} makes,
            asking for the \code{ranef} draws, calling \code{as.matrix()}, or
            predicting at rows that have a new group or lack one of the fit's
            stopped with "subscript out of bounds" in 0.0-13. All of them now
            work. \code{ranef} has one array for the factor, with the
            predictors of all of its terms.
      \item With two grouping factors, a new group in the test rows or in
            \code{predict()}'s new rows could take the effect of a group of the
            other factor in 0.0-13. This happened when the names of the groups in
            the new rows, listed factor by factor, were those of the fit, as with
            \code{g} of 1 to 3 and \code{h} of 4 and 5 in the fit, and \code{g}
            of 1 to 4 and \code{h} of 5 in the new rows. Group 4 of \code{g} is
            now a new group.
      \item \code{extract(include_warmup = )} at test rows with new groups
            draws each warmup effect from that draw's own covariance. 0.0-13
            used the covariances of other draws.
      \item A formula with one column in two terms of one grouping factor is now
            always refused. 0.0-13 fit some, such as
            \code{(1 | g) + (0 + x | g) + (0 + x | g)}.
      \item A \code{treatment} fit's counterfactual rows follow the fit's own: a
            row the fit dropped stayed in the counterfactual sample, and is now
            omitted under \code{na.omit} and missing otherwise.
      \item A \code{treatment} fit given an \code{offset} left it out of the
            counterfactual rows, so the effect was off by the offset; they now
            take the fit's offset, and \code{offset_test} replaces it when given.
      \item A \code{treatment} fit now stops where a term or an offset reads
            the treatment from outside the data, as \code{I(d$tr * x)} does,
            or a function that finds \code{tr} in the workspace. 0.0-13 left
            it at the observed treatment in the counterfactual rows, so its
            part of the effect was lost, with no message. Write
            \code{I(tr * x)}, or give \code{tr} to the function.
      \item A \code{treatment} fit now stops where a value in a row depends on
            the treatment of other rows, as in
            \code{offset = 3 * (tr - mean(tr))} or
            \code{I(tr * x - mean(tr * x))}. 0.0-13 changed the treatment of
            all rows at once, which moved the mean as well and gave a wrong
            effect with no message. Use \code{scale(tr, scale = FALSE)} as a
            term by itself, or work the mean out before the fit.
      \item A \code{treatment} fit whose formula has the treatment only inside
            other terms, as \code{factor(tr) * x} has, now fits; it stopped,
            as did one with \code{poly(tr * x, 2)}, \code{scale(tr * x)} or
            \code{bart(I(tr * x))}.
      \item \code{offset_test} now adds to the formula's \code{offset()} terms on
            the test rows and replaces only what the \code{offset} argument
            would give there, as \code{predict()}'s \code{offset} does; a fit
            giving both an \code{offset()} term and \code{offset_test} had the
            term dropped on the test rows in 0.0-13 and now has it.
      \item \code{prior_aux} with a positive \code{location}, such as
            \code{normal(1, 1, autoscale = FALSE)}, kept every draw of sigma
            above the location, also where the data said it was smaller. Sigma
            can now take any value above 0, so these fits change. A negative
            \code{location}, which stopped the fit in 0.0-13, is now accepted.
            Priors with a location of 0, the default, are not affected.
            \code{print()} and \code{summary()} say how the prior is cut off at
            zero: \code{half-normal(scale = 1)}, or
            \code{normal(location = 5, scale = 1), cut off below 0}.
      \item \code{diag(x | g)}, from \pkg{lme4} 2.0, now fits the model that
            \code{lmer} fits: each column of the term, a factor's or
            \code{poly()}'s included, has a variance of its own and no
            correlation. 0.0-13 fit it as \code{(x | g)}, with a
            correlation. \code{us(x | g)} is now read, as \code{(x | g)}.
            \code{cs()}, \code{ar1()} and \code{diag(x | g, hom = TRUE)} have
            no counterpart and stop.
      \item \code{bart()} inside another function or beside \code{:},
            \code{*}, \code{/} or \code{^} now stops and says what to write:
            \code{bart(log(x))} for \code{log(bart(x))}, and
            \code{bart(u + x)} for \code{u * bart(x)}. 0.0-13 could fit
            another model with no message, as \code{u + bart(x)} for
            \code{u * bart(x)}. So does \code{bart()} in a group term, or
            inside another \code{bart()}.
      \item A column of the data named \code{bart} is now a term like any
            other; 0.0-13 left it out of the model with no message.
      \item A group term without a predictor, \code{(0 | g)} or
            \code{(0 || g)}, now stops and is named. 0.0-13 left
            \code{(0 || g)} out with no message.
      \item The fit of a group term with a numeric predictor, such as
            \code{(1 + age | clinic)}, no longer depends on the predictor's
            units or on where its zero is. In 0.0-13 \code{age} and
            \code{age - 50} gave different fits, and a predictor far from
            zero or of a large or small standard deviation, such as a calendar
            year, dollars or a rate, could give slopes shrunk to nothing,
            intervals that were too short, or chains that never agreed, often
            with no warning. The covariance prior now reads such a predictor
            from its mean and over one standard deviation; results are in the
            units of the data, as before. This changes the fits of terms with a
            numeric predictor, unless its only values are 0 and 1. It does
            not change terms with only intercepts and factors; those with
            three or more correlated columns change for another reason, given
            below. A predictor with two values is read as 0 and 1, where
            \code{prior} divides it by its standard deviation. For the old
            reading, in which the prior applies to the predictor as written,
            use \code{prior_covariance = decov(autoscale = FALSE)}; a value
            for each term sets them apart. A prior written
            \code{rstanarm::decov()} is read with each predictor as written
            too. \code{print()} and \code{summary()} show the prior of each group
            term and how it read the predictors, and the fit holds it as
            \code{fit$prior_covariance}. Without an intercept, as in
            \code{(0 + year | g)} or \code{(year || g)}, a predictor is
            scaled and not centered.
      \item A \code{decov()} with another number of values than the model's
            group terms take now stops and names the terms: one, or one for
            each term for \code{shape} and \code{scale}, and, of the terms
            with correlated columns, one for each for \code{regularization}
            and one for each column for \code{concentration}. Some of the
            values were ignored, or others made up.
      \item With two or more group terms with correlated columns, as in
            \code{(x | g) + (x | h)},
            \code{decov(concentration = c(1, 1, 50, 50))} now gives each term
            its own values. Every term was given the first values, here 1
            and 1. Draws change for a fit with two or more such terms and
            values that differ between them, and for no other.
      \item The prior of a group term with three or more correlated columns,
            as in \code{(x + z | g)} or, with a factor of three or more
            levels, \code{(f | g)}, is now the one \code{decov()} describes,
            and the order of the columns no longer matters. In 0.0-13 part of
            the standard deviation of the third column came from the second,
            and so on. The prior then ruled out some
            covariances that data can support, and \code{(x + z | g)} and
            \code{(z + x | g)} gave different fits. Fits change for terms
            with three or more correlated columns, and for no others.
      \item The warning that some predictors are on very different scales,
            which named a control argument \code{stan4bart} does not have, is
            gone. A warning now names a predictor of standard deviation under
            0.001 that \code{prior} reads in its own units, as
            \code{normal(0, 1)} does, since that can pull its coefficient to
            zero. Writing \code{autoscale}, \code{TRUE} or \code{FALSE}, in
            the prior settles it.
      \item \code{prior_covariance} given a prior of another kind than
            \code{decov()}, such as \code{student_t(0.5)}, now stops, naming
            the prior given; it was accepted without being read as a
            covariance prior.
      \item A predictor named \code{b} in \code{bart()} is now accepted;
            0.0-13 stopped with "stan4bart does not allow the name 'b' for
            predictor variables".
      \item A \code{treatment} fit whose formula has an \code{offset()} term or a
            transformed term such as \code{log(z)} stopped with "object not
            found", as in 0.0-13; it now fits. A \code{test} fit left the test
            rows' offset at zero when \code{offset_test} was \code{NULL}; the
            \code{offset()} terms and the \code{offset} argument are now
            evaluated on the test rows, as \code{bart()} does, and an
            \code{offset} that cannot be evaluated there stops the fit, asking
            for \code{offset_test}. \code{predict()} reads them on
            \code{newdata} the same way, and an \code{offset} given adds to
            them.
      \item A formula may use a variable that is not a column of the data, as
            \code{v} in \code{y ~ x + v + bart(z)}. If it has a value for each
            training row and the new rows have no column of its name,
            \code{predict()} and \code{test} now stop and name it, however
            many new rows there are, in \code{bart()}, fixed effects, group
            terms and \code{offset()} terms. 0.0-13
            gave as many new rows as training rows the training rows' values,
            with no message. A variable with one value for all rows, such as
            \code{k} in \code{I(x * k)}, and a table that a column indexes keep
            their values from the fit, where 0.0-13 read them again; a column of
            the new rows with the name is read first. A term that makes values
            for the training rows itself, as
            \code{x + rep(0:1, each = 30)} does, stops too. So does one where a
            new row is the first to use an object that holds values for the
            training rows, even for one number: \code{ifelse(is.na(x),
            mean(d$x), x)}, fit to rows with no missing \code{x}, stops on a new
            row without \code{x}, where 0.0-13 used the mean. Write \code{m <-
            mean(d$x)} first and use \code{m}.
      \item \code{predict()} of a type that is one part of the model, such as
            \code{"indiv.bart"}, needs the variables of that part alone in
            \code{newdata}.
      \item A term with a function written out in it, such as
            \code{sapply(x, function(u) u^2)}, can now be fitted; it stopped
            with "comparison (==) is possible only for atomic and list types".
      \item An \code{offset} given as a vector has values for the training rows
            only and is never copied onto other rows, however many there are:
            unless the new rows have a column of the variable's name, a
            \code{test} fit stops and asks for \code{offset_test}, and
            \code{predict()} with \code{newdata} for \code{offset}, which is
            used in place of the fit's vector. 0.0-13 left the fit's offset out
            of such predictions.
      \item \code{predict()} stops where \code{offset} is neither one number
            nor one per row of \code{newdata}. Another length was recycled to
            the rows. 0.0-13 also took an array with a value for each row,
            sample and chain, which its help did not mention; that stops too.
      \item \code{predict()} with a missing value in \code{offset} now stops,
            naming the rows, where its draws were missing silently, and
            \code{predict()} without \code{newdata} given \code{offset} now
            stops, where it ignored the offset silently.
      \item A fit with a fixed factor, \code{test} or \code{treatment} data, and a
            dropped row that held the only instance of a level of the factor
            stopped when its test sample was extracted, whatever dropped the
            row, as in 0.0-13; the test sample now extracts. The same stop met
            a fixed column the fit drops as collinear with another, in
            \code{test}, \code{treatment} and \code{predict()} new data.
      \item \code{offset_test} must be one number or one per test row, and a
            missing value on a test row the fit keeps stops the fit, unless the
            action is \code{na.omit} or \code{na.exclude}, which drop the row
            from the test sample as training drops it (a \code{treatment} fit
            still stops). Under \code{na.omit} it is cut by the dropped rows,
            where it used to be recycled onto the wrong rows.
      \item A fit given \code{seed} leaves R's generator as it found it.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item A variable inside \code{k = chi(...)} in \code{bart_args} was
            looked up inside \code{stan4bart} and could fail or take
            \code{stan4bart}'s own value; every name in a \code{bart_args}
            prior is now looked up where the call wrote it, in
            \code{stan4bart} and \code{mvbart}. A prior passed on through
            \code{...} also works.
    }
  }
}
\section{CHANGES IN VERSION 0.0-13.1}{
  \subsection{BUG FIXES}{
    \itemize{
      \item Compiles and fits under Eigen 5, which a coming release of
            \pkg{RcppEigen} brings; the package failed to compile there,
            and once compiled crashed when fitting. Report and fix thanks
            to Dirk Eddelbuettel.
    }
  }
}
\section{CHANGES IN VERSION 0.0-8}{
  \subsection{BUG FIXES}{
    \itemize{
      \item No longer uses \code{rpath} on Window64 arm. PR thanks to
            Andrew Johnson.
    }
  }
}
\section{CHANGES IN VERSION 0.0-7}{
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{extract} argument now works correctly with varcount. Bug
            report thanks to Joshua Bon.
      \item \code{predict} now works with single chains. Bug report thanks to
            github user Pentaonia (Louis).
    }
  }
}
\section{CHANGES IN VERSION 0.0-4}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item An experimental implementation of callbacks has been added as
            has the option to avoid writing out the full set of Stan and
            BART samples. This allows a model to be fit just saving samples
            of the quantity of interested.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{treated} argument now works correctly with logical vectors.
    }
  }
}
\section{CHANGES IN VERSION 0.0-3}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{extract} now accepts as a type \code{"trees"}, which
            allows for easier inspection of models fit with
            \code{bart_args = list("keepTrees" = TRUE)}.
    }
  }
}
\section{CHANGES IN VERSION 0.0-2}{
  \itemize{
    \item Initial public release.
  }
}

