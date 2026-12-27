# "stan", the parametric part's name through 0.0-13, is read for one release
# wherever a user writes it: the element of 'skip', the type of extract() and
# fitted(), and the component of a fit and of its warmup

set.seed(2L)
df <- data.frame(x1 = rnorm(40L), xb = runif(40L), g = factor(rep(1:5, 8L)))
df$y <- df$x1 + sin(6 * df$xb) + rnorm(5L)[df$g] + rnorm(40L, 0, 0.5)

fit_call <- function(...)
  stan4bart(y ~ x1 + (1 | g) + bart(xb), df, chains = 2L, cores = 1L, warmup = 6L, iter = 14L,
            seed = 1L, verbose = -1L, bart_args = list(n.trees = 4L), ...)

# lme4's own warning, where it is not installed, is not of a name
warnings_of <- function(expr) {
  seen <- character(0L)
  value <- withCallingHandlers(expr, warning = function(w) {
    if (!startsWith(conditionMessage(w), "lme4 is not installed")) seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = seen)
}

name_keys <- c("stan_skip", "stan_type", "stan_component", "stan_componentwarmup$")
new_session <- function() for (key in name_keys) assign(key, NULL, envir = stan4bart:::.message_env)

# Each time the old spelling gives what the new one does, and it warns once a
# session, in these words
expect_old_name <- function(old, new, words, info) {
  new_session()
  written <- warnings_of(new())
  expect_identical(written$warnings, character(0L), info = info)
  first <- warnings_of(old())
  expect_identical(first$warnings, paste0(words, " (once per session)"), info = info)
  expect_identical(first$value, written$value, info = info)
  again <- warnings_of(old())
  expect_identical(again$warnings, character(0L), info = info)
  expect_identical(again$value, written$value, info = info)
}
deprecated <- function(old, new)
  paste0(old, " is deprecated and will be removed in a future release; use ", new)

fit <- fit_call(save_warmup = TRUE)
draws <- unclass(fit)$parametric

# the element of 'skip'
drawn <- function(skip) fit_call(skip = skip)[c("bart_train", "parametric")]
skip_words <- deprecated("'stan' in 'skip'", "'parametric', as in skip = c(bart = 1, parametric = 3)")
expect_old_name(function() drawn(c(bart = 1, stan = 3)), function() drawn(c(bart = 1, parametric = 3)),
                skip_words, "skip, both")
expect_old_name(function() drawn(c(stan = 2)), function() drawn(c(parametric = 2)), skip_words, "skip, one")
expect_error(fit_call(skip = c(stan = 2, parametric = 2)), "'skip' names both 'parametric' and 'stan', its old name")

# a single number is for both parts, a pair without names is BART's and then the
# parametric part's, and an element left out is 1
expect_identical(drawn(2), drawn(c(bart = 2, parametric = 2)))
expect_identical(drawn(c(1, 3)), drawn(c(parametric = 3, bart = 1)))
expect_identical(drawn(c(parametric = 3)), drawn(c(1, 3)))
expect_false(identical(drawn(c(1, 3)), drawn(1)))

# the type
type_words <- deprecated("type = \"stan\"", "type = \"parametric\"")
expect_old_name(function() extract(fit, "stan"), function() extract(fit, "parametric"), type_words, "extract")
expect_old_name(function() extract(fit, "stan", include_warmup = "only", combine_chains = FALSE),
                function() extract(fit, "parametric", include_warmup = "only", combine_chains = FALSE),
                type_words, "extract, warmup")
expect_old_name(function() fitted(fit, "stan"), function() fitted(fit, "parametric"), type_words, "fitted")
expect_identical(extract(fit, "parametric", combine_chains = FALSE), draws)
# the whole old default, as a wrapper written for 0.0-13 forwards it
old_types <- sub("^parametric$", "stan", eval(formals(stan4bart:::extract.stan4bartFit)$type))
expect_old_name(function() extract(fit, old_types), function() extract(fit), type_words, "whole default")
# predict() never had it, and refuses it as any other
new_session()
refused <- warnings_of(tryCatch(predict(fit, df, type = "stan"), error = function(e) "refused"))
expect_identical(refused, list(value = "refused", warnings = character(0L)))

# the component
expect_true("parametric" %in% names(fit))
expect_false("stan" %in% names(fit))
fit_words <- deprecated("'fit$stan'", "'fit$parametric'")
warmup_words <- deprecated("'fit$warmup$stan'", "'fit$warmup$parametric'")
expect_old_name(function() fit$stan, function() fit$parametric, fit_words, "$")
expect_old_name(function() fit[["stan"]], function() fit[["parametric"]], fit_words, "[[")
expect_old_name(function() unname(fit[c("k", "stan")]), function() unname(fit[c("k", "parametric")]),
                fit_words, "[")
expect_old_name(function() fit$warmup$stan, function() fit$warmup$parametric, warmup_words, "warmup$")
expect_old_name(function() fit[["warmup"]][["stan"]], function() fit[["warmup"]][["parametric"]],
                warmup_words, "warmup[[")
expect_old_name(function() fit[[c("warmup", "stan")]], function() fit[[c("warmup", "parametric")]],
                warmup_words, "[[ of two names")
expect_identical(fit[[c("warmup", "parametric")]], fit$warmup$parametric)
expect_error(fit[[c("nothing", "stan")]])
expect_identical(fit$parametric, draws)
expect_identical(warnings_of(names(fit[c("stan", "bart_train")]))$value, c("stan", "bart_train"))
expect_identical(fit$warmup$parametric, unclass(fit)$warmup$parametric)

# assigned to, for the readers of the fit to find
changed <- function(name) warnings_of({
  fit[[name]]["aux.1", , ] <- 2
  fit$warmup[[name]]["aux.1", , ] <- 3
  list(names(fit), class(fit), names(fit$warmup), extract(fit, "sigma", include_warmup = TRUE))
})$value
expect_identical(changed("stan"), changed("parametric"))
changed_by_vector <- function(name) warnings_of({
  value <- draws
  value["aux.1", , ] <- 2
  fit[name] <- list(value)
  fit[[c("warmup", name)]]["aux.1", , ] <- 3
  list(names(fit), class(fit), names(fit$warmup), extract(fit, "sigma", include_warmup = TRUE))
})$value
expect_identical(changed_by_vector("stan"), changed("parametric"))
expect_identical(changed_by_vector("parametric"), changed("parametric"))
expect_equal(unique(as.vector(changed("stan")[[4L]])), c(3, 2))
slim <- fit
warnings_of(slim$stan <- NULL)
expect_identical(names(slim), setdiff(names(fit), "parametric"))
expect_identical(class(slim), "stan4bartFit")

# In all else a fit is the list it was: by position, by part of a name, whole,
# out of range, printed by str() and saved
expect_identical(lapply(fit, identity), as.list(unclass(fit)))
for (name in setdiff(names(fit), "warmup")) {
  expect_identical(fit[[name]], unclass(fit)[[name]], info = name)
  expect_identical(eval(call("$", quote(fit), name)), unclass(fit)[[name]], info = name)
}
expect_identical(fit$bart_t, fit$bart_train)
expect_null(fit[["bart_t"]])
expect_identical(fit[["bart_t", exact = FALSE]], fit$bart_train)
expect_null(fit$nothing)
expect_error(fit[[100L]], "subscript out of bounds")
expect_identical(fit[1:3], unclass(fit)[1:3])
expect_identical(fit[c("y", "nothing")], unclass(fit)[c("y", "nothing")])
expect_identical(fit[-1L], unclass(fit)[-1L])
expect_identical(fit[], unclass(fit)[])
expect_identical(fit["y", drop = FALSE], unclass(fit)["y"])
expect_error(fit[1L, 2L], "incorrect number of dimensions")
other <- fit
plain <- unclass(fit)
other[c("y", "mine")] <- plain[c("y", "mine")] <- list(1, 2)
other[["mine"]] <- plain[["mine"]] <- 3
other["k"] <- plain["k"] <- list(NULL)
other["X"] <- plain["X"] <- NULL
expect_identical(unclass(other), plain)
expect_identical(class(other), "stan4bartFit")
# a part of a name is told of where base R is asked to
old_option <- options(warnPartialMatchDollar = TRUE)
expect_identical(warnings_of(fit$bart_t)$warnings, "partial match of 'bart_t' to 'bart_train'")
expect_identical(warnings_of(fit$bart_train)$warnings, character(0L))
options(old_option)
expect_identical(warnings_of(fit$bart_t)$warnings, character(0L))
new_session()
shown <- warnings_of(capture.output(str(fit, max.level = 2L)))
expect_identical(shown$warnings, character(0L))
expect_identical(shown$value[-1L][seq_along(names(fit))],
                 capture.output(str(unclass(fit), max.level = 2L))[-1L][seq_along(names(fit))])
expect_false(any(grepl("stan4bartWarmup", shown$value)))
reloaded <- unserialize(serialize(fit, NULL))
expect_identical(reloaded$parametric, draws)
# the class of a warmup that was read is not seen, and no write stores it
expect_identical(capture.output(print(fit$warmup)), capture.output(print(unclass(fit)$warmup)))
expect_identical(capture.output(str(fit$warmup)), capture.output(str(unclass(fit)$warmup)))
written <- fit
written$warmup$mine <- 1
expect_identical(written$warmup$mine, 1)
written["again"] <- list(fit$warmup)
written[["more"]] <- fit$warmup
for (name in c("warmup", "again", "more")) expect_identical(class(unclass(written)[[name]]), "list", info = name)
expect_null(attr(unclass(reloaded)$warmup, "class"))

# A fit saved by an earlier version holds the draws as "stan", in its warmup as
# well. Every reader reads it as it reads the fit it was, and so does each name
saved <- unclass(fit)
names(saved)[names(saved) == "parametric"] <- "stan"
names(saved$warmup)[names(saved$warmup) == "parametric"] <- "stan"
class(saved) <- "stan4bartFit"
saved <- unserialize(serialize(saved, NULL))
new_session()
read <- warnings_of({
  for (type in c("ev", "fixef", "ranef", "Sigma", "sigma", "varcount", "indiv.fixef", "indiv.ranef", "parametric")) {
    for (include in list(FALSE, TRUE, "only"))
      expect_identical(extract(saved, type, include_warmup = include), extract(fit, type, include_warmup = include),
                       info = paste(type, include))
    expect_identical(fitted(saved, type), fitted(fit, type), info = type)
  }
  expect_identical(as.array(saved, include_warmup = TRUE), as.array(fit, include_warmup = TRUE))
  expect_identical(as.matrix(saved), as.matrix(fit))
  expect_identical(residuals(saved), residuals(fit))
  expect_identical(capture.output(print(saved)), capture.output(print(fit)))
  expect_identical(capture.output(print(summary(saved))), capture.output(print(summary(fit))))
  expect_identical(saved$parametric, draws)
  expect_identical(saved$warmup$parametric, fit$warmup$parametric)
  expect_identical(saved[[c("warmup", "parametric")]], fit$warmup$parametric)
})
expect_identical(read$warnings, character(0L))
expect_warning(expect_identical(saved$stan, draws), "'fit$stan' is deprecated", fixed = TRUE)
expect_warning(expect_identical(saved$warmup$stan, fit$warmup$parametric), "'fit$warmup$stan' is deprecated",
               fixed = TRUE)
saved$parametric["aux.1", , ] <- 2
expect_true(all(extract(saved, "sigma") == 2))
saved["parametric"] <- list(draws + 1)
expect_identical(saved$parametric, draws + 1)
saved[[c("warmup", "parametric")]] <- draws
expect_identical(saved$warmup$parametric, draws)
expect_identical(sum(names(saved) %in% c("stan", "parametric")), 1L)
expect_identical(sum(names(saved$warmup) %in% c("stan", "parametric")), 1L)

# keep_fits = FALSE keeps none of these draws under either name
bare <- fit_call(keep_fits = FALSE)
expect_null(bare$parametric)
new_session()
expect_warning(expect_null(bare$stan), "deprecated")
new_session()
