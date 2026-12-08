# Compares the prior constructors' formals (names and defaults) with those of
# CRAN's current rstanarm, and exits 1 naming each difference. The nightly
# gates workflow runs it; by hand:
#   Rscript benchmarks/R/check-rstanarm-priors.R [rstanarm_source.tar.gz]
# stan4bart's copies are not exported, so they are read from its namespace.
#
# rstanarm is never installed or loaded: its source package is downloaded (or
# given) and only the constructors' definitions in its R files are evaluated,
# so its dependencies are not needed and a failure to load it cannot hide the
# comparison. Exit 2 means the comparison could not be made.

constructors <- c("normal", "student_t", "cauchy", "hs", "hs_plus", "laplace",
                  "lasso", "product_normal", "exponential", "decov", "lkj",
                  "dirichlet", "R2")

fail <- function(...) {
  cat(..., "\n", sep = "")
  quit(status = 2L)
}

if (!requireNamespace("stan4bart", quietly = TRUE)) {
  err <- tryCatch({ loadNamespace("stan4bart"); "" },
                  error = function(e) conditionMessage(e))
  fail("package stan4bart does not load: ", err)
}

args <- commandArgs(TRUE)
repos <- "https://cloud.r-project.org"
tarball <- if (length(args) > 0L) args[1L] else {
  av <- utils::available.packages(repos = repos, type = "source")
  if (!"rstanarm" %in% rownames(av)) fail("rstanarm is not on ", repos)
  ver <- av["rstanarm", "Version"]
  dest <- file.path(tempdir(), sprintf("rstanarm_%s.tar.gz", ver))
  url <- sprintf("%s/src/contrib/rstanarm_%s.tar.gz", repos, ver)
  if (utils::download.file(url, dest, quiet = TRUE, mode = "wb") != 0L)
    fail("could not download ", url)
  dest
}

exdir <- file.path(tempdir(), "rstanarm-src")
dir.create(exdir)
utils::untar(tarball, exdir = exdir)
rfiles <- list.files(file.path(exdir, "rstanarm", "R"), pattern = "\\.[Rr]$",
                     full.names = TRUE)
if (length(rfiles) == 0L) fail("no R files in ", tarball)
version <- read.dcf(file.path(exdir, "rstanarm", "DESCRIPTION"), "Version")[1L]

# the constructors' definitions only: top-level `name <- function(...) ...`
theirs <- list()
for (f in rfiles) {
  for (e in parse(f, keep.source = FALSE)) {
    if (is.call(e) && (identical(e[[1L]], as.name("<-")) ||
                       identical(e[[1L]], as.name("="))) &&
        is.name(e[[2L]]) && as.character(e[[2L]]) %in% constructors &&
        is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function")))
      theirs[[as.character(e[[2L]])]] <- eval(e[[3L]], baseenv())
  }
}

deparse_formals <- function(f)
  vapply(formals(f), function(x) paste(deparse(x), collapse = ""), "")
show <- function(x) paste(names(x), x, sep = " = ", collapse = ", ")

cat("rstanarm", version, "\n")
differ <- character()
for (nm in constructors) {
  ours <- get0(nm, envir = asNamespace("stan4bart"), inherits = FALSE)
  if (!is.function(ours) || is.null(theirs[[nm]])) {
    differ <- c(differ, sprintf("%s: missing from %s", nm,
                                if (!is.function(ours)) "stan4bart" else "rstanarm"))
  } else if (!identical(deparse_formals(ours), deparse_formals(theirs[[nm]]))) {
    differ <- c(differ, sprintf("%s: stan4bart (%s) vs rstanarm (%s)", nm,
                                show(deparse_formals(ours)),
                                show(deparse_formals(theirs[[nm]]))))
  }
}

if (length(differ) > 0L) {
  cat("constructors differing from rstanarm:\n")
  cat(paste0("  ", differ), sep = "\n")
  quit(status = 1L)
}
cat("all", length(constructors), "constructors match rstanarm's formals\n")
