# Compares the prior constructors' formals (names and defaults) with the
# installed rstanarm's, and exits 1 naming each difference. The nightly gates
# workflow installs CRAN's rstanarm and runs this; by hand:
#   Rscript benchmarks/R/check-rstanarm-priors.R
# stan4bart's copies are not exported, so they are read from its namespace.

for (pkg in c("stan4bart", "rstanarm"))
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("package", pkg, "is not installed\n")
    quit(status = 2L)
  }

constructors <- c("normal", "student_t", "cauchy", "hs", "hs_plus", "laplace",
                  "lasso", "product_normal", "exponential", "decov", "lkj",
                  "dirichlet", "R2")

formals_of <- function(pkg, nm) {
  f <- get0(nm, envir = asNamespace(pkg), inherits = FALSE)
  if (!is.function(f)) return(NULL)
  vapply(formals(f), function(x) paste(deparse(x), collapse = ""), "")
}

cat("rstanarm", as.character(utils::packageVersion("rstanarm")), "\n")
differ <- character()
for (nm in constructors) {
  ours <- formals_of("stan4bart", nm)
  theirs <- formals_of("rstanarm", nm)
  if (is.null(ours) || is.null(theirs)) {
    differ <- c(differ, sprintf("%s: missing from %s", nm,
                                if (is.null(ours)) "stan4bart" else "rstanarm"))
  } else if (!identical(ours, theirs)) {
    show <- function(x) paste(names(x), x, sep = " = ", collapse = ", ")
    differ <- c(differ, sprintf("%s: stan4bart (%s) vs rstanarm (%s)", nm,
                                show(ours), show(theirs)))
  }
}

if (length(differ) > 0L) {
  cat("constructors differing from rstanarm:\n")
  cat(paste0("  ", differ), sep = "\n")
  quit(status = 1L)
}
cat("all", length(constructors), "constructors match rstanarm's formals\n")
