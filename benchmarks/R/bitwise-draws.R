# Writes the seeded-drift fits' draws as 17-digit text, one value per line
# ("<fit> <index> <value>"), from whichever stan4bart is first on the library
# path. The pull request job runs it once against the base's install and once
# against the head's, with this file and the fits from the head's checkout, and
# compares the two outputs byte for byte. Usage:
#   Rscript benchmarks/R/bitwise-draws.R <fits file> <output file>
# where <fits file> is the head's inst/common/reproducibilityFits.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: bitwise-draws.R <fits file> <output file>")
library(stan4bart)
if (!identical(dbarts:::buildInfo()$mode, "reference"))
  stop("dbarts reports mode ", dbarts:::buildInfo()$mode, ", not reference")
# the fits read friedmanData.R from the installed package; the fits file itself
# comes from the checkout so that both installs run the same fits
source(args[1L], local = TRUE)
# from both starts: the recorded one, and lme4's, which is stan4bart()'s own
with_lme4 <- reproducibilityValues(lme4 = TRUE)
names(with_lme4) <- paste0(names(with_lme4), "_lme4")
values <- c(reproducibilityValues(), with_lme4)
lines <- unlist(lapply(names(values), function(name)
  sprintf("%s %d %.17g", name, seq_along(values[[name]]), values[[name]])))
writeLines(lines, args[2L])
cat("stan4bart", as.character(packageVersion("stan4bart")), "from",
    dirname(system.file(package = "stan4bart")), ":", length(lines), "values\n")
