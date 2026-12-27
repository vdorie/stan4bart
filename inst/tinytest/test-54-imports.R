# library(stan4bart) attaches this package alone; dbarts is loaded, with its
# shared object, and its extract() is passed on.
depends <- utils::packageDescription("stan4bart", fields = "Depends")
expect_false(grepl("dbarts", depends, fixed = TRUE))
expect_true("dbarts" %in% names(getLoadedDLLs()))
expect_identical(stan4bart::extract, dbarts::extract)
expect_true("extract" %in% getNamespaceExports("stan4bart"))
