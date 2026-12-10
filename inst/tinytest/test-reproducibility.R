# Seeded-drift tripwire, not a correctness test: pins draws from a fixed seed,
# so a change that moves them - the order in which a draw reaches the
# parametric part, the offset it is recorded less, the latents each chain
# starts from - is caught. After an intentional shift, rerun the fits below,
# print the pinned values with sprintf("%.17g"), and check that they moved by a
# plausible magnitude.
#
# The values are exact, so they are checked only where draws are exactly
# reproducible: dbarts' reference build (its fixed-order draw path), on the
# arm64 macOS toolchain they were recorded with. A WALNUTS trajectory turns a
# last-bit difference into another draw, so no tolerance carries them to
# another platform.
if (!identical(dbarts:::buildInfo()$mode, "reference") ||
    !identical(Sys.info()[["sysname"]], "Darwin") || !identical(R.version$arch, "aarch64")) {
  exit_file("seeded-drift snapshots are pinned to dbarts' reference build on arm64 macOS")
}

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)
set.seed(99)
testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)
df <- with(testData, data.frame(x, g.1, g.2, y, z))
df$yb <- as.integer(testData$y > median(testData$y))
rm(testData)

fit <- function(formula, chains, ...)
  stan4bart(formula, df, verbose = -1L, chains = chains, cores = 1L, warmup = 10L, iter = 20L,
            seed = 3L, bart_args = list(n.trees = 15L), ...)
# each chain's BART fit at five rows, its residual standard deviation where it
# has one and its first coefficient, at the first and last sampling draws
pinned <- function(fit) {
  draws <- c(1L, dim(fit$stan)[2L])
  rows <- intersect(c("aux.1", "beta.1"), rownames(fit$stan))
  c(fit$bart_train[c(1L, 25L, 50L, 75L, 100L), draws, ], fit$stan[rows, draws, ])
}
values <- list(
  continuous = pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 + X4 | g.1) + (1 | g.2), 1L)),
  binary_thinned = pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 1L,
                              skip = c(bart = 2L, stan = 1L))),
  binary_chains = pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 2L)))

reference <- list(
  continuous = c(
    12.652872489742586, 15.813813710108715, 13.300345056967966, 16.119615267197368,
    9.1869408118825397, 10.389778791151834, 17.38541870011511, 11.780006329368703,
    18.278090002736786, 11.472565968490677, 2.2689067466725916, 10.838000307491647,
    2.1317258431714738, 10.467156680168111),
  binary_thinned = c(
    -1.922089355782286, 2.569621062734349, -0.087513923248441206, 1.4228971328553826,
    -2.3326128780983031, -3.5193936079643255, 3.9811718517551888, -0.37030010794359658,
    6.1155126708882692, -1.0412032430832254, 8.4172855403800231, 7.7482557238239895),
  binary_chains = c(
    -2.3644231208433806, -0.60753983071255457, 1.9885822742119159, 0.23714804449596816,
    -0.14868457157229378, -0.45968371632149285, 1.2902095770186257, 1.8581820238283431,
    1.8681016916783104, -2.1724002683324595, -0.066421524456922842, 0.061418439739380881,
    -0.13975921622248333, 1.4234292635559829, -0.34819573071077764, -2.2054659304872954,
    -0.79639147388707932, 0.19996144343210842, 1.1671672409733755, 0.14920263526129485,
    5.6331474090090659, 6.310647279166103, 2.3528678676002279, 3.6333778199879583)
)

for (name in names(reference))
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12, info = name)
