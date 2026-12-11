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
    13.363489547020064, 13.242620692098573, 12.05296192083088, 19.570905801286777,
    12.609728843536578, 10.897850243381042, 18.41562078705056, 9.1775697778322822,
    16.59505021063633, 10.196188664596809, 2.003392319618444, 9.3895964558194027,
    2.0831820007539505, 11.161912062725143),
  binary_thinned = c(
    -2.2272235030632652, 4.2362312939859903, -1.5422392995055878, 1.3316419648553461,
    -2.1697453376405487, -1.0500216999989944, 2.1525263160465649, -1.3136355366089827,
    0.91956411629614232, -1.3367502519632048, 8.4177248618090381, 8.2431383967352421),
  binary_chains = c(
    -3.0867680540779117, -0.64770481496241494, 2.1245786345501712, 0.8656694646406673,
    -1.6764583855805828, -0.43872199098738029, 0.3116482785137662, -0.7811003611157068,
    0.50075712032219366, -1.9408127788604161, -0.19804355016135733, -0.73760114809838462,
    0.18071016615479985, 1.0644045423468698, -0.29432925729494563, -0.96234460887704376,
    0.10043155423284467, 0.32400928634412263, 1.2691292760684489, -0.24124916936165391,
    6.4183903374421414, 5.3014015626853475, 2.3530497254588574, 4.1405059697946447)
)

for (name in names(reference))
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12, info = name)
