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
    15.499613458678883, 9.9848620141017772, 18.637219119606442, 19.231521621489961,
    14.848386933346339, 13.774536102617056, 15.227236594272537, 13.407287644005496,
    19.757981469292766, 11.19784707038289, 3.8087002238452747, 12.930826914945129,
    2.5134683463770182, 13.330729843680766),
  binary_thinned = c(
    -2.3983796759516993, -1.1035746966226903, 3.335073965973085, 4.4990855861579142,
    -1.2005532433331609, -4.9254683013542335, 2.1613597522429524, 3.8434463987076422,
    1.2795916809973624, -1.3298147143502907, 12.274210960608421, 13.783857678061539),
  binary_chains = c(
    -3.1974861522630142, 0.98821057987675598, 1.9710213164814263, 4.9519130207927482,
    -0.034303563335451148, -4.2270607225724488, 0.3511773004426284, 0.1418438363966148,
    6.6333794524340197, -0.59236850750930015, -5.2932157213887177, 0.78790545195851447,
    0.37745554585336505, 1.8470554313956065, -1.9977775883130959, -0.27664048181315071,
    1.1494293687357195, 0.37496077323912447, 1.8702370267280979, 0.98640510959931493,
    12.219824044552416, 10.835530233503635, 5.1878746557440678, 5.3267365991882292)
)

for (name in names(reference))
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12, info = name)
