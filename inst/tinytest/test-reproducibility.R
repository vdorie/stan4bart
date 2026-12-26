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

source(system.file("common", "reproducibilityFits.R", package = "stan4bart"), local = TRUE)
values <- reproducibilityValues()
setup <- reproducibilitySetup()
fit <- setup$fit
pinned <- setup$pinned

# A logit fit, after the others, so that recording it moved no value above.
values$binary_logit <- pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 2L,
                                  family = binomial))

# The first fit with its group slope's predictor as written: the draws from
# before stan4bart centered and scaled it.
values$continuous_as_written <- pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 + X4 | g.1) + (1 | g.2),
                                           1L, prior_covariance = decov(autoscale = FALSE)))

reference <- list(
  continuous = c(
    15.198114923329936, 14.891665162852185, 13.192380371436562, 17.466547281738187,
    10.575910714922703, 13.408609714063735, 16.633980366858978, 10.889588488401406,
    18.740563071360128, 10.798473489440246, 2.0189252944486098, 10.861468501811897,
    1.8087364137443167, 12.625257852248234),
  binary_thinned = c(
    -2.1112883439393744, 0.8437126725263282, 0.32586879417891357, 2.6395328830623077,
    0.51485311447849025, -2.8792646358823859, -2.3759419943589157, 0.081034608809282815,
    1.9802755965038457, -0.37131908868273178, 5.7866856896852878, 6.9127982456431267),
  binary_chains = c(
    -4.2152829924934982, -0.6881676134979946, 1.7802130621676664, -1.0549947498071357,
    0.78064166290417392, -4.9830399849127431, 0.021612590811686427, 1.0891976426047179,
    0.069092166165742874, -0.89392255657557551, -0.71058512348952929, -1.1909392219905741,
    0.82649517990599386, 0.85734509993493435, 0.32246440890019612, 0.57476569357934926,
    -0.37755680395005031, -0.47601818696935339, 0.52886984459010655, -0.45885796589672811,
    6.5861550443511563, 6.9124328223993352, 4.3124806599393075, 3.7304597781837878),
  long_warmup = c(
    13.817126490855356, 16.094338992299399, 10.73669959991172, 20.633819922536247,
    10.736699599911717, 14.25992505584048, 16.059413561152233, 11.742499342647154,
    19.218427685098405, 11.742499342647152, 2.0451722658918263, 11.200972870176932,
    2.2756718268027241, 11.858481286435671),
  binary_logit = c(
    -2.9303586188743322, 1.0667340695932617, -0.52908539607456806, 1.0339125221466365,
    -2.9520208851381939, -4.7579736379490045, -1.5741795362663029, -1.916402168754535,
    3.7221649352467807, -4.0934209344191963, -3.083478652438862, 0.96239909541643365,
    -1.4795150702790716, 2.9065188294890705, -1.6154366280176298, -5.8104094963170345,
    2.32226257312659, 0.67410080407726181, 4.4698096073014355, 0.41816230909973351,
    8.2698865415417835, 12.529635492283893, 5.8136102649208885, 7.1733581687945795),
  continuous_as_written = c(
    11.380406418291971, 12.959303064477186, 10.896152647808545, 13.190120424353051,
    9.8096094684844246, 12.016838137134224, 15.214624245471949, 11.440177792998075,
    17.49243230722098, 11.357952510857613, 2.2111616911023626, 12.59919801595602,
    1.9336393284235187, 11.086048370787266)
)

# A failure names how far each pin moved, which tells a last-bit difference
# between machines from a change in the draws.
for (name in names(reference)) {
  moved <- if (length(values[[name]]) == length(reference[[name]]))
    max(abs(values[[name]] - reference[[name]]) / abs(reference[[name]])) else NA_real_
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12,
               info = sprintf("%s: largest relative difference %.3g", name, moved))
}
