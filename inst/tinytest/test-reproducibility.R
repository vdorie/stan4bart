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

# A logit fit, last, so that recording it moved no value above.
values$binary_logit <- pinned(fit(yb ~ bart(. - g.1 - g.2 - X4 - z - y) + X4 + z + (1 | g.1), 2L,
                                  family = binomial))

reference <- list(
  continuous = c(
    13.363489547020064, 13.242620692098573, 12.05296192083088, 19.570905801286777,
    12.609728843536578, 10.897850243381042, 18.41562078705056, 9.1775697778322822,
    16.59505021063633, 10.196188664596809, 2.003392319618444, 9.3895964558194027,
    2.0831820007539505, 11.161912062725143),
  binary_thinned = c(
    -3.6464920738503954, -0.30049542220302516, 1.7647433410032773, 4.1603019764084284,
    -1.3373775048278105, -2.6483017251028649, 1.8073453196184119, 1.9431226908832206,
    0.032003336849426134, -4.7715831933808612, 9.0066037807822479, 9.7019006484312271),
  binary_chains = c(
    -2.5417742539139079, 0.32351620532904168, 1.5005800214735738, 3.1995009767880744,
    -0.25995321279098516, -0.16337566215644372, 1.2223339943165081, 0.37709925005392675,
    1.5051300627654753, 0.26982479437414175, -0.86068856286368733, -0.62871002369744089,
    0.14284135120098784, 1.2922870810628106, -0.64555505831072035, -0.85176830550546745,
    0.011158307771509612, -0.77653249476611352, 1.3410576797221452, -0.2863348743782072,
    5.7652074842102499, 5.0907481184600378, 3.5986633675509978, 4.8661064307577728),
  binary_logit = c(
    -2.225729865270158, 1.2457397904603784, -2.6770050979000186, 4.2436132672062854,
    -0.82428387086175903, 0.5059408729709074, 0.38351084351266262, -2.4788236619361617,
    3.4142174671407814, -4.9872448045736597, -2.1197885472258289, -0.54104829418070022,
    -3.6918596201985068, 2.8491733195769453, -3.5964636440361915, -2.4226839299751326,
    -0.95512286723239548, -0.6876652908939862, 1.6256532711755121, -2.6354283430619518,
    8.9548280527917381, 8.1132514480814848, 9.9394886168434056, 11.956139752354694)
)

# A failure names how far each pin moved, which tells a last-bit difference
# between machines from a change in the draws.
for (name in names(reference)) {
  moved <- if (length(values[[name]]) == length(reference[[name]]))
    max(abs(values[[name]] - reference[[name]]) / abs(reference[[name]])) else NA_real_
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12,
               info = sprintf("%s: largest relative difference %.3g", name, moved))
}
