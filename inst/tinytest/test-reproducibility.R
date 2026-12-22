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
    -2.2272235030632652, 4.2362312939859903, -1.5422392995055878, 1.3316419648553461,
    -2.1697453376405487, -1.0500216999989944, 2.1525263160465649, -1.3136355366089827,
    0.91956411629614232, -1.3367502519632048, 8.4177248618090381, 8.2431383967352421),
  binary_chains = c(
    -3.0867680540779117, -0.64770481496241494, 2.1245786345501712, 0.8656694646406673,
    -1.6764583855805828, -0.43872199098738029, 0.3116482785137662, -0.7811003611157068,
    0.50075712032219366, -1.9408127788604161, -0.19804355016135733, -0.73760114809838462,
    0.18071016615479985, 1.0644045423468698, -0.29432925729494563, -0.96234460887704376,
    0.10043155423284467, 0.32400928634412263, 1.2691292760684489, -0.24124916936165391,
    6.4183903374421414, 5.3014015626853475, 2.3530497254588574, 4.1405059697946447),
  binary_logit = c(
    -1.162145592500536, -1.4725875201122158, -2.1474702422441818, 0.76504915923256167,
    -1.6857848945812008, -3.8875885056540493, 3.0622061998103014, -0.12475821953885058,
    0.095549292806268671, -4.1434066291993936, -0.49577258381873257, -2.5681832255691375,
    0.25298913075259577, 2.1831197783233813, -4.3985142551986698, -1.9695746336712787,
    2.2732627301066133, -1.1827466471775097, 3.4691558947207817, -4.0785496223005939,
    5.1711938861299052, 9.594931287353317, 14.302433506190914, 11.656782572087971)
)

# A failure names how far each pin moved, which tells a last-bit difference
# between machines from a change in the draws.
for (name in names(reference)) {
  moved <- if (length(values[[name]]) == length(reference[[name]]))
    max(abs(values[[name]] - reference[[name]]) / abs(reference[[name]])) else NA_real_
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12,
               info = sprintf("%s: largest relative difference %.3g", name, moved))
}
