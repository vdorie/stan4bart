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
# another platform. A fit with a group term also starts from lme4's estimates,
# whose last digits follow the Eigen version lme4 was compiled with.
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

# The coefficients drawn beside the parametric sampler, which the fits above,
# under the default normal prior, do not take. The hs() fit takes its range and
# its start from a linear model: with lme4's, its last trajectories enlarge a
# difference of 1e-12 to 1e-6, so two builds of one lme4 version disagree.
values$continuous_hs <- pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.1), 1L, prior = hs(),
                                   bart_range = "lm"))
values$continuous_lasso <- pinned(fit(y ~ bart(. - g.1 - g.2 - X4 - z - yb) + X4 + z + (1 | g.1), 1L, prior = lasso()))

reference <- list(
  continuous = c(
    14.985178859375779, 14.576685518940003, 13.369360752426548, 17.754097623002458,
    10.410119232434036, 12.643966938025514, 16.287638973301117, 13.692817563887321,
    19.407707741922472, 10.394993268269431, 1.9827125673300163, 10.377319008396967,
    2.1340728365106729, 11.994844045369421),
  binary_thinned = c(
    -2.1112883439393744, 0.8437126725263282, 0.32586879417891357, 2.6395328830623077,
    0.51485311447849025, -2.8792646358823859, -2.3759419943589157, 0.081034608809282815,
    1.9802755965038457, -0.37131908868273178, 5.7866856896852878, 6.9127982456431267),
  binary_chains = c(
    -4.2152829924934982, -0.6881676134979946, 1.7802130621676664, -1.0549947498071357,
    0.78064166290417392, -4.9830399849127431, 0.021612590811686427, 1.0891976426047179,
    0.069092166165742874, -0.89392255657557551, -1.6417631994761477, 0.4144035495343914,
    -1.9518152592337068, 0.79412235709426859, -1.9518152592337072, -2.3909239570534386,
    -1.0566986160000771, -1.9245327183581811, 1.1858529666237017, -1.3461194440125193,
    6.5861550443511563, 6.9124328223993352, 4.525226730477983, 7.3959339451238924),
  long_warmup = c(
    12.806677022526822, 14.221517264800603, 13.117798835704439, 18.313434462467249,
    8.2992845890430438, 11.823060697056016, 15.354627601321969, 10.449638156573895,
    17.712562026123095, 10.926329168739763, 1.8279317908556241, 11.40566112091831,
    2.0926652298290995, 13.590573082488769),
  binary_logit = c(
    -2.9303586188743322, 1.0667340695932617, -0.52908539607456806, 1.0339125221466365,
    -2.9520208851381939, -4.7579736379490045, -1.5741795362663029, -1.916402168754535,
    3.7221649352467807, -4.0934209344191963, -1.8188464101975255, 0.77988550185971084,
    -1.477793608419125, 1.1582964213462787, -1.8732039535084435, 0.92560270874808692,
    2.6710118325004362, -1.7094548191995704, 2.4982893948295462, -3.1350901072125699,
    8.2698865415417835, 12.529635492283893, 6.7329154526566004, 8.6068211608194201),
  continuous_as_written = c(
    10.563430491289415, 14.756739479665089, 12.796540890611929, 14.450747311701599,
    12.256337589869723, 9.2191535696910023, 15.830051502817662, 11.035113241017481,
    18.342502119168806, 10.009236736427313, 2.3287098449762968, 9.4406996521997133,
    1.8381618370309618, 9.3793147171934041),
  continuous_hs = c(
    12.835601700411209, 14.269182138267768, 12.674423524547684, 20.41912085105028,
    12.445569381337375, 12.667391797320642, 15.381904158998644, 12.375214748548069,
    16.719456267997366, 10.690145322735463, 2.4021815537552196, 10.945776317635936,
    2.1892438130477823, 10.168873166040244),
  continuous_lasso = c(
    12.944134368144409, 14.927121010833279, 14.169117634352485, 15.411728484231913,
    13.363889628753894, 13.231756020738233, 15.886619960983259, 12.893057245169793,
    18.804373840358494, 11.972919842230311, 3.4200466904451066, 11.778951042972777,
    2.4706201931407601, 10.271109418300156)
)

# A failure names how far each pin moved, which tells a last-bit difference
# between machines from a change in the draws.
for (name in names(reference)) {
  moved <- if (length(values[[name]]) == length(reference[[name]]))
    max(abs(values[[name]] - reference[[name]]) / abs(reference[[name]])) else NA_real_
  expect_equal(values[[name]], reference[[name]], tolerance = 1e-12,
               info = sprintf("%s: largest relative difference %.3g", name, moved))
}
