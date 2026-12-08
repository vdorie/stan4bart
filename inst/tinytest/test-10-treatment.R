# stan4bart treatment argument

source(system.file("common", "friedmanData.R", package = "stan4bart"), local = TRUE)

testData <- generateFriedmanData(100, TRUE, TRUE, FALSE)
rm(generateFriedmanData)

df <- with(testData, data.frame(x, g.1, g.2, y, z))

# works with logical treatment
df$z <- df$z > 0

fit <- stan4bart(y ~ bart(. - g.1 - g.2 - X4 - z) + X4 + z + (1 + X4 | g.1) + (1 | g.2), df,
                 cores = 1, verbose = -1L, chains = 3, warmup = 7, iter = 13,
                 bart_args = list(n.trees = 11),
                 treatment = z)
expect_inherits(fit, "stan4bartFit")

expect_inherits(fitted(fit, sample = "test"), "numeric")

# a treatment that is no column of the fit's frame is refused, saying which
# way it fails
df$u <- as.numeric(df$z)
form <- y ~ bart(X1 + X2 + X3) + X4 + z + (1 | g.1)
expect_error(stan4bart(form, df, cores = 1, verbose = -1L, chains = 1, warmup = 1, iter = 2,
                       bart_args = list(n.trees = 3), treatment = u),
             "'u' is not a variable of the formula", fixed = TRUE)
expect_error(stan4bart(form, df, cores = 1, verbose = -1L, chains = 1, warmup = 1, iter = 2,
                       bart_args = list(n.trees = 3), treatment = 3),
             "'treatment' argument must be a character or symbol", fixed = TRUE)
