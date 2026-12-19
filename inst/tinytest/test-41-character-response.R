# a response of two character values is refused: its sort order, which depends
# on the locale, would pick the success

options(mc.cores = 1L)
set.seed(41)
n <- 80L
df <- data.frame(x1 = runif(n), x2 = runif(n), g = gl(4L, n %/% 4L))
y01 <- rbinom(n, 1L, plogis(2 * (df$x1 - 0.5)))
df$y01 <- y01
df$ylog <- y01 == 1L
df$yfac <- factor(ifelse(y01 == 1L, "yes", "no"), levels = c("no", "yes"))
df$ychar <- ifelse(y01 == 1L, "yes", "no")

message <- paste0(
  "the response must be binary, and a character response does not say ",
  "which value is the success: write factor(ychar, levels = c(\"yes\", ",
  "\"no\")) if \"no\" is the success, or factor(ychar, levels = c(\"no\", ",
  "\"yes\")) if \"yes\" is, or 0/1"
)
fit_with <- function(formula, ...) {
  set.seed(1)
  stan4bart(formula, df, cores = 1, verbose = -1L, chains = 1, warmup = 4,
            iter = 8, bart_args = list(n.trees = 5), ...)
}

expect_error(fit_with(ychar ~ bart(x1 + x2) + (1 | g)), message, fixed = TRUE)
expect_error(fit_with(ychar ~ bart(x1 + x2) + (1 | g), family = binomial()),
             message, fixed = TRUE)
expect_error(fit_with(ychar ~ bart(x1 + x2) + (1 | g), family = "probit"),
             message, fixed = TRUE)

# a factor, a logical and 0/1 fit, and draw alike
fits <- lapply(c("y01", "yfac", "ylog"), function(name)
  fit_with(as.formula(paste(name, "~ bart(x1 + x2) + (1 | g)"))))
expect_identical(extract(fits[[1L]]), extract(fits[[2L]]))
expect_identical(extract(fits[[1L]]), extract(fits[[3L]]))
