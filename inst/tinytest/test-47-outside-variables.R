# A variable that the fit found outside its data: new rows are read for it
# first; without it there, a value for all rows or a table is the fit's, and a
# value for each training row stops the call, however many new rows there are.

set.seed(47)
n <- 40L
df <- data.frame(x = rnorm(n), z = rnorm(n), id = sample(n), g = rep_len(1:4, n), h = gl(5L, 8L))
df$y <- df$x + rnorm(n)
df$y2 <- df$z + rnorm(n)
new <- data.frame(x = rnorm(n), z = rnorm(n), id = sample(n), g = rep_len(4:1, n), h = gl(5L, 8L))
there <- cbind(new, v = rnorm(n), grp = rep_len(5:1, n))

v <- rnorm(n)
grp <- rep_len(1:5, n)
k <- 2
tab <- c(3, 1, 4, 1.5)
w <- abs(v) + 0.5
rates <- list(v = v)
timesk <- function(x) x * k
plusv <- function(x) x + v
named_v <- "v"
ids <- seq_len(n)
scores <- rnorm(n)
twice <- function(x) 2 * x
own <- list(timesk = timesk, deeper = list(positive = function(x) ifelse(x > 0, v, 0)))
row_v <- Vectorize(function(x, i) if (x > 0) v[i] else 0)
each_timesk <- Vectorize(function(x) x * k)
bend <- splinefun(seq(-4, 4, length.out = n), scores)
# functions kept in an environment, a data frame and an S4 object
kept_in <- new.env()
kept_in$timesk <- timesk
kept_in$plusv <- plusv
frame_of <- data.frame(name = c("timesk", "plusv"))
frame_of$f <- list(timesk, plusv)
held_by <- methods::setClass("HeldFunction47", methods::representation(f = "function"), where = environment())
s4_timesk <- held_by(f = timesk)
s4_plusv <- held_by(f = plusv)
# functions given the training rows' values, or a table or knots with as many
standardize <- function(x, by) (x - mean(by)) / sd(by)
rank_among <- function(x, by) ecdf(by)(x)
look_up <- function(g, table) unname(table[as.character(g)])
look_in <- function(g, table) table$value[match(g, table$g)]
hinges <- function(x, knots) vapply(x, function(u) sum(pmax(u - knots, 0)), 0)
by_name <- setNames(v, ids)
by_row <- data.frame(g = rev(ids), value = v)
knots <- sort(v)
# one that writes with <<- and into an environment
notes <- new.env()
noted <- function(x) {
  calls <<- calls + 1
  assign("last", x, envir = notes)
  x * k
}
calls <- 0
counted <- function(x) {
  calls <<- calls + 1
  x * 2
}

# the arguments reach the fit as they are written
fit_with <- function(formula, ..., data = df) {
  call <- bquote(stan4bart(.(formula), .(data), chains = 1L, cores = 1L, iter = 12L, warmup = 6L, seed = 47L,
                           verbose = -1L, bart_args = list(n.trees = 5L, keepTrees = TRUE)))
  suppressWarnings(eval(as.call(c(as.list(call), as.list(substitute(list(...)))[-1L])), parent.frame()))
}
mvbart_with <- function(formula, ..., data = df)
  mvbart(formula, data, ..., n.samples = 5L, n.burn = 5L, n.chains = 1L, n.trees = 5L, seed = 47L,
         bart_args = list(keepTrees = TRUE))
lacks <- function(name) paste0("'", name, "' is not a column of the fit's data and has one value for each training row and ",
                               "none for new rows; add a column '", name, "' to the new rows, or use fitted() for the training rows")
holds <- function(name) paste0("'", name, "' is not a column of the fit's data and has one value for each training row and ",
                               "none for new rows; add it to the data as a column and fit again, or use fitted() for the training rows")

# each part of a model, with the term it reads and the types that read the part
parts <- list(bart = list("y ~ x + bart(z + %s)", "indiv.bart", "indiv.fixef"),
              fixed = list("y ~ %s + bart(z)", "indiv.fixef", "indiv.bart"),
              slope = list("y ~ x + bart(z) + (0 + %s | h)", "indiv.ranef", "indiv.bart"),
              offset = list("y ~ x + bart(z) + offset(%s)", "ev", "indiv.bart"),
              mvbart = list("cbind(y, y2) ~ x + %s"))
with_term <- function(part, term) as.formula(sprintf(parts[[part]][[1L]], term), env = globalenv())
fit_part <- function(part, term, test = NULL, data = df) {
  if (part == "mvbart") mvbart_with(with_term(part, term), test = test, data = data)
  else fit_with(with_term(part, term), test = test, data = data)
}

# the formulas read the variables in the global environment, as a user's do
outside <- c("v", "w", "grp", "k", "tab", "rates", "timesk", "plusv", "twice", "calls", "counted", "named_v", "ids", "scores",
             "own", "row_v", "each_timesk", "bend", "kept_in", "frame_of", "s4_timesk", "s4_plusv", "notes",
             "noted", "df", "standardize", "rank_among", "look_up", "look_in", "hinges", "by_name", "by_row", "knots")
for (name in outside) assign(name, get(name), envir = globalenv())

believed <- c("plusv(x)", "own$deeper$positive(x)", "do.call(own$deeper$positive, list(x))", "row_v(x, seq_along(x))",
              "globalenv()$plusv(x)", "kept_in$plusv(x)", "frame_of$f[[2]](x)", "s4_plusv@f(x)")
given <- c("standardize(x, df$x)", "rank_among(x, df$x)", "look_up(g, by_name)", "look_in(g, by_row)", "hinges(x, knots)",
           "(function(x, by) x - mean(by))(x, df$x)")
for (part in names(parts)) {
  fit <- fit_part(part, "v")
  # the same fit with the variable a column
  column <- fit_part(part, "v", data = cbind(df, v = v))
  for (rows in list(seq_len(n), 1:7)) {
    expect_error(predict(fit, new[rows, ]), lacks("v"), fixed = TRUE, info = part)
    test <- new[rows, ]
    expect_error(fit_part(part, "v", test = test), lacks("v"), fixed = TRUE, info = part)
    expect_equal(predict(fit, there[rows, ]), predict(column, there[rows, ]), info = part)
  }
  expect_error(predict(column, new), "'newdata' is missing a variable required by the model: 'v'", fixed = TRUE, info = part)
  with_test <- fit_part(part, "v", test = there)
  if (part == "mvbart") expect_equal(with_test$test, predict(fit, there), check.attributes = FALSE, info = part)
  else expect_equal(extract(with_test, sample = "test"), predict(fit, there), info = part)
  if (part != "mvbart") {
    expect_error(predict(fit, new, type = parts[[part]][[2L]]), lacks("v"), fixed = TRUE, info = part)
    # a type that does not read the part needs nothing of it
    expect_equal(predict(fit, new[1:7, ], type = parts[[part]][[3L]]),
                 predict(fit, there[1:7, ], type = parts[[part]][[3L]]), info = part)
  }

  # values under no name a column could have, whatever else is called v
  for (term in c("with(rates, v)", "globalenv()$v"))
    expect_error(predict(fit_part(part, term), there), holds(term), fixed = TRUE, info = paste(part, term))
  # a function of the user's is run on the new rows and believed, as lm()
  # believes it, whatever it reads and however it is reached
  for (term in believed) {
    fit <- fit_part(part, term)
    column <- fit_part(part, "t", data = transform(df, t = eval(str2lang(term), df)))
    expect_equal(predict(fit, new), predict(column, transform(new, t = eval(str2lang(term), new))), info = paste(part, term))
  }
  # so is what it is given
  for (term in given) {
    fit <- fit_part(part, term)
    column <- fit_part(part, "t", data = transform(df, t = eval(str2lang(term))))
    for (rows in list(new, new[1:7, ]))
      expect_equal(predict(fit, rows), predict(column, transform(rows, t = eval(str2lang(term)))), info = paste(part, term))
  }
  # but not a variable that the formula names beside it
  fit <- fit_part(part, "I(plusv(x) * v)")
  for (rows in list(seq_len(n), 1:7))
    expect_error(predict(fit, new[rows, ]), lacks("v"), fixed = TRUE, info = part)

  # values that the term makes for these very rows, however many the new ones
  own_rows <- "I(x + rep(0:1, each = 20))"
  fit <- fit_part(part, own_rows)
  for (rows in list(seq_len(n), 1:7))
    expect_error(predict(fit, new[rows, ]), holds(own_rows), fixed = TRUE, info = part)

  # a level that one row alone has, whichever row it is, or two such levels
  for (at in list(1L, n, 20L, c(1L, n))) {
    dosed <- function(rows) transform(rows, dose = replace(rep_len(c("high", "low"), nrow(rows)), at, c("none", "some")[seq_along(at)]))
    term <- "relevel(factor(dose), ref = 'none')"
    column <- transform(dosed(df), t = eval(str2lang(term)))
    rows <- transform(dosed(new), t = eval(str2lang(term)))[c(1:7, at), ]
    expect_equal(predict(fit_part(part, if (part == "offset") paste0("as.integer(", term, ")") else term, data = dosed(df)), rows),
                 predict(fit_part(part, if (part == "offset") "as.integer(t)" else "t", data = column), rows),
                 info = paste(part, toString(at)))
  }
  # a table that is looked up by == beside a value for each row, as many of both
  fit <- fit_part(part, "I(v + sapply(id, function(i) scores[ids == i]))")
  column <- fit_part(part, "t", data = transform(df, t = v + scores[id]))
  expect_equal(predict(fit, there[1:7, ]), predict(column, transform(there[1:7, ], t = v + scores[id])), info = part)
  expect_error(predict(fit, new), lacks("v"), fixed = TRUE, info = part)

  # a variable outside the data that is found by a computed name
  for (term in c("ifelse(x > 0, get(named_v), 0)", "I(x + eval(as.name(named_v)))")) {
    fit <- fit_part(part, term)
    expect_error(predict(fit, new), lacks("v"), fixed = TRUE, info = paste(part, term))
    expect_equal(predict(fit, there[1:7, ]), predict(fit_part(part, term, data = cbind(df, v = v)), there[1:7, ]),
                 info = paste(part, term))
  }

  # a column read through get() is read, in whatever order the rows come
  fit <- fit_part(part, "I(x + get(paste0('', 'g')))")
  expect_equal(predict(fit, new[1:7, ]), predict(fit_part(part, "I(x + g)"), new[1:7, ]), info = part)

  # columns of the data with the names of functions that the term calls or
  # passes on, and a function that counts its calls
  named <- cbind(df, c = rnorm(n), twice = rnorm(n), mean = rnorm(n))
  for (term in c("I(x * c(2, 3)[1 + (x > 0)])", "twice(x)", "sapply(x, mean)", "counted(x)")) {
    column <- fit_part(part, "t", data = transform(df, t = eval(str2lang(term), df)))
    expect_equal(predict(fit_part(part, term, data = named), new[1:7, ]),
                 predict(column, transform(new[1:7, ], t = eval(str2lang(term), new[1:7, ]))), info = paste(part, term))
  }

  # code in braces is a term as any other
  fit <- fit_part(part, "sapply(x, function(u) {\n  u * k\n})")
  expect_equal(predict(fit, new[1:7, ]), predict(fit_part(part, "I(x * k)"), new[1:7, ]), info = part)
  fit <- fit_part(part, "I({\n  u <- x\n  u * k\n})")
  expect_equal(predict(fit, new[1:7, ]), predict(fit_part(part, "I(x * k)"), new[1:7, ]), info = part)

  # one value, a table and the user's own function are the fit's, the first
  # whatever has become of it since, unless the new rows have a column of the name
  for (term in c("I(x * k)", "tab[g]", "timesk(x)", "own$timesk(x)", "each_timesk(x)", "bend(x)",
                 "I(sapply(x, function(u) u * k))", "kept_in$timesk(x)", "frame_of$f[[1]](x)", "s4_timesk@f(x)", "noted(x)")) {
    fit <- fit_part(part, term)
    data <- function(rows, k) transform(rows, t = switch(term, "tab[g]" = tab[g], "bend(x)" = bend(x), x * k))
    column <- fit_part(part, "t", data = data(df, 2))
    if (term == "noted(x)") expect_equal(as.vector(notes$last), df$x, info = part)
    expect_equal(predict(fit, new[1:7, ]), predict(column, data(new[1:7, ], 2)), info = paste(part, term))
    if (term == "I(x * k)") {
      assign("k", 9, envir = globalenv())
      expect_equal(predict(fit, new), predict(column, data(new, 2)), info = paste(part, term))
      assign("k", 2, envir = globalenv())
      expect_equal(predict(fit, cbind(new, k = -3)), predict(column, data(new, -3)), info = paste(part, term))
    }
  }
}

# the group itself
fit <- fit_with(y ~ x + bart(z) + (1 | grp))
column <- fit_with(y ~ x + bart(z) + (1 | grp), data = cbind(df, grp = grp))
expect_error(predict(fit, new), lacks("grp"), fixed = TRUE)
expect_error(fit_with(y ~ x + bart(z) + (1 | grp), test = new), lacks("grp"), fixed = TRUE)
expect_equal(predict(fit, there), predict(column, there))
expect_error(predict(fit_with(y ~ x + v + bart(z) + (1 | grp)), new),
             paste("'v', 'grp' are not columns of the fit's data and have one value for each training row and none for",
                   "new rows; add columns 'v', 'grp' to the new rows, or use fitted() for the training rows"), fixed = TRUE)

# the offset argument: its own message where the new rows lack the variable
fit <- fit_with(y ~ x + bart(z), offset = v)
column <- fit_with(y ~ x + bart(z), offset = v, data = cbind(df, v = v))
expect_error(predict(fit, new), "the fit's 'offset' was given as 'v', which has one value for each training row", fixed = TRUE)
expect_equal(predict(fit, there), predict(column, there))
expect_equal(predict(fit, there, offset = 1), predict(column, there) + 1)
expect_equal(extract(fit_with(y ~ x + bart(z), offset = v, test = there), sample = "test"), predict(column, there))
for (offset in lapply(c(believed, given), str2lang)) {
  fit <- eval(bquote(fit_with(y ~ x + bart(z), offset = .(offset))))
  column <- fit_with(y ~ x + bart(z), offset = t, data = transform(df, t = eval(offset, df)))
  expect_equal(predict(fit, new), predict(column, transform(new, t = eval(offset, new))), info = deparse1(offset))
}
fit <- fit_with(y ~ x + bart(z), offset = ifelse(x > 0, get(named_v), 0))
expect_error(predict(fit, new), "one value for each training row", fixed = TRUE)
expect_equal(predict(fit, there), predict(fit_with(y ~ x + bart(z), offset = ifelse(x > 0, v, 0)), there))
expect_equal(predict(fit_with(y ~ x + bart(z), offset = bend(x)), new),
             predict(fit_with(y ~ x + bart(z), offset = t, data = cbind(df, t = bend(df$x))), cbind(new, t = bend(new$x))))
fit <- fit_with(y ~ x + bart(z), offset = x + rep(0:1, each = 20))
for (rows in list(seq_len(n), 1:7))
  expect_error(predict(fit, new[rows, ]), "one value for each training row", fixed = TRUE)
fit <- fit_with(y ~ x + bart(z), offset = with(list(k = 5), x * k))
expect_equal(predict(fit, new), predict(fit, new, type = "indiv.bart") + predict(fit, new, type = "indiv.fixef") + 5 * new$x)

# weights: rows that lack the variable draw at weight 1 and the warning names
# it, whether or not the weights read a column of the data as well
seeded <- function(draws) {
  set.seed(1)
  draws
}
has_w <- cbind(new, w = 0.5 + seq_len(n))
lacks_w <- "assume weight 1; add the column 'w' to '%s'"
fits <- list(alone = quote(fit_with(y ~ x + bart(z), weights = w)),
             `with a column` = quote(fit_with(y ~ x + bart(z), weights = w * exp(x))))
for (name in names(fits)) {
  own <- has_w$w * if (name == "alone") 1 else exp(new$x)
  fit <- eval(fits[[name]])
  expect_warning(predict(fit, new, type = "ppd"), sprintf(lacks_w, "newdata"), fixed = TRUE, info = name)
  for (rows in list(seq_len(n), 1:7))
    expect_equal(seeded(predict(fit, has_w[rows, ], type = "ppd")),
                 seeded(predict(fit, new[rows, ], type = "ppd", weights = own[rows])), info = name)
  call <- fits[[name]]
  call$test <- quote(new)
  expect_warning(extract(eval(call), "ppd", sample = "test"), sprintf(lacks_w, "test"), fixed = TRUE, info = name)
  call$test <- quote(has_w)
  expect_equal(eval(call)$test$frame[["(weights)"]], own, info = name)
}

# the training rows need nothing, nor do a treatment fit's counterfactual rows,
# and the fit leaves the random number stream as it finds it
set.seed(12)
seed <- .Random.seed
fit <- fit_with(y ~ x + tr + v + bart(z + rates$v) + offset(v), treatment = tr, data = cbind(df, tr = rep_len(0:1, n)))
expect_identical(.Random.seed, seed)
expect_equal(dim(extract(fit, sample = "test")), c(n, 6L))
expect_equal(length(fitted(fit)), n)

# a value for each training row that no training row reads, as where it fills a
# gap that they do not have: rows that read it have a column of the name or
# stop, and the others need nothing
fills <- "ifelse(is.na(id), v, x)"
gaps <- transform(new, id = replace(id, 1:3, NA))
unread <- "'v' has one value for each training row and none for new rows; add a column 'v' to the new rows"
read_as <- paste0("cannot be evaluated on the rows of '%s': ", unread, ", or give %s")
for (part in names(parts)) {
  fit <- fit_part(part, fills)
  column <- fit_part(part, fills, data = cbind(df, v = v))
  type <- if (part == "mvbart") "ev" else parts[[part]][[2L]]
  for (rows in list(seq_len(n), 1:7)) {
    expect_error(predict(fit, gaps[rows, ], type = type), unread, fixed = TRUE, info = part)
    test <- gaps[rows, ]
    expect_error(fit_part(part, fills, test = test), unread, fixed = TRUE, info = part)
    given <- cbind(gaps, v = there$v)[rows, ]
    expect_equal(predict(fit, given, type = type), predict(column, given, type = type), info = part)
    expect_equal(predict(fit, new[rows, ]), predict(column, there[rows, ]), info = part)
  }
  if (part != "mvbart")
    expect_equal(predict(fit, gaps[4:7, ], type = parts[[part]][[3L]]), predict(fit, new[4:7, ], type = parts[[part]][[3L]]), info = part)
}
fit <- fit_with(y ~ x + bart(z), offset = ifelse(is.na(id), v, x))
expect_error(predict(fit, gaps), sprintf(read_as, "newdata", "predict an 'offset' to use in its place"), fixed = TRUE)
expect_error(fit_with(y ~ x + bart(z), offset = ifelse(is.na(id), v, x), test = gaps),
             sprintf(read_as, "test", "'offset_test' for them"), fixed = TRUE)
expect_equal(predict(fit, cbind(gaps, v = there$v)), predict(fit, new) + ifelse(is.na(gaps$id), there$v - new$x, 0))
expect_equal(dim(predict(fit, gaps, offset = 1)), c(n, 6L))
fit <- fit_with(y ~ x + bart(z), weights = ifelse(is.na(id), w, exp(x)))
gap_w <- "'w' has one value for each training row and none for new rows; add a column 'w' to the new rows"
expect_error(predict(fit, gaps, type = "ppd"), gap_w, fixed = TRUE)
expect_error(fit_with(y ~ x + bart(z), weights = ifelse(is.na(id), w, exp(x)), test = gaps), gap_w, fixed = TRUE)
expect_equal(seeded(predict(fit, cbind(gaps, w = 3), type = "ppd")),
             seeded(predict(fit, gaps, type = "ppd", weights = ifelse(is.na(gaps$id), 3, exp(gaps$x)))))

# values read from the workspace taken whole have no name a column could have
for (part in names(parts)) for (term in c("I(ifelse(x > 0, globalenv()$v, 0))", "I(ifelse(x > 0, .GlobalEnv$v, 0))")) {
  fit <- fit_part(part, term)
  for (rows in list(seq_len(n), 1:7))
    expect_error(predict(fit, there[rows, ]), holds(term), fixed = TRUE, info = paste(part, term))
}
expect_error(predict(fit_with(y ~ x + bart(z), offset = ifelse(x > 0, globalenv()$v, 0)), there),
             "one value for each training row", fixed = TRUE)

# an array of three dimensions and a vector stored sparse are asked for by name
layers <- array(rnorm(2 * n), c(n, 2L, 1L))
stored <- Matrix::Matrix(rep_len(c(0, 0, 3), n), sparse = TRUE)
kept <- c("layers", "stored")
for (name in kept) assign(name, get(name), envir = globalenv())
asked <- c(layers = "layers[, 1, 1]", stored = "as.vector(stored)")
for (name in names(asked)) {
  for (part in names(parts))
    expect_error(predict(fit_part(part, asked[[name]]), new), lacks(name), fixed = TRUE, info = paste(part, name))
  offset <- str2lang(asked[[name]])
  fit <- eval(bquote(fit_with(y ~ x + bart(z), offset = .(offset))))
  expect_error(predict(fit, new), "one value for each training row", fixed = TRUE, info = name)
}
rm(list = kept, envir = globalenv())

rm(list = outside, envir = globalenv())
