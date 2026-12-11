# A compiled callback for stan4bart(): the external pointer
# stan4bart_makeCallbackPointer (inst/include/stan4bart/callback.h) built, which
# is checked here so that a pointer stan4bart cannot call is refused where it is
# given, and the length of each result.
compiled_callback <- function(pointer, length = 1L)
{
  if (!is.numeric(length) || base::length(length) != 1L || is.na(length) || length < 1 ||
      length > .Machine$integer.max || length != round(length))
    stop("'length' must be a positive whole number")
  .Call(C_stan4bart_checkCallback, pointer)
  structure(list(pointer = pointer, length = as.integer(length)),
            class = "stan4bartCompiledCallback")
}
