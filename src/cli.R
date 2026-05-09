parse_cli <- function(defaults = list(), required = character(), integer = character(),
                      numeric = character(), multi = character()) {
  tokens <- commandArgs(trailingOnly = TRUE)
  args <- defaults
  i <- 1
  while (i <= length(tokens)) {
    token <- tokens[[i]]
    if (!grepl("^--", token)) {
      stop("Unexpected positional argument: ", token)
    }
    key <- sub("^--", "", token)
    i <- i + 1

    values <- character()
    while (i <= length(tokens) && !grepl("^--", tokens[[i]])) {
      values <- c(values, tokens[[i]])
      i <- i + 1
      if (!key %in% multi) {
        break
      }
    }

    if (length(values) == 0) {
      values <- TRUE
    }
    args[[key]] <- values
  }

  missing <- required[!vapply(required, function(key) !is.null(args[[key]]), logical(1))]
  if (length(missing) > 0) {
    stop("Missing required arguments: --", paste(missing, collapse = ", --"))
  }

  for (key in integer) {
    if (!is.null(args[[key]])) {
      args[[key]] <- as.integer(args[[key]])
    }
  }
  for (key in numeric) {
    if (!is.null(args[[key]])) {
      args[[key]] <- as.numeric(args[[key]])
    }
  }

  args
}
