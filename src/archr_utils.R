set_archr_threads <- function(threads) {
  threads <- as.integer(threads)
  if (is.na(threads) || threads < 1) {
    threads <- 1L
  }
  if (threads > 1) {
    RNGkind("L'Ecuyer-CMRG")
  }
  options(ArchR.threads = threads)
  message("Setting default number of Parallel threads to ", threads, ".")
}
