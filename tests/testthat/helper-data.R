load_sim <- function(name) {
  path <- system.file("extdata", paste0(name, ".csv"), package = "xtgls2")
  if (!nzchar(path)) stop("data file not found: ", name)
  read.csv(path)
}
