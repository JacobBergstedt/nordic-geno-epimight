# Run both existing Nordic checks through the same native environment as the pilot.
args <- commandArgs(trailingOnly = TRUE)
data.table::setDTthreads(1L)
if (args[1] == "unit") {
  testthat::test_local("kit/nordicepimight", stop_on_failure = TRUE)
} else {
  stopifnot(args[1] == "selftest")
  nordicepimight::main("selftest", file.path(args[2], "selftest"))
}
