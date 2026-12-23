# Extracted from test-refpts_mean_rec_msy_guard.R:135

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "SPoRC", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
library(SPoRC)
library(testthat)
data("sgl_rg_sable_rep")
data("sgl_rg_sable_data")
data("mlt_rg_sable_rep")
data("mlt_rg_sable_data")

# test -------------------------------------------------------------------------
for(solver in c("single_region_Fmsy", "global_Fmsy", "local_Fmsy_sglpop", "local_Fmsy_multipop")) {
    expect_error(
      do.call(get(solver, envir = asNamespace("SPoRC")),
              list(pars = list(log_Fmsy = log(0.1)), data = list(rec_model = 0))),
      "no stock-recruit curve",
      info = solver
    )
  }
