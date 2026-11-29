# get_key_quants with no t_spawn in reference_points_opt reads the data list's spawn timing, as Get_Reference_Points
# and the projection do. Checked exactly against passing the same value, and against spawning at the start of the year.

library(SPoRC)
library(testthat)
data("dusky_rtmb_model")

test_that("reference points and catch advice read the data list's spawn timing when none is given", {

  data_spawn <- dusky_rtmb_model$data
  data_spawn$t_spawn <- 0.4 # spawning part way through the year
  rep <- dusky_rtmb_model$rep

  refpt_opt <- list(SPR_x = 0.4, sex_ratio_f = array(0.5, dim = c(1, 1)), calc_rec_st_yr = 1, rec_age = 1, type = "single_region", what = "SPR")
  proj_opt <- list(n_proj_yrs = 3, n_avg_yrs = 1, HCR_function = hcr_threshold, recruitment_opt = "mean_rec", fmort_opt = "HCR")
  key_quants <- function(opt) get_key_quants(data = list(data_spawn), rep = list(rep), reference_points_opt = opt,
                                             proj_model_opt = proj_opt, model_names = "dusky")

  kq_default <- key_quants(refpt_opt)[[1]] # the table, not the figure
  kq_given <- key_quants(c(refpt_opt, list(t_spawn = 0.4)))[[1]]
  kq_start <- key_quants(c(refpt_opt, list(t_spawn = 0)))[[1]]

  expect_identical(kq_default, kq_given)
  expect_false(isTRUE(all.equal(kq_default$B_Ref_Pt, kq_start$B_Ref_Pt))) # the spawn timing reached the reference points

})
