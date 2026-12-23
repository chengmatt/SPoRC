# extend_years and do_runs_test checked against the packages they used to call, i.e. abind directly, and
# randtests through do_runs_test outputs saved from its version (runs_test_reference.rds).

library(testthat)
library(SPoRC)

test_that("extend_years joins years the way abind did", {
  skip_if_not_installed("abind")

  dim_sets <- list(5, c(3, 6), c(2, 5, 3), c(2, 3, 4, 2), c(1, 2, 7, 1, 3, 2))
  set.seed(1)
  for(dims in dim_sets) {
    for(yr_dim in seq_along(dims)) {
      for(n_years in c(1, 3)) {

        arr <- array(rnorm(prod(dims)), dim = dims)
        fill_dims <- dims
        fill_dims[yr_dim] <- n_years # fill years only

        # zeros and a constant are the fills whose added years are known up front
        for(fill in list("zeros", 2.5)) {
          fill_value <- if(identical(fill, "zeros")) 0 else fill
          expected <- abind::abind(arr, array(fill_value, dim = fill_dims), along = yr_dim)
          expect_identical(unname(SPoRC:::extend_years(arr, n_years, yr_dim, fill)), unname(expected))
        } # end fill loop

        # names on the dims themselves, as some report arrays have, are kept
        named_dim_arr <- arr
        dim(named_dim_arr) <- setNames(dims, paste0("d", seq_along(dims)))
        extended <- SPoRC:::extend_years(named_dim_arr, n_years, yr_dim, "zeros")
        expect_identical(names(dim(extended)), paste0("d", seq_along(dims)))
        expect_equal(unname(dim(extended)), replace(dims, yr_dim, dims[yr_dim] + n_years))

        # labeled arrays keep their labels, with blank labels on the added years
        dimnames(arr) <- setNames(lapply(dims, function(n) paste0("l", seq_len(n))), paste0("D", seq_along(dims)))
        extended <- SPoRC:::extend_years(arr, n_years, yr_dim, "zeros")
        expected <- abind::abind(arr, array(0, dim = fill_dims), along = yr_dim)
        expect_identical(unname(dimnames(extended)), unname(dimnames(expected)))
        expect_identical(names(dimnames(extended)), paste0("D", seq_along(dims)))

      } # end n_years loop
    } # end yr_dim loop
  } # end dims loop
})

test_that("do_runs_test gives the outputs of the randtests version", {
  runs_ref <- readRDS(test_path("runs_test_reference.rds"))
  for(i in seq_along(runs_ref$inputs)) {
    out <- do.call(SPoRC::do_runs_test, c(list(x = runs_ref$inputs[[i]]), runs_ref$args[[i]]))
    expect_identical(out, runs_ref$outputs[[i]], label = paste("reference series", i))
  } # end i loop
})

test_that("the nLL table is drawn with gridExtra and cowplot, and left NULL without them", {
  data("dusky_rtmb_model", package = "SPoRC")
  nLL_data <- list(dusky_rtmb_model$data)
  nLL_rep <- list(dusky_rtmb_model$rep)

  # both packages installed, so a drawn table
  if(requireNamespace("gridExtra", quietly = TRUE) && requireNamespace("cowplot", quietly = TRUE)) {
    out <- SPoRC::get_nLL_plot(data = nLL_data, rep = nLL_rep, model_names = "dusky")
    expect_length(out, 2)
    expect_s3_class(out[[2]], "ggplot")
  }

  # neither installed, so same bar chart, no table
  nLL_plot_no_tables <- SPoRC::get_nLL_plot
  environment(nLL_plot_no_tables) <- list2env(list(requireNamespace = function(package, ...) !package %in% c("gridExtra", "cowplot")),
                                              parent = asNamespace("SPoRC"))
  expect_message(out_no_tables <- nLL_plot_no_tables(data = nLL_data, rep = nLL_rep, model_names = "dusky"),
                 "Install gridExtra and cowplot")
  expect_length(out_no_tables, 2)
  expect_null(out_no_tables[[2]])
  expect_s3_class(out_no_tables[[1]], "ggplot")
})
