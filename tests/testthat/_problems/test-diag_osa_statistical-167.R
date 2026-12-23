# Extracted from test-diag_osa_statistical.R:167

# prequel ----------------------------------------------------------------------
library(SPoRC)
library(testthat)

# test -------------------------------------------------------------------------
skip_on_cran()
data("sgl_rg_bsai_pop_data", package = "SPoRC", envir = environment())
input <- seed_bsai_pop_mle(build_bsai_pop_input(sgl_rg_bsai_pop_data), sgl_rg_bsai_pop_data)
both_yrs <- which(input$data$UseSrvIdx[1, , 1, 1] == 1 & input$data$UseSrvIdx[1, , 1, 2] == 1)
input$data$UseSrvIdx[] <- 0
input$data$UseSrvIdx[1, both_yrs, 1, 1:2] <- 1
years <- input$data$years[both_yrs]
fit <- function(data) suppressWarnings(fit_model(data, input$par, input$map, do_optim = FALSE, silent = TRUE))
model <- fit(input$data)
expect_no_warning(both <- get_osa(model = model, data = model$data, index_source = "SrvIdx")$res)
expect_equal(both$fleet, rep(c("1", "2"), each = length(both_yrs)))
for(f in 1:2) {
    data <- input$data
    data$SrvIdx_LikeType[f] <- 1
    model <- fit(data)
    expect_warning(res <- get_osa(model = model, data = model$data, index_source = "SrvIdx")$res,
                   paste("Leaving out fleet\\(s\\)", f))
    other <- both[both$fleet == as.character(3 - f), ]
    expect_equal(res$fleet, other$fleet)
    expect_equal(res$year, years)
    expect_equal(res$resid, other$resid, tolerance = 1e-6)
  }
