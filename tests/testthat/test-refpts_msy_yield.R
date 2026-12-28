# MSY is the landed catch of both sexes at each fleet's own weights. Fmsy, Bmsy and MSY against a loop over ages
# written out here (1e-6), with sexes that differ in mortality, selectivity and weight and a third fleet that only
# discards, and the same reference points solved inside the model.

library(SPoRC)
library(testthat)

n_yrs <- 5
n_ages <- 8
h <- 0.7 # steepness
t_spawn <- 0.3 # spawning 30 pct of the way into the year
M <- c(0.2, 0.3) # females, males
is_discard_fleet <- c(0, 0, 1)

# weights of females and males, at spawning and in each fleet
spawn_weight <- cbind(5 / (1 + exp(-(1:n_ages - 3))), 3 / (1 + exp(-(1:n_ages - 3))))
fleet_weight <- array(0, dim = c(n_ages, 2, 3))
fleet_weight[,,1] <- spawn_weight * (1:n_ages / n_ages) # young fish light for their age
fleet_weight[,,2] <- spawn_weight * 1.2
fleet_weight[,,3] <- 100 # not landed, so never read

yield_input <- function() {

  natmort <- array(0, dim = c(1, 1, n_yrs, n_ages, 2))
  for(s in 1:2) natmort[,,,,s] <- M[s]
  input_list <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = 1, n_sexes = 2, n_fish_fleets = 3, n_seas = 1, n_yrs = n_yrs, n_ages = n_ages),
    rec = list(rec_model = "bh_rec", h_spec = "fix", t_spawn = t_spawn),
    biol = list(Fixed_natmort = natmort)
  )))
  input_list$par$steepness_h[] <- stats::qlogis((h - 0.2) / 0.8)
  for(y in 1:n_yrs) {
    input_list$data$WAA[1,1,y,1,,] <- spawn_weight
    input_list$data$WAA_fish[1,1,y,1,,,] <- fleet_weight
  } # end y loop

  # half selected at an age of its own for each sex and fleet
  half_selected <- rbind(c(3, 5, 2), c(4, 6, 2.5))
  for(f in 1:3) {
    for(s in 1:2) input_list$par$fish_fixed_sel_pars[1,1,1,s,f] <- log(half_selected[s,f])
  } # end f loop
  return(input_list)

}

test_that("MSY is the landed catch of both sexes at each fleet's weights", {

  input_list <- yield_input()
  fit <- suppressWarnings(suppressMessages(evaluate_input(suppressMessages(Setup_Mod_Projection(
    input_list,
    n_proj_yrs = 301,
    rec_opt = "mean",
    f_opt = "refpt",
    refpt_type = "single_region",
    refpt_what = "MSY",
    is_discard_fleet = is_discard_fleet
  )))))
  refpts <- Get_Reference_Points(data = fit$data, rep = fit$rep, type = "single_region", what = "MSY", is_discard_fleet = is_discard_fleet)
  rep <- fit$rep

  F_share <- rep$Fmort[1,n_yrs,1,] / sum(rep$Fmort[1,n_yrs,1,])
  selectivity <- rep$fish_sel[1,1,n_yrs,1,,,] # [age, sex, fleet]
  expect_gt(max(abs(selectivity[,1,1] - selectivity[,2,1])), 0.1) # the sexes are not selected alike

  # one recruit, half of them female, followed through the ages at a given F
  one_recruit <- function(Fmort) {
    SSB <- landed <- females_at_spawning_weight <- 0
    for(s in 1:2) {
      N <- 0.5
      for(a in 1:n_ages) {
        F_fleet <- Fmort * F_share * selectivity[a,s,]
        Z <- M[s] + sum(F_fleet)
        if(a == n_ages) N <- N / (1 - exp(-Z)) # the last age has everything older
        if(s == 1) SSB <- SSB + N * exp(-t_spawn * Z) * spawn_weight[a,1] * fit$data$MatAA[1,1,n_yrs,1,a,1]
        caught <- N * F_fleet / Z * (1 - exp(-Z))
        landed <- landed + sum(caught[1:2] * fleet_weight[a,s,1:2])
        if(s == 1) females_at_spawning_weight <- females_at_spawning_weight + sum(caught[1:2]) * spawn_weight[a,1]
        N <- N * exp(-Z)
      } # end a loop
    } # end s loop
    return(list(SSB = SSB, landed = landed, females_at_spawning_weight = females_at_spawning_weight))
  }

  # equilibrium recruitment along the curve
  recruits <- function(Fmort) {
    SSB0 <- one_recruit(0)$SSB
    SSB <- one_recruit(Fmort)$SSB
    rep$R0[1] * (4 * h * SSB - (1 - h) * SSB0) / ((5 * h - 1) * SSB)
  }
  highest <- function(what) stats::optimize(function(Fmort) one_recruit(Fmort)[[what]] * recruits(Fmort), interval = c(0.01, 1), maximum = TRUE, tol = 1e-10)

  by_hand <- highest("landed")
  expect_equal(as.numeric(refpts$f_ref_pt), by_hand$maximum, tolerance = 1e-6)
  expect_equal(as.numeric(refpts$obj$rep$Yield), by_hand$objective, tolerance = 1e-8)
  expect_equal(as.numeric(refpts$b_ref_pt), one_recruit(by_hand$maximum)$SSB * recruits(by_hand$maximum), tolerance = 1e-6)

  # solved inside the model, where the projection settles with MSY as its landed catch
  expect_equal(as.numeric(rep$proj_f_ref_pt[1]), by_hand$maximum, tolerance = 1e-6)
  expect_equal(sum(rep$proj_Catch[1,1,301,1,1:2]), by_hand$objective, tolerance = 1e-6)

  # females at spawning weights would be fished at another rate
  expect_gt(abs(highest("females_at_spawning_weight")$maximum / by_hand$maximum - 1), 0.02)

})

test_that("MSY stops where a weight it reads is missing", {

  fit <- suppressWarnings(suppressMessages(evaluate_input(yield_input())))
  msy <- function(data) as.numeric(Get_Reference_Points(data = data, rep = fit$rep, type = "single_region", what = "MSY", is_discard_fleet = is_discard_fleet)$f_ref_pt)

  # an earlier year is not read
  data <- fit$data
  data$WAA_fish[,,n_yrs - 1,,,,] <- NA
  expect_equal(msy(data), msy(fit$data))
  data$WAA_fish[,,n_yrs,,,2,1] <- NA
  expect_error(msy(data), "WAA_fish has missing values")

  # a data list from before fishery weights were kept has one weight for every fleet
  data <- fit$data
  data$WAA_fish <- array(data$WAA, dim = dim(data$WAA_fish))
  one_weight <- msy(data)
  data$WAA_fish <- NULL
  expect_equal(msy(data), one_weight)

})
