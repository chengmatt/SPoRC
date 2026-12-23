# Total biomass is numbers at age times weight at age, and with every fish mature spawning biomass is the
# females' share of it (1e-10), which is half with one sex or two sexes alike. An unfished stock sits at its unfished
# spawning biomass in every year.

# Setup ----------------------------------------------------------------------

mature_n_regions <- 2
mature_n_yrs <- 11
mature_n_ages <- 7

# sweep model with a maturity at age for every year, males that die faster and weigh less unless the sexes are alike
mature_model <- function(n_sexes = 2, sexes_alike = FALSE, maturity_at_age = rep(1, mature_n_ages), t_spawn = 0, F_multiplier = 1) {

  il <- suppressWarnings(suppressMessages(sweep_input(
    dims = list(n_regions = mature_n_regions, n_sexes = n_sexes, n_fish_fleets = 2, n_yrs = mature_n_yrs, n_ages = mature_n_ages)
  )))

  if(n_sexes == 2 && !sexes_alike) {
    il$data$Fixed_natmort[,,,,,2] <- 0.28 # females stay at 0.2
    il$data$WAA[,,,,,2] <- il$data$WAA[,,,,,2] * 0.8
  }

  for(a in 1:mature_n_ages) il$data$MatAA[,,,,a,] <- maturity_at_age[a]
  il$data$t_spawn <- t_spawn # share of the year gone by at spawning

  # recruitment that differs by region and year, the same draws whatever the options
  set.seed(83)
  il$par$ln_RecDevs[1,,] <- stats::rnorm(n = mature_n_regions * mature_n_yrs, mean = 0, sd = 0.3)

  # fleets fished at different rates
  il$par$ln_F_mean[,,1] <- log(0.09 * F_multiplier)
  il$par$ln_F_mean[,,2] <- log(0.22 * F_multiplier)

  rep <- suppressWarnings(suppressMessages(fit_model(il$data, il$par, il$map, do_optim = FALSE, silent = TRUE)))$rep
  list(il = il, rep = rep)
}

# biomass of one sex in a region and year, i.e. numbers alive at spawning times weight at age, and times maturity if asked
mature_biomass_by_hand <- function(model, numbers, r, y, s, t_spawn = 0, total_mortality = TRUE, with_maturity = FALSE) {
  biomass <- 0
  for(a in 1:mature_n_ages) {
    mortality <- model$il$data$Fixed_natmort[1,r,y,1,a,s]
    if(total_mortality) mortality <- model$rep$ZAA[1,r,y,1,a,s]
    at_age <- numbers[1,r,y,1,a,s] * exp(-t_spawn * mortality) * model$il$data$WAA[1,r,y,1,a,s]
    if(with_maturity) at_age <- at_age * model$il$data$MatAA[1,r,y,1,a,s]
    biomass <- biomass + at_age
  } # end a loop
  biomass
}

# every fish mature, two sexes that differ, spawning at the start of the year
mature_all <- mature_model()

# Tests ----------------------------------------------------------------------

test_that("total biomass is numbers at age times weight at age, summed over ages and sexes", {

  model <- mature_all
  expect_equal(dim(model$rep$Total_Biom), c(1, mature_n_regions, mature_n_yrs))
  expect_equal(dim(model$rep$NAA), c(1, mature_n_regions, mature_n_yrs + 1, 1, mature_n_ages, 2))

  for(r in 1:mature_n_regions) {
    for(y in 1:mature_n_yrs) {
      total_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 1) +
        mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 2)
      expect_equal(model$rep$Total_Biom[1,r,y], total_biomass, tolerance = 1e-10, label = sprintf("total biomass, region %d year %d", r, y))
    } # end y loop
  } # end r loop

})

test_that("with every fish mature, spawning biomass is the biomass of the females", {

  model <- mature_all
  expect_equal(range(model$il$data$MatAA), c(1, 1))

  female_share <- array(data = 0, dim = c(mature_n_regions, mature_n_yrs))
  for(r in 1:mature_n_regions) {
    for(y in 1:mature_n_yrs) {

      female_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 1)
      expect_equal(model$rep$SSB[1,r,y], female_biomass, tolerance = 1e-10, label = sprintf("spawning biomass, region %d year %d", r, y))

      # the unfished series is the unfished females
      unfished_female_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA0, r = r, y = y, s = 1)
      expect_equal(model$rep$Dynamic_SSB0[1,r,y], unfished_female_biomass, tolerance = 1e-10, label = sprintf("unfished spawning biomass, region %d year %d", r, y))

      female_share[r,y] <- female_biomass / model$rep$Total_Biom[1,r,y]

    } # end y loop
  } # end r loop

  # so spawning biomass over total biomass is the females' share, above half here, and not the same every year
  expect_equal(model$rep$SSB[1,,] / model$rep$Total_Biom[1,,], female_share, tolerance = 1e-10)
  expect_true(all(female_share > 0.55 & female_share < 1))
  expect_gt(max(female_share) - min(female_share), 0.01)

})

test_that("with one sex, or two sexes alike, half of total biomass is spawning biomass", {

  one_sex <- mature_model(n_sexes = 1)
  alike <- mature_model(sexes_alike = TRUE)

  expect_equal(one_sex$rep$SSB, one_sex$rep$Total_Biom * 0.5, tolerance = 1e-12)
  expect_equal(one_sex$rep$Dynamic_SSB0[1,,1], one_sex$rep$SSB[1,,1], tolerance = 1e-8) # the first year is fished at an initial F of 1e-11
  expect_equal(alike$rep$SSB, alike$rep$Total_Biom * 0.5, tolerance = 1e-12)

  # and the two are the same stock
  expect_equal(alike$rep$Total_Biom, one_sex$rep$Total_Biom, tolerance = 1e-10)
  expect_equal(alike$rep$SSB, one_sex$rep$SSB, tolerance = 1e-10)

})

test_that("maturity below one at the young ages lowers spawning biomass and leaves total biomass alone", {

  maturity_at_age <- c(0, 0.2, 0.5, 0.8, 1, 1, 1)
  model <- mature_model(maturity_at_age = maturity_at_age)

  # recruitment is at its mean, so the numbers do not depend on maturity
  expect_equal(model$rep$NAA, mature_all$rep$NAA, tolerance = 1e-12)
  expect_equal(model$rep$Total_Biom, mature_all$rep$Total_Biom, tolerance = 1e-12)

  for(r in 1:mature_n_regions) {
    for(y in 1:mature_n_yrs) {
      mature_female_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 1, with_maturity = TRUE)
      expect_equal(model$rep$SSB[1,r,y], mature_female_biomass, tolerance = 1e-10, label = sprintf("spawning biomass with young fish immature, region %d year %d", r, y))
    } # end y loop
  } # end r loop

  expect_true(all(model$rep$SSB < 0.95 * mature_all$rep$SSB))

})

test_that("with spawning part way through the year both biomasses are counted at spawning", {

  t_spawn <- 0.4
  model <- mature_model(t_spawn = t_spawn)

  # numbers at the start of the year do not depend on when spawning is
  expect_equal(model$rep$NAA, mature_all$rep$NAA, tolerance = 1e-12)

  for(r in 1:mature_n_regions) {
    for(y in 1:mature_n_yrs) {

      female_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 1, t_spawn = t_spawn)
      male_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA, r = r, y = y, s = 2, t_spawn = t_spawn)
      expect_equal(model$rep$SSB[1,r,y], female_biomass, tolerance = 1e-10, label = sprintf("spawning biomass at spawning, region %d year %d", r, y))
      expect_equal(model$rep$Total_Biom[1,r,y], female_biomass + male_biomass, tolerance = 1e-10, label = sprintf("total biomass at spawning, region %d year %d", r, y))

      # the unfished females have had natural mortality alone
      unfished_female_biomass <- mature_biomass_by_hand(model = model, numbers = model$rep$NAA0, r = r, y = y, s = 1, t_spawn = t_spawn, total_mortality = FALSE)
      expect_equal(model$rep$Dynamic_SSB0[1,r,y], unfished_female_biomass, tolerance = 1e-10,
                   label = sprintf("unfished spawning biomass at spawning, region %d year %d", r, y))

    } # end y loop
  } # end r loop

  expect_true(all(model$rep$SSB < 0.95 * mature_all$rep$SSB))

})

test_that("an unfished stock is at its unfished spawning biomass every year, and a fished one falls below it", {

  # fishing mortality of 1e-12 of the usual, since a rate of zero has no log
  unfished <- mature_model(F_multiplier = 1e-12)
  expect_lt(max(unfished$rep$Fmort), 1e-10)
  expect_equal(unfished$rep$SSB, unfished$rep$Dynamic_SSB0, tolerance = 1e-10)
  expect_equal(unfished$rep$Aggregated_SSB, unfished$rep$Dynamic_Aggregated_SSB0, tolerance = 1e-10)

  # fishing does not reach the unfished series
  fished <- mature_all
  expect_equal(fished$rep$Dynamic_SSB0, unfished$rep$Dynamic_SSB0, tolerance = 1e-10)

  # fished, the stock starts at the unfished biomass (initial F of 1e-11, so to 1e-8) and is lower in each year after
  depletion <- fished$rep$SSB[1,,] / fished$rep$Dynamic_SSB0[1,,]
  expect_equal(as.numeric(fished$rep$init_F), rep(1e-11, mature_n_regions * 2), tolerance = 1e-6)
  expect_equal(depletion[,1], rep(1, mature_n_regions), tolerance = 1e-8)
  for(y in 2:mature_n_yrs) expect_true(all(depletion[,y] < 0.9), label = sprintf("fished stock below unfished in year %d", y))
  expect_true(all(depletion[,mature_n_yrs] < 0.5))

})
