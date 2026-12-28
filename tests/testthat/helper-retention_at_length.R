# Two regions, sexes and fleets over three seasons, where the fleets select and retain by length and growth gives
# the keys and weights. Shared by the tests of retention at length and of the years past the fit.

ret_len <- list(n_regions = 2, n_yrs = 4, n_seas = 3, n_ages = 5, n_lens = 7, n_sexes = 2, n_fleets = 2)
ret_len$len_lower <- seq(from = 10, by = 10, length.out = ret_len$n_lens)

# a curve at length for every region, year, sex and fleet, so reading the wrong one gives a different answer
ret_len_curves <- function(halfway, n_yrs = ret_len$n_yrs) {
  d <- ret_len
  d$n_yrs <- n_yrs
  curves <- array(data = 0, dim = c(1, d$n_regions, d$n_yrs, d$n_seas, d$n_lens, d$n_sexes, d$n_fleets))
  for(r in 1:d$n_regions) {
    for(y in 1:d$n_yrs) {
      for(s in 1:d$n_sexes) {
        for(f in 1:d$n_fleets) {
          for(seas in 1:d$n_seas) {
            curves[1,r,y,seas,,s,f] <- stats::plogis(1.5 * (seq_len(d$n_lens) - halfway - 0.4 * r - 0.1 * y - 0.3 * s + 0.6 * f))
          } # end seas loop
        } # end f loop
      } # end s loop
    } # end y loop
  } # end r loop
  return(curves)
}

# two regions, sexes and fleets over three seasons, with growth, keys and weights from the growth module. the lists
# override the arguments of their setup function
ret_len_input <- function(fishsel = list(), srvsel = list(), catch = list(), biol = list(), rec = list(), comps_sel = "length", waa_selected = 1, n_yrs = ret_len$n_yrs, n_proj_yrs_devs = 0) {

  d <- ret_len
  d$n_yrs <- n_yrs
  per_fleet <- c(d$n_regions, d$n_yrs, d$n_seas, d$n_fleets)
  per_survey <- c(d$n_regions, d$n_yrs, d$n_seas, 1)
  fleets <- seq_len(d$n_fleets)

  input_list <- Setup_Mod_Dim(
    years = 1:d$n_yrs,
    ages = 1:d$n_ages,
    lens = d$len_lower + 5,
    n_regions = d$n_regions,
    n_sexes = d$n_sexes,
    n_seas = d$n_seas,
    n_fish_fleets = d$n_fleets,
    n_srv_fleets = 1,
    n_pop = 1,
    natal_region = 1,
    n_proj_yrs_devs = n_proj_yrs_devs,
    verbose = FALSE
  )
  input_list <- do.call(Setup_Mod_Rec, utils::modifyList(list(
    input_list = input_list,
    rec_model = "mean_rec",
    sigmaR_spec = "fix",
    do_rec_bias_ramp = 0,
    init_age_strc = 1,
    ln_global_R0 = log(100)
  ), rec))

  # a wide spread of lengths at age, since that is what sets the fish taken apart from the average fish
  ln_growth_pars <- array(data = 0, dim = c(1, d$n_regions, d$n_sexes, 5))
  for(r in 1:d$n_regions) {
    for(s in 1:d$n_sexes) {
      ln_growth_pars[1,r,s,] <- log(c(20, 55 + 5 * r - 4 * s, 0.3, 0.3, 0.25))
    } # end s loop
  } # end r loop
  input_list <- do.call(Setup_Mod_Biologicals, utils::modifyList(list(
    input_list = input_list,
    WAA = NULL,
    MatAA = array(1, dim = c(1, d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes)),
    fit_lengths = 1,
    SizeAgeTrans = NA,
    AgeingError = diag(d$n_ages),
    M_spec = "fix",
    Fixed_natmort = array(0.2, dim = c(1, d$n_regions, d$n_yrs, d$n_ages, d$n_sexes)),
    growth_model = "vb_schnute",
    growth_spec = "est_all",
    ln_growth_pars = ln_growth_pars,
    growth_A1 = 1,
    growth_A2 = d$n_ages,
    growth_len_lower = d$len_lower,
    waa_model = "wt_len",
    wt_len_pars = c(1e-5, 3)
  ), biol))
  input_list <- Setup_Mod_Movement(
    input_list = input_list,
    use_fixed_movement = 1,
    Fixed_Movement = array(1 / d$n_regions, dim = c(1, d$n_regions, d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes)),
    do_recruits_move = 0
  )
  input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)
  input_list <- suppressWarnings(do.call(Setup_Mod_Catch_and_F, utils::modifyList(list(
    input_list = input_list,
    ObsCatch = array(10, dim = per_fleet),
    UseCatch = array(1, dim = per_fleet),
    sigmaC_spec = "fix",
    sigmaF_spec = "fix",
    ObsDiscard = array(5, dim = per_fleet),
    UseDiscard = array(1, dim = per_fleet),
    discard_units = rep("biom", d$n_fleets),
    dmr_mean_spec = "fix",
    sigma_dmr_spec = "fix"
  ), catch)))
  input_list <- Setup_Mod_FishIdx_and_Comps(
    input_list = input_list,
    ObsFishIdx = array(1, dim = per_fleet),
    ObsFishIdx_SE = array(0.2, dim = per_fleet),
    UseFishIdx = array(1, dim = per_fleet),
    fish_idx_type = rep("biom", d$n_fleets),
    ObsFishAgeComps = array(0, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, d$n_fleets)),
    UseFishAgeComps = array(0, dim = per_fleet),
    FishAgeComps_LikeType = rep("none", d$n_fleets),
    FishAgeComps_Type = paste0("none_Year_1-terminal_Fleet_", fleets),
    ObsFishLenComps = array(1 / d$n_lens, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_lens, d$n_sexes, d$n_fleets)),
    UseFishLenComps = array(1, dim = per_fleet),
    ISS_FishLenComps = array(100, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_sexes, d$n_fleets)),
    FishLenComps_LikeType = rep("Multinomial", d$n_fleets),
    FishLenComps_Type = paste0("spltRjntS_Year_1-terminal_Fleet_", fleets),
    FishLenComps_sel = rep(comps_sel, d$n_fleets),
    fish_waa_selected = rep(waa_selected, d$n_fleets)
  )
  input_list <- Setup_Mod_SrvIdx_and_Comps(
    input_list = input_list,
    ObsSrvIdx = array(1, dim = per_survey),
    ObsSrvIdx_SE = array(0.2, dim = per_survey),
    UseSrvIdx = array(1, dim = per_survey),
    srv_idx_type = "abd",
    ObsSrvAgeComps = array(0, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_ages, d$n_sexes, 1)),
    UseSrvAgeComps = array(0, dim = per_survey),
    SrvAgeComps_LikeType = "none",
    SrvAgeComps_Type = "none_Year_1-terminal_Fleet_1",
    ObsSrvLenComps = array(0, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_lens, d$n_sexes, 1)),
    UseSrvLenComps = array(0, dim = per_survey),
    SrvLenComps_LikeType = "none",
    SrvLenComps_Type = "none_Year_1-terminal_Fleet_1"
  )
  input_list <- do.call(Setup_Mod_Fishsel_and_Q, utils::modifyList(list(
    input_list = input_list,
    fish_sel_model = paste0("logist1_Fleet_", fleets),
    fish_q_spec = rep("est_all", d$n_fleets),
    fish_selex_type = "length",
    use_fixed_fish_sel = rep(1, d$n_fleets),
    fish_fixed_sel_pars_spec = rep("fix_fish_sel_input", d$n_fleets),
    fish_sel_input = ret_len_curves(halfway = 2.5, n_yrs = n_yrs),
    ret_selex_type = "length",
    use_fixed_ret_sel = rep(1, d$n_fleets),
    ret_fixed_sel_pars_spec = rep("fix_ret_sel_input", d$n_fleets),
    ret_sel_input = ret_len_curves(halfway = 4, n_yrs = n_yrs)
  ), fishsel))
  input_list <- do.call(Setup_Mod_Srvsel_and_Q, utils::modifyList(list(
    input_list = input_list,
    srv_sel_model = "logist1_Fleet_1",
    srv_fixed_sel_pars_spec = "est_all",
    srv_q_spec = "est_all"
  ), srvsel))
  Setup_Mod_Weighting(
    input_list = input_list,
    Wt_Catch = 1,
    Wt_FishIdx = 1,
    Wt_SrvIdx = 1,
    Wt_Rec = 1,
    Wt_F = 1,
    Wt_Tagging = 0,
    Wt_FishAgeComps = array(1, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_sexes, d$n_fleets)),
    Wt_FishLenComps = array(1, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_sexes, d$n_fleets)),
    Wt_SrvAgeComps = array(1, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_sexes, 1)),
    Wt_SrvLenComps = array(1, dim = c(d$n_regions, d$n_yrs, d$n_seas, d$n_sexes, 1))
  )
}

ret_len_evaluate <- function(...) {
  input_list <- ret_len_input(...)
  fit_model(input_list$data, input_list$par, input_list$map, random = NULL, do_optim = FALSE, silent = TRUE)
}

# landings and discards at age, added up one length at a time from the reported curves, keys, fishing mortality and
# numbers. a fish weighs what its length bin does
ret_len_by_hand <- function(rep, yrs = seq_len(ret_len$n_yrs)) {
  d <- ret_len
  weight_at_length <- 1e-5 * (d$len_lower + 5)^3
  empty <- array(0, dim = c(1, d$n_regions, length(yrs), d$n_seas, d$n_ages, d$n_sexes, d$n_fleets))
  out <- list(ret_FAA = empty, disc_FAA = empty, landed_number = empty, landed_weight = empty, discard_number = empty, discard_weight = empty)
  for(r in 1:d$n_regions) {
    for(y in yrs) {
      for(seas in 1:d$n_seas) {
        for(f in 1:d$n_fleets) {
          for(s in 1:d$n_sexes) {
            for(a in 1:d$n_ages) {

              total_mortality <- rep$ZAA[1,r,y,seas,a,s]
              present <- rep$NAA[1,r,y,seas,a,s] * (1 - exp(-total_mortality)) / total_mortality # mean numbers over the season

              # what the fleet does with the fish of each length
              taken_l <- rep$Fmort[r,y,seas,f] * rep$SizeAgeTrans_fish[1,r,y,seas,,a,s,f] * rep$fish_sel_l[r,y,,s,f]
              kept_l <- taken_l * rep$ret_sel_l[r,y,,s,f]
              thrown_l <- taken_l * (1 - rep$ret_sel_l[r,y,,s,f])

              out$ret_FAA[1,r,y,seas,a,s,f] <- sum(kept_l)
              out$disc_FAA[1,r,y,seas,a,s,f] <- sum(thrown_l) * rep$dmr[r,y,seas,f] # only the discards that die
              out$landed_number[1,r,y,seas,a,s,f] <- present * sum(kept_l)
              out$landed_weight[1,r,y,seas,a,s,f] <- present * sum(kept_l * weight_at_length)
              out$discard_number[1,r,y,seas,a,s,f] <- present * sum(thrown_l)
              out$discard_weight[1,r,y,seas,a,s,f] <- present * sum(thrown_l * weight_at_length)

            } # end a loop
          } # end s loop
        } # end f loop
      } # end seas loop
    } # end y loop
  } # end r loop
  return(out)
}

# total over ages and sexes
over_ages <- function(at_age) apply(at_age, c(1, 2, 3, 4, 7), sum)
