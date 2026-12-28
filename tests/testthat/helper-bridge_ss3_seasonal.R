# A simulated two area SS3 model with two seasons, rebuilt in SPoRC. Each growth pattern has recruits settling in March and
# in September, which are four populations on one stock-recruitment curve, and the split between them changes by year.
# The inputs and SS3's fit are in ss3_yearly_split_reference.rds, from dev/ss3_seasonal_bridge. Not a stock assessment.

#' Build the seasonal SS3 model in SPoRC at SS3's estimates
#'
#' @param dat List read from \code{ss3_yearly_split_reference.rds}.
#'
#' @return An input list with parameters at SS3's estimates.
#'
#' @keywords internal
build_ss3_seasonal_bridge <- function(dat) {

  years <- dat$years
  n_yrs <- length(years)
  n_ages <- length(dat$ages)
  n_pop <- 4 # growth pattern 1 in March and September, then growth pattern 2
  natal_region <- c(1, 1, 2, 2)
  settle_seas <- c(1, 2, 1, 2)

  # Setup dimensions
  input_list <- Setup_Mod_Dim(
    years = years,
    ages = dat$ages,
    lens = NA,
    n_regions = 2,
    n_sexes = 2,
    n_fish_fleets = 2,
    n_srv_fleets = 4,
    n_seas = 2,
    seasdur = c(0.5, 0.5),
    n_pop = n_pop,
    natal_region = natal_region,
    verbose = FALSE
  )

  # Setup recruitment
  fixed_rec_seas_prop <- array(0, dim = c(n_pop, 2))
  for(p in 1:n_pop) fixed_rec_seas_prop[p,settle_seas[p]] <- 1 # each population recruits in its own season
  input_list <- Setup_Mod_Rec(
    input_list = input_list,
    rec_model = "bh_rec",
    rec_dd = "global", # one curve over every population
    rec_pop_prop = dat$base_prop,
    rec_pop_prop_spec = "est",
    rec_pop_prop_model = "iid", # yearly deviations on the split
    rec_pop_prop_dev_pops = c(2, 4), # September settlers
    rec_pop_prop_dev_yrs = dat$dev_yrs,
    sigma_rec_pop_prop_spec = "fix",
    h_spec = "fix",
    steepness_h = array(qlogis((dat$h - 0.2) / 0.8), dim = c(n_pop, 2)),
    rec_lag = 0,
    spawn_seas = 1,
    t_spawn = 0,
    use_fixed_rec_seas_prop = 1,
    fixed_rec_seas_prop = fixed_rec_seas_prop,
    rec_seas_prop_spec = "fix",
    rec_settle_frac = array(1 / 3, dim = c(n_pop, 2)), # two months into each season
    rec_region_prop_spec = "no_dispersal",
    sigmaR_spec = "fix",
    ln_sigmaR = array(log(dat$sigmaR), dim = c(2, n_pop, 2)),
    init_age_strc = 2,
    InitDevs_type = "equil",
    InitDevs_spec = "est_shared_r",
    RecDevs_spec = "est_shared_pop_r", # one deviation for the total
    sexratio_spec = "fix",
    ln_global_R0 = rep(dat$ln_R0, n_pop)
  )

  # Setup biologicals
  WAA <- array(0, dim = c(n_pop, 2, n_yrs, 2, n_ages, 2))
  MatAA <- array(0, dim = c(n_pop, 2, n_yrs, 2, n_ages, 2))
  WAA_srv <- array(0, dim = c(n_pop, 2, n_yrs, 2, n_ages, 2, 4))
  for(y in 1:n_yrs) {
    for(r in 1:2) {
      WAA[,r,y,,,] <- dat$weight
      MatAA[,r,y,,,] <- dat$maturity
    } # end r loop
    # this SS3 version reads a biomass survey's weights from another season and settlement, different in odd and even years
    for(a in 1:n_ages) {
      for(s in 1:2) WAA_srv[,,y,,a,s,] <- dat$weight_srv[(y - 1) %% 2 + 1,a,s]
    } # end a loop
  } # end y loop
  input_list <- Setup_Mod_Biologicals(
    input_list = input_list,
    WAA = WAA,
    WAA_srv = WAA_srv,
    MatAA = MatAA,
    fit_lengths = 0,
    AgeingError = dat$AgeingError,
    M_spec = "fix",
    Fixed_natmort = array(0.1, dim = c(n_pop, 2, n_yrs, 2, n_ages, 2))
  )

  # Setup movement, in the first season from age 1
  Fixed_Movement <- array(0, dim = c(n_pop, 2, 2, n_yrs, 2, n_ages, 2))
  for(r in 1:2) {
    Fixed_Movement[,r,r,,,,] <- 1
    Fixed_Movement[,r,r,,1,2:n_ages,] <- 1 - dat$move_rate
    Fixed_Movement[,r,3 - r,,1,2:n_ages,] <- dat$move_rate
  } # end r loop
  input_list <- Setup_Mod_Movement(
    input_list = input_list,
    use_fixed_movement = 1,
    Fixed_Movement = Fixed_Movement,
    do_recruits_move = 0,
    move_timing = "mortality_first"
  )
  input_list <- Setup_Mod_Tagging(input_list = input_list, use_conv_fish_tagging = 0)

  # Setup catch
  input_list <- Setup_Mod_Catch_and_F(
    input_list = input_list,
    ObsCatch = dat$ObsCatch,
    UseCatch = dat$UseCatch,
    Use_F_pen = 0,
    sigmaC_spec = "fix",
    ln_sigmaC = array(log(0.001), dim = c(2, n_yrs, 2, 2)),
    ln_F_mean_spec = "fix"
  )

  # Setup fishery observations
  input_list <- Setup_Mod_FishIdx_and_Comps(
    input_list = input_list,
    ObsFishIdx = array(NA, dim = c(2, n_yrs, 2, 2)),
    ObsFishIdx_SE = array(NA, dim = c(2, n_yrs, 2, 2)),
    UseFishIdx = array(0, dim = c(2, n_yrs, 2, 2)),
    fish_idx_type = rep("none", 2),
    ObsFishAgeComps = dat$fish_age$Obs,
    UseFishAgeComps = dat$fish_age$Use,
    ISS_FishAgeComps = dat$fish_age$ISS,
    FishAgeComps_LikeType = rep("Multinomial", 2),
    FishAgeComps_Type = paste0("spltRjntS_Year_1-terminal_Fleet_", 1:2),
    ObsFishLenComps = array(NA, dim = c(2, n_yrs, 2, 1, 2, 2)),
    UseFishLenComps = array(0, dim = c(2, n_yrs, 2, 2)),
    ISS_FishLenComps = NULL,
    FishLenComps_LikeType = rep("none", 2),
    FishLenComps_Type = paste0("none_Year_1-terminal_Fleet_", 1:2)
  )

  # Setup survey observations, a biomass survey and a survey of age 0 in each area
  t_srv <- array(0.5, dim = c(2, 2, 4))
  input_list <- Setup_Mod_SrvIdx_and_Comps(
    input_list = input_list,
    ObsSrvIdx = dat$ObsSrvIdx,
    ObsSrvIdx_SE = dat$ObsSrvIdx_SE,
    UseSrvIdx = dat$UseSrvIdx,
    srv_idx_type = c("biom", "abd", "biom", "abd"),
    srv_idx_ages = list(1:n_ages, 1, 1:n_ages, 1),
    ObsSrvAgeComps = dat$srv_age$Obs,
    UseSrvAgeComps = dat$srv_age$Use,
    ISS_SrvAgeComps = dat$srv_age$ISS,
    SrvAgeComps_LikeType = c("Multinomial", "none", "Multinomial", "none"),
    SrvAgeComps_Type = paste0(c("spltRjntS", "none", "spltRjntS", "none"), "_Year_1-terminal_Fleet_", 1:4),
    ObsSrvLenComps = array(NA, dim = c(2, n_yrs, 2, 1, 2, 4)),
    UseSrvLenComps = array(0, dim = c(2, n_yrs, 2, 4)),
    ISS_SrvLenComps = NULL,
    SrvLenComps_LikeType = rep("none", 4),
    SrvLenComps_Type = paste0("none_Year_1-terminal_Fleet_", 1:4),
    t_srv = t_srv
  )

  # Setup selectivity, logistic with an inflection and a 95 percent width
  input_list <- Setup_Mod_Fishsel_and_Q(
    input_list = input_list,
    fish_sel_model = paste0("logist2_Fleet_", 1:2),
    fish_fixed_sel_pars_spec = rep("fix", 2),
    fish_q_spec = rep("fix", 2)
  )
  input_list <- Setup_Mod_Srvsel_and_Q(
    input_list = input_list,
    srv_sel_model = paste0("logist2_Fleet_", 1:4),
    srv_fixed_sel_pars_spec = rep("fix", 4),
    srv_q_type = rep("geo", 4), # solved
    srv_q_spec = rep("fix", 4),
    t_srv = t_srv
  )
  input_list <- Setup_Mod_Weighting(input_list = input_list, addtocomp = 1e-7, addtosrvidx = 0, addtofishidx = 0)

  # Mapping, fishing mortality where there is catch, and one curve for each fleet in both sexes
  map_F <- array(NA, dim = dim(input_list$par$ln_F_devs))
  map_F[dat$UseCatch == 1] <- 1:sum(dat$UseCatch == 1)
  input_list$map$ln_F_devs <- factor(map_F)
  map_fish_sel <- array(NA, dim = dim(input_list$par$fish_fixed_sel_pars))
  map_srv_sel <- array(NA, dim = dim(input_list$par$srv_fixed_sel_pars))
  biom_srv <- c(1, 3) # the biomass surveys
  for(f in 1:2) {
    for(k in 1:2) {
      map_fish_sel[,k,,,f] <- k + 2 * (f - 1)
      map_srv_sel[,k,,,biom_srv[f]] <- k + 2 * (f - 1)
    } # end k loop
  } # end f loop
  input_list$map$fish_fixed_sel_pars <- factor(map_fish_sel)
  input_list$map$srv_fixed_sel_pars <- factor(map_srv_sel)

  # SS3's estimates
  for(p in 1:n_pop) input_list$par$ln_RecDevs[p,natal_region[p],] <- dat$est$ln_RecDevs
  input_list$par$rec_pop_prop_devs[] <- dat$est$rec_pop_prop_devs
  input_list$par$ln_sigma_rec_pop_prop[] <- log(dat$sigma_rec_pop_prop)
  input_list$par$ln_F_mean[] <- 0
  input_list$par$ln_F_devs[] <- dat$est$ln_F_devs
  input_list$par$fish_fixed_sel_pars[] <- dat$est$fish_fixed_sel_pars
  input_list$par$srv_fixed_sel_pars[] <- dat$est$srv_fixed_sel_pars

  return(input_list)

} # end function
