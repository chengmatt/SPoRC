# Stage 1 of 3: model setup
#
# Operating model fleet inputs. Setup_Sim_Fishing and Setup_Sim_Survey each populate a whole fleet at once,
# spanning every topic the setup_fishery_*.R and setup_survey_*.R files split apart on the estimation side.

#' Set up fishery inputs for the operating model
#'
#' Sets up fishing mortality, fishery selectivity, catchability, retention and discard
#' mortality, and how catch, discards, fishery indices and compositions are simulated in
#' the operating model. Most data sources have a population-specific counterpart
#' (\code{_pop}), which is drawn from each population's own numbers and never summed over
#' populations. Call after \code{\link{Setup_Sim_Dim}}.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#' @param ln_sigmaC Observation error for catch, log scale
#'   \code{[n_regions x n_yrs x n_seas x n_fish_fleets]} (default = \code{log(0.02)}).
#' @param ln_sigmaC_pop Observation error for population-specific catch, log scale
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]}
#'   (default = \code{log(0.02)}).
#' @param ln_sigmaCAA Observation error for catch at age, log scale
#'   \code{[n_obs_ages x n_sexes x n_fish_fleets]} (default = \code{log(0.2)}). The sex
#'   dimension is required.
#' @param ln_sigmaDAA Observation error for discards at age, log scale
#'   \code{[n_obs_ages x n_sexes x n_fish_fleets]} (default = \code{log(0.2)}).
#' @param UseCatchAA Indicator for whether catch at age is simulated (\code{1}) or not
#'   (\code{0}) \code{[n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{0}). Catch at age is read through \code{AgeingError_fish_input} onto
#'   the observed ages, as in the estimation model. A data source summed over sexes has
#'   its flag in the first sex.
#' @param UseDiscardAA Indicator for whether discards at age are simulated, dimensioned as
#'   \code{UseCatchAA} (default = \code{0}).
#' @param ObsCatchAA_SE Reported standard errors for catch at age, dimensioned as
#'   \code{UseCatchAA} (default = \code{NULL}, zeros). Only read when
#'   \code{CatchAA_sigma_form} uses the data.
#' @param ObsDiscardAA_SE Reported standard errors for discards at age, dimensioned as
#'   \code{UseDiscardAA} (default = \code{NULL}, zeros).
#' @param CatchAA_Type Which dimensions catch at age is reported by
#'   (default = \code{"spltRaggS"}). One value for all fleets, one per fleet, or year and
#'   fleet specifications such as \code{"spltRaggS_Year_1-20_Fleet_1"}. Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Summed over regions and sexes
#'     \item \code{"spltRaggS"} (\code{1}): Split by region, summed over sexes
#'     \item \code{"aggRspltS"} (\code{2}): Summed over regions, split by sex
#'     \item \code{"spltRspltS"} (\code{3}): Split by region and sex
#'   }
#'   A summed dimension is stored in its first region or sex.
#' @param DiscardAA_Type Which dimensions discards at age are reported by, with the options
#'   of \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param CatchAA_LikeType Error distribution for catch at age, one value for all fleets or
#'   one per fleet (default = \code{"lognormal"}). Options:
#'   \itemize{
#'     \item \code{"lognormal"} (\code{0}): Lognormal
#'     \item \code{"normal"} (\code{1}): Normal
#'   }
#' @param DiscardAA_LikeType Error distribution for discards at age, with the options of
#'   \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param CatchAA_sigma_form Where the observation error for catch at age comes from
#'   (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): \code{ln_sigmaCAA} alone
#'     \item \code{"data"} (\code{1}): \code{ObsCatchAA_SE} alone
#'     \item \code{"est_additive"} (\code{2}): The sum of both
#'     \item \code{"est_quadrature"} (\code{3}): Both, added in quadrature
#'   }
#' @param DiscardAA_sigma_form Where the observation error for discards at age comes from,
#'   with the options of \code{CatchAA_sigma_form} (default = \code{"none"}).
#' @param use_catch_aa Indicator for whether each fleet's catch at age is simulated
#'   \code{[n_fish_fleets]} (default = \code{0}).
#' @param use_discard_aa Indicator for whether each fleet's discards at age are simulated
#'   \code{[n_fish_fleets]} (default = \code{0}).
#' @param AgeObsCorr_catch Correlation of the catch at age residuals, one value for all
#'   fleets or one per fleet, as in \code{\link{Setup_Mod_Catch_and_F}}
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{0}): Independent across ages
#'     \item \code{"1dar1"} (\code{1}): AR1 across ages
#'     \item \code{"us"} (\code{2}): Unstructured across ages
#'     \item \code{"2dar1"} (\code{3}): AR1 across ages and observed years
#'   }
#'   For a correlated fleet, the residuals for every year and age are drawn together
#'   before the first year.
#' @param AgeObsCorr_discard Correlation of the discards at age residuals, with the options
#'   of \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param trans_rho_catch Correlation across ages for catch at age, unconstrained
#'   \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{NULL}, zero).
#' @param trans_rho_catch_year Correlation across years for catch at age, unconstrained
#'   \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{NULL}, zero).
#' @param trans_rho_catch_us Unstructured correlation parameters for catch at age, one per
#'   pair of observed ages, unconstrained \code{[n_pairs x n_regions x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}, zero).
#' @param trans_rho_discard Correlation across ages for discards at age, as
#'   \code{trans_rho_catch} (default = \code{NULL}, zero).
#' @param trans_rho_discard_year Correlation across years for discards at age, as
#'   \code{trans_rho_catch_year} (default = \code{NULL}, zero).
#' @param trans_rho_discard_us Unstructured correlation parameters for discards at age, as
#'   \code{trans_rho_catch_us} (default = \code{NULL}, zero).
#' @param CatchAA_seas_Type Whether catch at age is drawn each season or once a year, one
#'   value for all fleets or one per fleet (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Drawn each season
#'     \item \code{"aggSeas"} (\code{1}): Drawn once a year from all seasons summed, into
#'       the season its \code{UseCatchAA} flags name
#'   }
#' @param DiscardAA_seas_Type Whether discards at age are drawn each season or once a year,
#'   with the options of \code{CatchAA_seas_Type} (default = \code{0}).
#' @param UseCatchAA_pop Indicator for whether population-specific catch at age is
#'   simulated \code{[n_pop x n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x
#'   n_fish_fleets]} (default = \code{NULL}, none).
#' @param UseDiscardAA_pop Indicator for whether population-specific discards at age are
#'   simulated, dimensioned as \code{UseCatchAA_pop} (default = \code{NULL}, none).
#' @param ln_sigmaCAA_pop Observation error for population-specific catch at age, log
#'   scale \code{[n_pop x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, \code{log(0.2)}).
#' @param ln_sigmaDAA_pop Observation error for population-specific discards at age, log
#'   scale \code{[n_pop x n_obs_ages x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, \code{log(0.2)}).
#' @param ObsCatchAA_pop_SE Reported standard errors for population-specific catch at age,
#'   dimensioned as \code{UseCatchAA_pop} (default = \code{NULL}, zeros).
#' @param ObsDiscardAA_pop_SE Reported standard errors for population-specific discards at
#'   age, dimensioned as \code{UseDiscardAA_pop} (default = \code{NULL}, zeros).
#' @param CatchAA_pop_Type Which dimensions population-specific catch at age is reported
#'   by, with the options of \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param DiscardAA_pop_Type Which dimensions population-specific discards at age are
#'   reported by, with the options of \code{CatchAA_Type} (default = \code{"spltRaggS"}).
#' @param CatchAA_pop_LikeType Error distribution for population-specific catch at age,
#'   with the options of \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param DiscardAA_pop_LikeType Error distribution for population-specific discards at
#'   age, with the options of \code{CatchAA_LikeType} (default = \code{"lognormal"}).
#' @param CatchAA_pop_sigma_form Where the observation error for population-specific catch
#'   at age comes from, with the options of \code{CatchAA_sigma_form}
#'   (default = \code{"none"}).
#' @param DiscardAA_pop_sigma_form Where the observation error for population-specific
#'   discards at age comes from, with the options of \code{CatchAA_sigma_form}
#'   (default = \code{"none"}).
#' @param CatchAA_pop_seas_Type Whether population-specific catch at age is drawn each
#'   season or once a year, with the options of \code{CatchAA_seas_Type}
#'   (default = \code{0}).
#' @param DiscardAA_pop_seas_Type Whether population-specific discards at age are drawn
#'   each season or once a year, with the options of \code{CatchAA_seas_Type}
#'   (default = \code{0}).
#' @param AgeObsCorr_catch_pop Correlation of the population-specific catch at age
#'   residuals, with the options of \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param AgeObsCorr_discard_pop Correlation of the population-specific discards at age
#'   residuals, with the options of \code{AgeObsCorr_catch} (default = \code{"iid"}).
#' @param trans_rho_catch_pop Correlation across ages for population-specific catch at age,
#'   unconstrained \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, zero).
#' @param trans_rho_catch_pop_year Correlation across years for population-specific catch
#'   at age, unconstrained \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{NULL}, zero).
#' @param trans_rho_catch_pop_us Unstructured correlation parameters for
#'   population-specific catch at age, unconstrained \code{[n_pairs x n_pop x n_regions x
#'   n_sexes x n_fish_fleets]} (default = \code{NULL}, zero).
#' @param trans_rho_discard_pop Correlation across ages for population-specific discards at
#'   age, as \code{trans_rho_catch_pop} (default = \code{NULL}, zero).
#' @param trans_rho_discard_pop_year Correlation across years for population-specific
#'   discards at age, as \code{trans_rho_catch_pop_year} (default = \code{NULL}, zero).
#' @param trans_rho_discard_pop_us Unstructured correlation parameters for
#'   population-specific discards at age, as \code{trans_rho_catch_pop_us}
#'   (default = \code{NULL}, zero).
#' @param catch_units Catch units for each fleet \code{[n_fish_fleets]}
#'   (default = \code{1}). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance
#'     \item \code{"biom"} (\code{1}): Biomass
#'   }
#' @param init_F_val Initial fishing mortality used to set up the initial age structure
#'   \code{[n_regions x n_seas x n_fish_fleets]} (default = \code{0}).
#' @param Fmort_input Fishing mortality \code{[n_regions x n_yrs x n_seas x n_fish_fleets x
#'   n_sims]} (default = \code{0.1}).
#' @param fish_sel_input Fishery selectivity at age \code{[n_pop x n_regions x n_yrs x
#'   n_seas x n_ages x n_sexes x n_fish_fleets x n_sims]} (required).
#' @param fish_q_input Fishery catchability \code{[n_regions x n_yrs x n_fish_fleets x
#'   n_sims]} (default = \code{1}).
#' @param ObsFishIdx_SE Observation error for the fishery index \code{[n_regions x n_yrs x
#'   n_seas x n_fish_fleets]} (default = \code{0.2}).
#' @param ObsFishIdx_pop_SE Observation error for the population-specific fishery index
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]} (default = \code{0.2}).
#' @param fish_idx_type Fishery index type \code{[n_regions x n_fish_fleets]}
#'   (default = \code{1}). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance index
#'     \item \code{"biom"} (\code{1}): Biomass index
#'     \item \code{"none"} (\code{999}): No index
#'   }
#' @param fish_idx_ages Ages counted in each fleet's index, a 0/1 array \code{[n_ages x
#'   n_fish_fleets]}, as \code{fish_idx_ages} in the estimation model
#'   (default = \code{NULL}, all ages).
#' @param FishIdx_LikeType Error distribution for each fleet's index \code{[n_fish_fleets]}
#'   (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"lognormal"} (\code{0}): Lognormal
#'     \item \code{"normal"} (\code{1}): Normal
#'     \item \code{"mvn"} (\code{2}): Multivariate normal, drawn from \code{FishIdx_Cov}
#'       instead of \code{ObsFishIdx_SE} (see \code{\link{cov_to_factor}})
#'   }
#'   The population-specific index of an \code{"mvn"} fleet stays lognormal.
#' @param sigmaFishIdx_form How the fishery index sd combines \code{ObsFishIdx_SE} with an
#'   estimated part, as \code{sigmaFishIdx_spec} in
#'   \code{\link{Setup_Mod_FishIdx_and_Comps}} (default = \code{"fix"}). Options:
#'   \itemize{
#'     \item \code{"fix"} (\code{0}): \code{ObsFishIdx_SE} alone
#'     \item \code{"est_additive"} (\code{1}): \code{SE + sigma}
#'     \item \code{"est_quadrature"} (\code{2}): \code{sqrt(SE^2 + sigma^2)}
#'     \item \code{"est_replace"} (\code{3}): \code{sigma} alone
#'   }
#'   \code{ObsFishIdx_SE} keeps the reported errors, so a refit estimates the same part.
#' @param ln_sigmaFishIdx Estimated part of the fishery index sd, log scale
#'   \code{[n_fish_fleets]} (default = \code{NULL}). Required when
#'   \code{sigmaFishIdx_form} is not \code{"fix"}.
#' @param sigmaFishIdx_pop_form How the population-specific fishery index sd is formed,
#'   with the options of \code{sigmaFishIdx_form} (default = \code{"fix"}).
#' @param ln_sigmaFishIdx_pop Estimated part of the population-specific fishery index sd,
#'   log scale \code{[n_fish_fleets]} (default = \code{NULL}).
#' @param Catch_seas_Type Whether catch is drawn each season or once a year, one value for
#'   all fleets or one per fleet (default = \code{NULL}, \code{"spltSeas"}). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Drawn each season
#'     \item \code{"aggSeas"} (\code{1}): Drawn once a year as the season total, into the
#'       season named in \code{seas_agg_slot}
#'   }
#'   Under \code{"aggSeas"}, the other seasons are left at zero and the observation error
#'   is applied once to the total. An estimation model fit to these data should flag the
#'   same season in its \code{Use} array and set the matching argument in
#'   \code{\link{Setup_Mod_Catch_and_F}} or \code{\link{Setup_Mod_FishIdx_and_Comps}}.
#' @param Catch_pop_seas_Type Whether population-specific catch is drawn each season or
#'   once a year, with the options of \code{Catch_seas_Type} (default = \code{NULL}).
#' @param FishIdx_seas_Type Whether the fishery index is drawn each season or once a year,
#'   with the options of \code{Catch_seas_Type} (default = \code{NULL}). Cannot be
#'   \code{"aggSeas"} for an \code{"mvn"} fleet.
#' @param FishIdx_pop_seas_Type Whether the population-specific fishery index is drawn
#'   each season or once a year, with the options of \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param FishAgeComps_seas_Type Whether fishery age compositions are drawn each season or
#'   once a year, with the options of \code{Catch_seas_Type} (default = \code{NULL}). A
#'   year total is drawn from the numbers summed over the year.
#' @param Discard_seas_Type Whether discards are drawn each season or once a year, with the
#'   options of \code{Catch_seas_Type} (default = \code{NULL}). A discard fraction is then
#'   the year's discards over the year's catch.
#' @param Discard_pop_seas_Type Whether population-specific discards are drawn each season
#'   or once a year, with the options of \code{Catch_seas_Type} (default = \code{NULL}).
#' @param FishLenComps_seas_Type Whether fishery length compositions are drawn each season
#'   or once a year, with the options of \code{Catch_seas_Type} (default = \code{NULL}).
#' @param FishAgeComps_pop_seas_Type Whether population-specific fishery age compositions
#'   are drawn each season or once a year, with the options of \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param FishLenComps_pop_seas_Type Whether population-specific fishery length
#'   compositions are drawn each season or once a year, with the options of
#'   \code{Catch_seas_Type} (default = \code{NULL}).
#' @param FishAgeComps_discard_seas_Type Whether discard age compositions are drawn each
#'   season or once a year, with the options of \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param FishLenComps_discard_seas_Type Whether discard length compositions are drawn each
#'   season or once a year, with the options of \code{Catch_seas_Type}
#'   (default = \code{NULL}).
#' @param FishAgeComps_discard_pop_seas_Type Whether population-specific discard age
#'   compositions are drawn each season or once a year, with the options of
#'   \code{Catch_seas_Type} (default = \code{NULL}).
#' @param FishLenComps_discard_pop_seas_Type Whether population-specific discard length
#'   compositions are drawn each season or once a year, with the options of
#'   \code{Catch_seas_Type} (default = \code{NULL}).
#' @param seas_agg_slot Named list, by data source (\code{"Catch"}, \code{"FishIdx_pop"},
#'   \code{"FishAgeComps_discard"}, and so on), of the season each fleet's year total is
#'   written into, each an integer matrix \code{[n_yrs x n_fish_fleets]}
#'   (default = \code{NULL}, season 1). \code{\link{simulation_self_test}} and
#'   \code{\link{condition_closed_loop_simulations}} fill this from the estimation model's
#'   \code{Use} arrays.
#' @param FishIdx_Cov List with one fixed covariance matrix per fleet, over that fleet's
#'   fitted index observations in the order they appear in \code{UseFishIdx}
#'   (default = \code{NULL}). Required for \code{"mvn"} fleets.
#' @param UseFishIdx Indicator array from the estimation model \code{[n_regions x n_yrs x
#'   n_seas x n_fish_fleets]}, used to place each simulated observation in
#'   \code{FishIdx_Cov} (default = \code{NULL}). Required for \code{"mvn"} fleets. The year
#'   dimension may be shorter than \code{n_yrs}, in which case later years use the mean
#'   scale and loading from \code{\link{cov_to_factor}}.
#' @param FishIdx_CV Coefficient of variation of each \code{"mvn"} fleet's index
#'   \code{[n_fish_fleets]}, \code{NA} for other fleets (default = \code{NULL}). If supplied,
#'   the index sd is \code{FishIdx_CV} times the true index, so it follows the population.
#'   Years in \code{FishIdx_Cov} keep their own sd, and \code{FishIdx_Cov} can be left out to
#'   use the coefficient of variation in every year.
#' @param FishIdx_Corr Correlation between any two index observations of each \code{"mvn"}
#'   fleet \code{[n_fish_fleets]}, from 0 to less than 1 (default = \code{NULL}). Required
#'   with \code{FishIdx_CV}, and used in every year in place of the correlations in
#'   \code{FishIdx_Cov}.
#' @param comp_fish_caal_like Conditional age-at-length likelihood for each fleet
#'   \code{[n_fish_fleets]} (default = \code{999}). Options:
#'   \itemize{
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param ISS_Fish_caal Number of fish aged in each length bin \code{[n_regions x n_yrs x
#'   n_seas x n_caal_lens x n_sexes x n_fish_fleets x n_sims]} (default = \code{NULL}, no
#'   conditional age-at-length). Conditional age-at-length is simulated when this is
#'   supplied and \code{comp_fish_caal_like} is not \code{"none"}. A bin whose sample size
#'   rounds to zero is skipped. Requires \code{n_lens}.
#' @param ln_Fish_caal_theta Overdispersion for the Dirichlet-multinomial, log scale
#'   \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{NULL}, \code{log(1)}).
#'   Read at \code{[r, s, f]} when sexes are split and at \code{[r, 1, f]} when joint.
#' @param ln_Fish_caal_theta_agg Overdispersion for aggregated conditional age-at-length,
#'   log scale \code{[n_fish_fleets]} (default = \code{NULL}, \code{log(1)}).
#' @param Fish_caal_Type Conditional age-at-length structure \code{[n_yrs x n_fish_fleets]}
#'   (default = \code{999}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Pooled across regions and sexes
#'     \item \code{"spltRspltS"} (\code{1}): Split by region and sex, each sex in a length
#'       bin drawn as its own sample
#'     \item \code{"spltRjntS"} (\code{2}): Split by region, one sample across ages and
#'       sexes
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param comp_fishage_like Fishery age composition likelihood for each fleet
#'   \code{[n_fish_fleets]} (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"iid-Logistic-Normal"} (\code{2}): Logistic-normal, independent bins
#'     \item \code{"1d-Logistic-Normal"} (\code{3}): Logistic-normal, AR1 across bins
#'     \item \code{"2d-Logistic-Normal"} (\code{4}): Logistic-normal, AR1 across bins and a
#'       constant correlation across sexes. Requires \code{"spltRjntS"} compositions
#'     \item \code{"iid-Logistic-Normal-miss0"} (\code{5}): As \code{2}, with the variance
#'       divided by the input sample size
#'     \item \code{"1d-Logistic-Normal-miss0"} (\code{6}): As \code{3}, with the variance
#'       divided by the input sample size and a positive correlation
#'     \item \code{"2d-Logistic-Normal-miss0"} (\code{7}): As \code{4}, with the variance
#'       divided by the input sample size and positive correlations
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param ISS_FishAgeComps Input sample size for fishery age compositions
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]}
#'   (default = \code{100}).
#' @param ln_FishAge_theta Overdispersion (Dirichlet-multinomial) or sd (logistic-normal)
#'   for fishery age compositions, log scale \code{[n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_FishAge_theta_agg Overdispersion or sd for aggregated fishery age
#'   compositions, log scale \code{[n_fish_fleets]} (default = \code{log(1)}).
#' @param FishAge_corr_pars_agg Correlation across bins for aggregated fishery age
#'   compositions, unconstrained \code{[n_fish_fleets]} (default = \code{0.01}).
#' @param FishAge_corr_pars Correlation parameters for fishery age compositions,
#'   unconstrained \code{[n_regions x n_sexes x n_fish_fleets x 2]}
#'   (default = \code{0.01}). The first is the correlation across bins and the second
#'   the correlation across sexes.
#' @param FishAgeComps_Type Fishery age composition structure \code{[n_yrs x
#'   n_fish_fleets]} (default = \code{2}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Aggregated across regions and sexes
#'     \item \code{"spltRspltS"} (\code{1}): Split by region and sex
#'     \item \code{"spltRjntS"} (\code{2}): Split by region, joint by sex
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param comp_fishlen_like Fishery length composition likelihood for each fleet, with the
#'   options of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishLenComps Input sample size for fishery length compositions
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]}
#'   (default = \code{100}).
#' @param ln_FishLen_theta Overdispersion or sd for fishery length compositions, log scale
#'   \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{log(1)}).
#' @param ln_FishLen_theta_agg Overdispersion or sd for aggregated fishery length
#'   compositions, log scale \code{[n_fish_fleets]} (default = \code{log(1)}).
#' @param FishLen_corr_pars_agg Correlation across bins for aggregated fishery length
#'   compositions, unconstrained \code{[n_fish_fleets]} (default = \code{0.01}).
#' @param FishLen_corr_pars Correlation parameters for fishery length compositions, as
#'   \code{FishAge_corr_pars} \code{[n_regions x n_sexes x n_fish_fleets x 2]}
#'   (default = \code{0.01}).
#' @param FishLenComps_Type Fishery length composition structure, with the options of
#'   \code{FishAgeComps_Type} \code{[n_yrs x n_fish_fleets]} (default = \code{2}).
#' @param comp_fishage_pop_like Population-specific fishery age composition likelihood,
#'   with the options of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishAgeComps_pop Input sample size for population-specific fishery age
#'   compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x
#'   n_sims]} (default = \code{100}).
#' @param ln_FishAge_pop_theta Overdispersion or sd for population-specific fishery age
#'   compositions, log scale \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_FishAge_pop_theta_agg Overdispersion or sd for aggregated
#'   population-specific fishery age compositions, log scale \code{[n_pop x
#'   n_fish_fleets]} (default = \code{log(1)}).
#' @param FishAge_pop_corr_pars Correlation parameters for population-specific fishery age
#'   compositions, unconstrained \code{[n_pop x n_regions x n_sexes x n_fish_fleets x 2]}
#'   (default = \code{0.01}).
#' @param FishAge_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific fishery age compositions, unconstrained \code{[n_pop x
#'   n_fish_fleets]} (default = \code{0.01}).
#' @param FishAgeComps_pop_Type Population-specific fishery age composition structure, with
#'   the options of \code{FishAgeComps_Type} (default = \code{2}).
#' @param comp_fishlen_pop_like Population-specific fishery length composition likelihood,
#'   with the options of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishLenComps_pop Input sample size for population-specific fishery length
#'   compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x
#'   n_sims]} (default = \code{100}).
#' @param ln_FishLen_pop_theta Overdispersion or sd for population-specific fishery length
#'   compositions, log scale \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_FishLen_pop_theta_agg Overdispersion or sd for aggregated population-specific
#'   fishery length compositions, log scale \code{[n_pop x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param FishLen_pop_corr_pars Correlation parameters for population-specific fishery
#'   length compositions, unconstrained \code{[n_pop x n_regions x n_sexes x n_fish_fleets
#'   x 2]} (default = \code{0.01}).
#' @param FishLen_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific fishery length compositions, unconstrained \code{[n_pop x
#'   n_fish_fleets]} (default = \code{0.01}).
#' @param FishLenComps_pop_Type Population-specific fishery length composition structure,
#'   with the options of \code{FishAgeComps_Type} (default = \code{2}).
#' @param FishLenComps_sel Whether fishery length compositions are selected at age or at
#'   length, as in \code{\link{Setup_Mod_FishIdx_and_Comps}} \code{[n_fish_fleets]}
#'   (default = \code{"age"}). Options:
#'   \itemize{
#'     \item \code{"age"} (\code{0}): Selected at age
#'     \item \code{"length"} (\code{1}): The fish available at each age are spread over
#'       length and selected with \code{fish_sel_l_input}
#'   }
#' @param fish_sel_l_input Fishery selectivity at length \code{[n_regions x n_yrs x n_lens
#'   x n_sexes x n_fish_fleets x n_sims]} (default = \code{NULL}). Required when any
#'   \code{FishLenComps_sel = "length"}, and when \code{\link{Setup_Sim_Fleet_Devs}} redraws the
#'   selectivity or retention of a fishery that selects and retains at length.
#' @param ret_sel_l_input Retention at length, dimensioned as \code{fish_sel_l_input}
#'   (default = \code{NULL}, retention stays at age). Read under
#'   \code{FishLenComps_sel = "length"} and when either curve is redrawn, as above.
#' @param ret_sel_input Retention at age, the share retained of the fish the fleet selects at
#'   each age \code{[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets x
#'   n_sims]} (default = \code{1}).
#' @param dmr_input Discard mortality rate \code{[n_regions x n_yrs x n_seas x
#'   n_fish_fleets x n_sims]} (default = \code{0}).
#' @param discard_units Discard units for each fleet \code{[n_fish_fleets]}
#'   (default = \code{3}). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance
#'     \item \code{"biom"} (\code{1}): Biomass
#'     \item \code{"abd_frac"} (\code{2}): Fraction of the catch in abundance
#'     \item \code{"biom_frac"} (\code{3}): Fraction of the catch in biomass
#'   }
#' @param ln_sigmaD Observation error for discards, log scale \code{[n_regions x n_yrs x
#'   n_seas x n_fish_fleets]} (default = \code{log(0.02)}).
#' @param ln_sigmaD_pop Observation error for population-specific discards, log scale
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]}
#'   (default = \code{log(0.02)}).
#' @param comp_fishage_discard_like Discard age composition likelihood, with the options of
#'   \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishAgeComps_discard Input sample size for discard age compositions
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]}
#'   (default = \code{100}).
#' @param ln_FishAge_discard_theta Overdispersion or sd for discard age compositions, log
#'   scale \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{log(1)}).
#' @param ln_FishAge_discard_theta_agg Overdispersion or sd for aggregated discard age
#'   compositions, log scale \code{[n_fish_fleets]} (default = \code{log(1)}).
#' @param FishAge_discard_corr_pars Correlation parameters for discard age compositions,
#'   unconstrained \code{[n_regions x n_sexes x n_fish_fleets x 2]}
#'   (default = \code{0.01}).
#' @param FishAge_discard_corr_pars_agg Correlation across bins for aggregated discard age
#'   compositions, unconstrained \code{[n_fish_fleets]} (default = \code{0.01}).
#' @param FishAgeComps_discard_Type Discard age composition structure, with the options of
#'   \code{FishAgeComps_Type} (default = \code{2}).
#' @param comp_fishlen_discard_like Discard length composition likelihood, with the options
#'   of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishLenComps_discard Input sample size for discard length compositions
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets x n_sims]}
#'   (default = \code{100}).
#' @param ln_FishLen_discard_theta Overdispersion or sd for discard length compositions,
#'   log scale \code{[n_regions x n_sexes x n_fish_fleets]} (default = \code{log(1)}).
#' @param ln_FishLen_discard_theta_agg Overdispersion or sd for aggregated discard length
#'   compositions, log scale \code{[n_fish_fleets]} (default = \code{log(1)}).
#' @param FishLen_discard_corr_pars Correlation parameters for discard length
#'   compositions, unconstrained \code{[n_regions x n_sexes x n_fish_fleets x 2]}
#'   (default = \code{0.01}).
#' @param FishLen_discard_corr_pars_agg Correlation across bins for aggregated discard
#'   length compositions, unconstrained \code{[n_fish_fleets]} (default = \code{0.01}).
#' @param FishLenComps_discard_Type Discard length composition structure, with the options
#'   of \code{FishAgeComps_Type} (default = \code{2}).
#' @param comp_fishage_discard_pop_like Population-specific discard age composition
#'   likelihood, with the options of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishAgeComps_discard_pop Input sample size for population-specific discard
#'   age compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fish_fleets
#'   x n_sims]} (default = \code{100}).
#' @param ln_FishAge_discard_pop_theta Overdispersion or sd for population-specific discard
#'   age compositions, log scale \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_FishAge_discard_pop_theta_agg Overdispersion or sd for aggregated
#'   population-specific discard age compositions, log scale \code{[n_pop x
#'   n_fish_fleets]} (default = \code{log(1)}).
#' @param FishAge_discard_pop_corr_pars Correlation parameters for population-specific
#'   discard age compositions, unconstrained \code{[n_pop x n_regions x n_sexes x
#'   n_fish_fleets x 2]} (default = \code{0.01}).
#' @param FishAge_discard_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific discard age compositions, unconstrained \code{[n_pop x
#'   n_fish_fleets]} (default = \code{0.01}).
#' @param FishAgeComps_discard_pop_Type Population-specific discard age composition
#'   structure, with the options of \code{FishAgeComps_Type} (default = \code{2}).
#' @param comp_fishlen_discard_pop_like Population-specific discard length composition
#'   likelihood, with the options of \code{comp_fishage_like} (default = \code{0}).
#' @param ISS_FishLenComps_discard_pop Input sample size for population-specific discard
#'   length compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x
#'   n_fish_fleets x n_sims]} (default = \code{100}).
#' @param ln_FishLen_discard_pop_theta Overdispersion or sd for population-specific discard
#'   length compositions, log scale \code{[n_pop x n_regions x n_sexes x n_fish_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_FishLen_discard_pop_theta_agg Overdispersion or sd for aggregated
#'   population-specific discard length compositions, log scale \code{[n_pop x
#'   n_fish_fleets]} (default = \code{log(1)}).
#' @param FishLen_discard_pop_corr_pars Correlation parameters for population-specific
#'   discard length compositions, unconstrained \code{[n_pop x n_regions x n_sexes x
#'   n_fish_fleets x 2]} (default = \code{0.01}).
#' @param FishLen_discard_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific discard length compositions, unconstrained \code{[n_pop x
#'   n_fish_fleets]} (default = \code{0.01}).
#' @param FishLenComps_discard_pop_Type Population-specific discard length composition
#'   structure, with the options of \code{FishAgeComps_Type} (default = \code{2}).
#'
#' @return Updated \code{sim_list} with the fishery inputs, character options converted to
#'   integer codes.
#'
#' @export Setup_Sim_Fishing
#' @family Simulation Setup
Setup_Sim_Fishing <- function(sim_list,

                              # Retained / total fishery dynamics
                              ln_sigmaC = array(log(0.02), dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
                              ln_sigmaC_pop = array(log(0.02), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
                              ln_sigmaCAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_sigmaDAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              UseCatchAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              UseDiscardAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ObsCatchAA_SE = NULL,
                              ObsDiscardAA_SE = NULL,
                              CatchAA_Type = "spltRaggS",
                              DiscardAA_Type = "spltRaggS",
                              CatchAA_LikeType = "lognormal",
                              DiscardAA_LikeType = "lognormal",
                              CatchAA_sigma_form = "none",
                              DiscardAA_sigma_form = "none",
                              use_catch_aa = rep(0, sim_list$n_fish_fleets),
                              use_discard_aa = rep(0, sim_list$n_fish_fleets),
                              AgeObsCorr_catch = "iid",
                              AgeObsCorr_discard = "iid",
                              trans_rho_catch = NULL,
                              trans_rho_catch_year = NULL,
                              trans_rho_catch_us = NULL,
                              trans_rho_discard = NULL,
                              trans_rho_discard_year = NULL,
                              trans_rho_discard_us = NULL,
                              CatchAA_seas_Type = 0,
                              DiscardAA_seas_Type = 0,
                              UseCatchAA_pop = NULL,
                              UseDiscardAA_pop = NULL,
                              ln_sigmaCAA_pop = NULL,
                              ln_sigmaDAA_pop = NULL,
                              ObsCatchAA_pop_SE = NULL,
                              ObsDiscardAA_pop_SE = NULL,
                              CatchAA_pop_Type = "spltRaggS",
                              DiscardAA_pop_Type = "spltRaggS",
                              CatchAA_pop_LikeType = "lognormal",
                              DiscardAA_pop_LikeType = "lognormal",
                              CatchAA_pop_sigma_form = "none",
                              DiscardAA_pop_sigma_form = "none",
                              CatchAA_pop_seas_Type = 0,
                              DiscardAA_pop_seas_Type = 0,
                              AgeObsCorr_catch_pop = "iid",
                              AgeObsCorr_discard_pop = "iid",
                              trans_rho_catch_pop = NULL,
                              trans_rho_catch_pop_year = NULL,
                              trans_rho_catch_pop_us = NULL,
                              trans_rho_discard_pop = NULL,
                              trans_rho_discard_pop_year = NULL,
                              trans_rho_discard_pop_us = NULL,
                              catch_units = array(1, dim = c(sim_list$n_fish_fleets)),
                              init_F_val = array(0, dim = c(sim_list$n_regions, sim_list$n_seas, sim_list$n_fish_fleets)),
                              Fmort_input = array(0.1, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims)),
                              fish_sel_input,
                              fish_q_input = array(1, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ObsFishIdx_SE = array(0.2, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
                              ObsFishIdx_pop_SE = array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
                              fish_idx_type = array(1, dim = c(sim_list$n_regions, sim_list$n_fish_fleets)),
                              fish_idx_ages = NULL,
                              FishIdx_LikeType = rep(0, sim_list$n_fish_fleets),
                              sigmaFishIdx_form = "fix",
                              ln_sigmaFishIdx = NULL,
                              sigmaFishIdx_pop_form = "fix",
                              ln_sigmaFishIdx_pop = NULL,
                              Catch_seas_Type = NULL,
                              Catch_pop_seas_Type = NULL,
                              FishIdx_seas_Type = NULL,
                              FishIdx_pop_seas_Type = NULL,
                              FishAgeComps_seas_Type = NULL,
                              Discard_seas_Type = NULL,
                              Discard_pop_seas_Type = NULL,
                              FishLenComps_seas_Type = NULL,
                              FishAgeComps_pop_seas_Type = NULL,
                              FishLenComps_pop_seas_Type = NULL,
                              FishAgeComps_discard_seas_Type = NULL,
                              FishLenComps_discard_seas_Type = NULL,
                              FishAgeComps_discard_pop_seas_Type = NULL,
                              FishLenComps_discard_pop_seas_Type = NULL,
                              seas_agg_slot = NULL,
                              FishIdx_Cov = NULL,
                              UseFishIdx = NULL,
                              FishIdx_CV = NULL,
                              FishIdx_Corr = NULL,

                              # Conditional age-at-length. Off unless an ISS array is supplied; the
                              # thetas default to log(1) and are only read by the Dirichlet-multinomial
                              comp_fish_caal_like = rep(999, sim_list$n_fish_fleets),
                              ISS_Fish_caal = NULL,
                              ln_Fish_caal_theta = NULL,
                              ln_Fish_caal_theta_agg = NULL,
                              Fish_caal_Type = array(999, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Retained age compositions
                              comp_fishage_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishAgeComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishAge_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishAge_theta_agg = rep(log(1), sim_list$n_fish_fleets),
                              FishAge_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
                              FishAge_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishAgeComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Retained length compositions
                              comp_fishlen_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishLenComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishLen_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishLen_theta_agg = rep(log(1), sim_list$n_fish_fleets),
                              FishLen_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
                              FishLen_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishLenComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Retained age compositions (population-specific)
                              comp_fishage_pop_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishAgeComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishAge_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishAge_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishAge_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishAge_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishAgeComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Retained length compositions (population-specific)
                              comp_fishlen_pop_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishLenComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishLen_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishLen_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishLen_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishLen_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishLenComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Length compositions selected at length
                              FishLenComps_sel = rep("age", sim_list$n_fish_fleets),
                              fish_sel_l_input = NULL,
                              ret_sel_l_input = NULL,

                              # Retention and discards
                              ret_sel_input = array(1, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              dmr_input = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims)),
                              discard_units = array(3, dim = c(sim_list$n_fish_fleets)),
                              ln_sigmaD = array(log(0.02), dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),
                              ln_sigmaD_pop = array(log(0.02), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets)),

                              # Discard age compositions (non-population specific)
                              comp_fishage_discard_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishAgeComps_discard = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishAge_discard_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishAge_discard_theta_agg = rep(log(1), sim_list$n_fish_fleets),
                              FishAge_discard_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishAge_discard_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
                              FishAgeComps_discard_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Discard length compositions (non-population specific)
                              comp_fishlen_discard_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishLenComps_discard = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishLen_discard_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishLen_discard_theta_agg = rep(log(1), sim_list$n_fish_fleets),
                              FishLen_discard_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishLen_discard_corr_pars_agg = rep(0.01, sim_list$n_fish_fleets),
                              FishLenComps_discard_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Discard age compositions (population specific)
                              comp_fishage_discard_pop_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishAgeComps_discard_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishAge_discard_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishAge_discard_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishAge_discard_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishAge_discard_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishAgeComps_discard_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets)),

                              # Discard length compositions (population specific)
                              comp_fishlen_discard_pop_like = rep(0, sim_list$n_fish_fleets),
                              ISS_FishLenComps_discard_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)),
                              ln_FishLen_discard_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets)),
                              ln_FishLen_discard_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishLen_discard_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets, 2)),
                              FishLen_discard_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_fish_fleets)),
                              FishLenComps_discard_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_fish_fleets))

                              ) {

  # Convert Options to Codes ------------------------------------------------
  # Convert character inputs to numeric codes
  # the composition likelihoods as the estimation model codes them, the miss0 forms dropping empty bins
  comp_like_codes <- list(Multinomial = 0, `Dirichlet-Multinomial` = 1,
                          `iid-Logistic-Normal` = 2, `1d-Logistic-Normal` = 3, `2d-Logistic-Normal` = 4,
                          `iid-Logistic-Normal-miss0` = 5, `1d-Logistic-Normal-miss0` = 6, `2d-Logistic-Normal-miss0` = 7,
                          none = 999)
  catch_units <- convert_to_numeric(catch_units,  list(abd = 0, biom = 1))
  fish_idx_type <- convert_to_numeric(fish_idx_type, list(abd = 0, biom = 1, none = 999))
  FishIdx_LikeType <- convert_to_numeric(FishIdx_LikeType, list(lognormal = 0, normal = 1, mvn = 2))
  sigmaFishIdx_form <- convert_to_numeric(sigmaFishIdx_form, list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3))
  sigmaFishIdx_pop_form <- convert_to_numeric(sigmaFishIdx_pop_form, list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3))
  comp_fishage_like <- convert_to_numeric(comp_fishage_like, comp_like_codes)
  comp_fishlen_like <- convert_to_numeric(comp_fishlen_like, comp_like_codes)
  comp_fishage_pop_like <- convert_to_numeric(comp_fishage_pop_like, comp_like_codes)
  comp_fishlen_pop_like <- convert_to_numeric(comp_fishlen_pop_like, comp_like_codes)
  FishAgeComps_Type <- convert_to_numeric(FishAgeComps_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  FishLenComps_Type <- convert_to_numeric(FishLenComps_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  FishAgeComps_pop_Type <- convert_to_numeric(FishAgeComps_pop_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  FishLenComps_pop_Type <- convert_to_numeric(FishLenComps_pop_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  comp_fishage_discard_like <- convert_to_numeric(comp_fishage_discard_like, comp_like_codes)
  comp_fishlen_discard_like <- convert_to_numeric(comp_fishlen_discard_like, comp_like_codes)
  FishAgeComps_discard_Type <- convert_to_numeric(FishAgeComps_discard_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  FishLenComps_discard_Type <- convert_to_numeric(FishLenComps_discard_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  comp_fishage_discard_pop_like <- convert_to_numeric(comp_fishage_discard_pop_like, comp_like_codes)
  comp_fishlen_discard_pop_like <- convert_to_numeric(comp_fishlen_discard_pop_like, comp_like_codes)
  FishAgeComps_discard_pop_Type <- convert_to_numeric(FishAgeComps_discard_pop_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  FishLenComps_discard_pop_Type <- convert_to_numeric(FishLenComps_discard_pop_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  discard_units <- convert_to_numeric(discard_units, list(abd = 0, biom = 1, abd_frac = 2, biom_frac = 3))
  FishLenComps_sel <- convert_to_name(FishLenComps_sel, c(age = 0, length = 1), "FishLenComps_sel") # name or code

  # Input Validation --------------------------------------------------------
  # a 2d logistic normal correlates bins across sexes, so it needs the composition joint by sex
  check_sim_2d_comp(comp_fishage_like, FishAgeComps_Type, "comp_fishage_like", "FishAgeComps_Type")
  check_sim_2d_comp(comp_fishlen_like, FishLenComps_Type, "comp_fishlen_like", "FishLenComps_Type")
  check_sim_2d_comp(comp_fishage_pop_like, FishAgeComps_pop_Type, "comp_fishage_pop_like", "FishAgeComps_pop_Type")
  check_sim_2d_comp(comp_fishlen_pop_like, FishLenComps_pop_Type, "comp_fishlen_pop_like", "FishLenComps_pop_Type")
  check_sim_2d_comp(comp_fishage_discard_like, FishAgeComps_discard_Type, "comp_fishage_discard_like", "FishAgeComps_discard_Type")
  check_sim_2d_comp(comp_fishlen_discard_like, FishLenComps_discard_Type, "comp_fishlen_discard_like", "FishLenComps_discard_Type")
  check_sim_2d_comp(comp_fishage_discard_pop_like, FishAgeComps_discard_pop_Type, "comp_fishage_discard_pop_like", "FishAgeComps_discard_pop_Type")
  check_sim_2d_comp(comp_fishlen_discard_pop_like, FishLenComps_discard_pop_Type, "comp_fishlen_discard_pop_like", "FishLenComps_discard_pop_Type")

  # Validate dimensions of all input parameters
  check_sim_dimensions(
    ln_sigmaC,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_sigmaC"
  )
  check_sim_dimensions(
    ln_sigmaC_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_pop = sim_list$n_pop,
    what = "ln_sigmaC_pop"
  )
  check_sim_dimensions(
    Fmort_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "Fmort_input"
  )
  check_sim_dimensions(
    fish_sel_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_pop = sim_list$n_pop,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "fish_sel_input"
  )
  check_sim_dimensions(
    fish_q_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "fish_q_input"
  )
  check_sim_dimensions(
    ObsFishIdx_SE,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ObsFishIdx_SE"
  )
  check_sim_dimensions(
    ObsFishIdx_pop_SE,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ObsFishIdx_pop_SE"
  )
  check_sim_dimensions(FishIdx_LikeType, n_fish_fleets = sim_list$n_fish_fleets, what = "FishIdx_LikeType")

  # Multivariate normal index fleets draw from the supplied covariance rather than
  # the SE array, so the covariance is validated and factor-decomposed once here.
  fish_idx_cv <- parse_idx_cv_corr(FishIdx_CV, FishIdx_Corr, FishIdx_LikeType, sim_list$n_fish_fleets, "FishIdx")
  fish_idx_mvn <- NULL
  if(any(FishIdx_LikeType == 2)) fish_idx_mvn <- vector("list", sim_list$n_fish_fleets)

  # a fleet with a cv does not need a covariance
  cov_like <- FishIdx_LikeType
  for(f in seq_len(sim_list$n_fish_fleets)) {
    has_cov <- length(FishIdx_Cov) >= f && !is.null(FishIdx_Cov[[f]])
    if(!is.na(fish_idx_cv$cv[f]) && !has_cov) cov_like[f] <- 0
  } # end f loop

  if(any(cov_like == 2)) {
    if(is.null(UseFishIdx)) stop("UseFishIdx must be supplied when any FishIdx_LikeType is mvn, to position each observation in the covariance.")
    if(length(dim(UseFishIdx)) != 4 || any(dim(UseFishIdx)[c(1,3,4)] != c(sim_list$n_regions, sim_list$n_seas, sim_list$n_fish_fleets)) || dim(UseFishIdx)[2] > sim_list$n_yrs) {
      stop("UseFishIdx must be an n_regions x (at most n_yrs) x n_seas x n_fish_fleets array.")
    }
    fish_idx_mvn <- build_idx_factor(FishIdx_Cov, cov_like, UseFishIdx, sim_list$n_fish_fleets, "FishIdx_Cov")
  }

  # Validate fishery age composition parameters
  check_sim_dimensions(comp_fishage_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishage_like")
  check_sim_dimensions(
    ISS_FishAgeComps,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishAgeComps"
  )
  check_sim_dimensions(
    ln_FishAge_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_theta"
  )
  check_sim_dimensions(ln_FishAge_theta_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "ln_FishAge_theta_agg")
  check_sim_dimensions(FishAge_corr_pars_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "FishAge_corr_pars_agg")
  check_sim_dimensions(
    FishAge_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_corr_pars"
  )
  check_sim_dimensions(
    FishAgeComps_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAgeComps_Type"
  )
  check_sim_dimensions(comp_fishage_pop_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishage_pop_like")
  check_sim_dimensions(
    ISS_FishAgeComps_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishAgeComps_pop"
  )
  check_sim_dimensions(
    ln_FishAge_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_pop_theta"
  )
  check_sim_dimensions(
    ln_FishAge_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_pop_theta_agg"
  )
  check_sim_dimensions(
    FishAge_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    FishAge_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_pop_corr_pars"
  )
  check_sim_dimensions(
    FishAgeComps_pop_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAgeComps_pop_Type"
  )


  # Validate fishery length composition parameters
  check_sim_dimensions(comp_fishlen_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishlen_like")
  check_sim_dimensions(
    ISS_FishLenComps,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishLenComps"
  )
  check_sim_dimensions(
    ln_FishLen_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_theta"
  )
  check_sim_dimensions(ln_FishLen_theta_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "ln_FishLen_theta_agg")
  check_sim_dimensions(FishLen_corr_pars_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "FishLen_corr_pars_agg")
  check_sim_dimensions(
    FishLen_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_corr_pars"
  )
  check_sim_dimensions(
    FishLenComps_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLenComps_Type"
  )
  check_sim_dimensions(comp_fishlen_pop_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishlen_pop_like")
  check_sim_dimensions(
    ISS_FishLenComps_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishLenComps_pop"
  )
  check_sim_dimensions(
    ln_FishLen_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_pop_theta"
  )
  check_sim_dimensions(
    ln_FishLen_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_pop_theta_agg"
  )
  check_sim_dimensions(
    FishLen_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    FishLen_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_pop_corr_pars"
  )
  check_sim_dimensions(
    FishLenComps_pop_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLenComps_pop_Type"
  )


  # Validate retention and discard inputs
  check_sim_dimensions(
    ret_sel_input,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ret_sel_input"
  )

  # selectivity at length checks
  if(length(FishLenComps_sel) != sim_list$n_fish_fleets || !all(FishLenComps_sel %in% c("age", "length"))) stop("FishLenComps_sel must be one of age or length for each fishery fleet")
  fish_sel_l_dim <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)
  if(any(FishLenComps_sel == "length") && is.null(fish_sel_l_input)) stop("FishLenComps_sel = 'length' selects the length compositions at length, so fish_sel_l_input must be supplied")
  if(!is.null(fish_sel_l_input) && !identical(as.numeric(dim(fish_sel_l_input)), as.numeric(fish_sel_l_dim))) stop("fish_sel_l_input must be n_regions x n_yrs x n_lens x n_sexes x n_fish_fleets x n_sims")
  if(!is.null(ret_sel_l_input) && !identical(as.numeric(dim(ret_sel_l_input)), as.numeric(fish_sel_l_dim))) stop("ret_sel_l_input must be n_regions x n_yrs x n_lens x n_sexes x n_fish_fleets x n_sims")

  # index age checks
  if(!is.null(fish_idx_ages) && (!identical(as.numeric(dim(fish_idx_ages)), as.numeric(c(sim_list$n_ages, sim_list$n_fish_fleets))) || !all(fish_idx_ages %in% c(0, 1)))) {
    stop("fish_idx_ages must be a 0/1 array n_ages x n_fish_fleets, 1 for the ages each fleet's index counts")
  }

  check_sim_dimensions(
    dmr_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "dmr_input"
  )
  check_sim_dimensions(
    ln_sigmaD,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_sigmaD"
  )
  check_sim_dimensions(
    ln_sigmaD_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_sigmaD_pop"
  )

  # Validate discard age composition parameters
  check_sim_dimensions(comp_fishage_discard_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishage_discard_like")
  check_sim_dimensions(
    ISS_FishAgeComps_discard,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishAgeComps_discard"
  )
  check_sim_dimensions(
    ln_FishAge_discard_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_discard_theta"
  )
  check_sim_dimensions(ln_FishAge_discard_theta_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "ln_FishAge_discard_theta_agg")
  check_sim_dimensions(FishAge_discard_corr_pars_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "FishAge_discard_corr_pars_agg")
  check_sim_dimensions(
    FishAge_discard_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_discard_corr_pars"
  )
  check_sim_dimensions(
    FishAgeComps_discard_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAgeComps_discard_Type"
  )

  # Validate discard length composition parameters
  check_sim_dimensions(comp_fishlen_discard_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishlen_discard_like")
  check_sim_dimensions(
    ISS_FishLenComps_discard,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishLenComps_discard"
  )
  check_sim_dimensions(
    ln_FishLen_discard_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_discard_theta"
  )
  check_sim_dimensions(ln_FishLen_discard_theta_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "ln_FishLen_discard_theta_agg")
  check_sim_dimensions(FishLen_discard_corr_pars_agg, n_fish_fleets = sim_list$n_fish_fleets, what = "FishLen_discard_corr_pars_agg")
  check_sim_dimensions(
    FishLen_discard_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_discard_corr_pars"
  )
  check_sim_dimensions(
    FishLenComps_discard_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLenComps_discard_Type"
  )

  # Validate population-specific discard age composition parameters
  check_sim_dimensions(comp_fishage_discard_pop_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishage_discard_pop_like")
  check_sim_dimensions(
    ISS_FishAgeComps_discard_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishAgeComps_discard_pop"
  )
  check_sim_dimensions(
    ln_FishAge_discard_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_discard_pop_theta"
  )
  check_sim_dimensions(
    ln_FishAge_discard_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishAge_discard_pop_theta_agg"
  )
  check_sim_dimensions(
    FishAge_discard_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_discard_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    FishAge_discard_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAge_discard_pop_corr_pars"
  )
  check_sim_dimensions(
    FishAgeComps_discard_pop_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishAgeComps_discard_pop_Type"
  )

  # Validate population-specific discard length composition parameters
  check_sim_dimensions(comp_fishlen_discard_pop_like, n_fish_fleets = sim_list$n_fish_fleets, what = "comp_fishlen_discard_pop_like")
  check_sim_dimensions(
    ISS_FishLenComps_discard_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_FishLenComps_discard_pop"
  )
  check_sim_dimensions(
    ln_FishLen_discard_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_discard_pop_theta"
  )
  check_sim_dimensions(
    ln_FishLen_discard_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "ln_FishLen_discard_pop_theta_agg"
  )
  check_sim_dimensions(
    FishLen_discard_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_discard_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    FishLen_discard_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLen_discard_pop_corr_pars"
  )
  check_sim_dimensions(
    FishLenComps_discard_pop_Type,
    n_years = sim_list$n_yrs,
    n_fish_fleets = sim_list$n_fish_fleets,
    what = "FishLenComps_discard_pop_Type"
  )

  # Populate Simulation List ------------------------------------------------
  # output variables into list
  sim_list$Fmort <- Fmort_input # input fishing mortality pattern
  sim_list$catch_units <- catch_units # catch units
  sim_list$ln_sigmaC <- ln_sigmaC # Observation sd for catch
  sim_list$ln_sigmaC_pop <- ln_sigmaC_pop
  aa_use_dim <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages,
                  sim_list$n_sexes, sim_list$n_fish_fleets)
  aa_sigma_dim <- c(sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets)
  for(data_name in c("ln_sigmaCAA", "ln_sigmaDAA")) {
    check_at_age_shape(get(data_name), aa_sigma_dim, data_name)
  } # end data_name loop
  for(data_name in c("UseCatchAA", "UseDiscardAA")) {
    check_at_age_shape(get(data_name), aa_use_dim, data_name)
  } # end data_name loop
  sim_list$ln_sigmaCAA <- ln_sigmaCAA
  sim_list$ln_sigmaDAA <- ln_sigmaDAA
  sim_list$UseCatchAA <- UseCatchAA
  sim_list$UseDiscardAA <- UseDiscardAA
  # a conditioned model built before these settings existed passes them through
  # as NULL, which means the default rather than an error
  or_default <- function(x, default) if(is.null(x)) default else x

  # the population-specific data sources have a leading population dim and nothing drawn by default
  aa_pop_use_dim <- c(sim_list$n_pop, aa_use_dim)
  aa_pop_sigma_dim <- c(sim_list$n_pop, aa_sigma_dim)
  sim_list$UseCatchAA_pop <- or_default(UseCatchAA_pop, array(0, dim = aa_pop_use_dim))
  sim_list$UseDiscardAA_pop <- or_default(UseDiscardAA_pop, array(0, dim = aa_pop_use_dim))
  sim_list$ln_sigmaCAA_pop <- or_default(ln_sigmaCAA_pop, array(log(0.2), dim = aa_pop_sigma_dim))
  sim_list$ln_sigmaDAA_pop <- or_default(ln_sigmaDAA_pop, array(log(0.2), dim = aa_pop_sigma_dim))
  for(data_name in c("UseCatchAA_pop", "UseDiscardAA_pop")) {
    check_at_age_shape(sim_list[[data_name]], aa_pop_use_dim, data_name)
  } # end data_name loop
  for(data_name in c("ln_sigmaCAA_pop", "ln_sigmaDAA_pop")) {
    check_at_age_shape(sim_list[[data_name]], aa_pop_sigma_dim, data_name)
  } # end data_name loop

  for(data_name in c("CatchAA", "DiscardAA", "CatchAA_pop", "DiscardAA_pop")) {
    se <- get(paste0("Obs", data_name, "_SE"))
    check_at_age_shape(se, if(grepl("_pop$", data_name)) aa_pop_use_dim else aa_use_dim, paste0("Obs", data_name, "_SE"))
    use_dim <- dim(sim_list[[paste0("Use", data_name)]])
    if(is.null(se) && !is.null(use_dim)) {
      sim_list[[paste0("Obs", data_name, "_SE")]] <- array(0, dim = use_dim)
    } else {
      sim_list[[paste0("Obs", data_name, "_SE")]] <- se
    }
    # a year total is drawn once a year from every season summed
    sim_list[[paste0(data_name, "_seas_Type")]] <- parse_seas_agg_spec(get(paste0(data_name, "_seas_Type")), paste0(data_name, "_seas_Type"), sim_list$n_fish_fleets)
    sim_list[[paste0(data_name, "_Type")]] <- at_age_type_matrix(or_default(get(paste0(data_name, "_Type")), "spltRaggS"),
                                                          sim_list$n_fish_fleets, sim_list$n_yrs,
                                                          paste0(data_name, "_Type"))
    sim_list[[paste0(data_name, "_LikeType")]] <- rep_len(convert_to_numeric(or_default(get(paste0(data_name, "_LikeType")), "lognormal"),
                                                                      list(lognormal = 0, normal = 1)), sim_list$n_fish_fleets)
    sim_list[[paste0(data_name, "_sigma_form")]] <- rep_len(convert_to_numeric(or_default(get(paste0(data_name, "_sigma_form")), "none"),
                                                                        list(none = 0, data = 1, est_additive = 2, est_quadrature = 3)),
                                                     sim_list$n_fish_fleets)
  } # end data_name loop
  sim_list$use_catch_aa <- use_catch_aa
  sim_list$use_discard_aa <- use_discard_aa
  sim_list <- sim_at_age_corr_setup(sim_list, "catch", AgeObsCorr_catch, trans_rho_catch, trans_rho_catch_year, trans_rho_catch_us, sim_list$n_fish_fleets)
  sim_list <- sim_at_age_corr_setup(sim_list, "discard", AgeObsCorr_discard, trans_rho_discard, trans_rho_discard_year, trans_rho_discard_us, sim_list$n_fish_fleets)
  sim_list <- sim_at_age_corr_setup(sim_list, "catch_pop", AgeObsCorr_catch_pop, trans_rho_catch_pop, trans_rho_catch_pop_year, trans_rho_catch_pop_us,
                                    sim_list$n_fish_fleets, pop = TRUE)
  sim_list <- sim_at_age_corr_setup(sim_list, "discard_pop", AgeObsCorr_discard_pop, trans_rho_discard_pop, trans_rho_discard_pop_year, trans_rho_discard_pop_us,
                                    sim_list$n_fish_fleets, pop = TRUE)
  sim_list$init_F <- init_F_val # initial F value
  sim_list$fish_sel <- fish_sel_input # fishery selectivity
  sim_list$fish_q <- fish_q_input # fishery catchability
  sim_list$ObsFishIdx_SE <- ObsFishIdx_SE # fishery index SE
  sim_list$ObsFishIdx_pop_SE <- ObsFishIdx_pop_SE # fishery index SE pop-specific
  sim_list$fish_idx_type <- fish_idx_type # fishery index type
  # ages in the index total
  if(is.null(fish_idx_ages)) {
    sim_list$fish_idx_ages <- array(1, dim = c(sim_list$n_ages, sim_list$n_fish_fleets))
  } else {
    sim_list$fish_idx_ages <- fish_idx_ages
  }
  sim_list$FishIdx_LikeType <- FishIdx_LikeType # fishery index error structure
  sim_list <- store_idx_sigma(sim_list, "FishIdx", sigmaFishIdx_form, ln_sigmaFishIdx, sim_list$n_fish_fleets) # estimated part of the index sd
  sim_list <- store_idx_sigma(sim_list, "FishIdx_pop", sigmaFishIdx_pop_form, ln_sigmaFishIdx_pop, sim_list$n_fish_fleets)
  if(!is.null(fish_idx_mvn)) {
    sim_list$fish_idx_mvn <- fish_idx_mvn # factor parameters for mvn index fleets
    sim_list$FishIdx_CV <- fish_idx_cv$cv # sd relative to the true index, NA for fleets that use their covariance alone
    sim_list$FishIdx_Corr <- fish_idx_cv$corr
    sim_list$fish_idx_u <- matrix(NA, sim_list$n_fish_fleets, sim_list$n_sims) # shared factor draw, filled per fleet and replicate
  }

  # Fishery age compositions
  sim_list$comp_fishage_like <- comp_fishage_like
  sim_list$ISS_FishAgeComps <- ISS_FishAgeComps
  sim_list$ln_FishAge_theta <- ln_FishAge_theta
  sim_list$ln_FishAge_theta_agg <- ln_FishAge_theta_agg
  sim_list$FishAge_corr_pars_agg <- FishAge_corr_pars_agg
  sim_list$FishAge_corr_pars <- FishAge_corr_pars
  sim_list$FishAgeComps_Type <- FishAgeComps_Type

  # Fishery conditional age-at-length
  comp_fish_caal_like <- convert_to_numeric(comp_fish_caal_like, list(Multinomial = 0, `Dirichlet-Multinomial` = 1, none = 999))
  Fish_caal_Type <- convert_to_numeric(Fish_caal_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  if(is.null(ln_Fish_caal_theta)) ln_Fish_caal_theta <- array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_fish_fleets))
  if(is.null(ln_Fish_caal_theta_agg)) ln_Fish_caal_theta_agg <- rep(log(1), sim_list$n_fish_fleets)
  sim_list$do_fish_caal <- !is.null(ISS_Fish_caal) && any(comp_fish_caal_like != 999)
  if(sim_list$do_fish_caal) {
    if(is.null(sim_list$n_lens)) stop("ISS_Fish_caal was supplied, but the simulation has no length bins (n_lens is NULL)")
    n_caal_lens <- if(is.null(sim_list$n_caal_lens)) sim_list$n_lens else sim_list$n_caal_lens # age-at-length rows
    if(length(dim(ISS_Fish_caal)) != 7 || !all(dim(ISS_Fish_caal) == c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, n_caal_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))) {
      stop("Dimensions of ISS_Fish_caal are not correct. Should be n_regions, n_years, n_seas, n_caal_lens, n_sexes, n_fish_fleets, and n_sims")
    }
  }
  sim_list$comp_fish_caal_like <- comp_fish_caal_like
  sim_list$ISS_Fish_caal <- ISS_Fish_caal
  sim_list$ln_Fish_caal_theta <- ln_Fish_caal_theta
  sim_list$ln_Fish_caal_theta_agg <- ln_Fish_caal_theta_agg
  sim_list$Fish_caal_Type <- Fish_caal_Type

  # Fishery length compositions
  sim_list$comp_fishlen_like <- comp_fishlen_like
  sim_list$ISS_FishLenComps <- ISS_FishLenComps
  sim_list$ln_FishLen_theta <- ln_FishLen_theta
  sim_list$ln_FishLen_theta_agg <- ln_FishLen_theta_agg
  sim_list$FishLen_corr_pars_agg <- FishLen_corr_pars_agg
  sim_list$FishLen_corr_pars <- FishLen_corr_pars
  sim_list$FishLenComps_Type <- FishLenComps_Type

  # Population-specific stuff
  sim_list$comp_fishage_pop_like <- comp_fishage_pop_like
  sim_list$ISS_FishAgeComps_pop <- ISS_FishAgeComps_pop
  sim_list$ln_FishAge_pop_theta <- ln_FishAge_pop_theta
  sim_list$ln_FishAge_pop_theta_agg <- ln_FishAge_pop_theta_agg
  sim_list$FishAge_pop_corr_pars <- FishAge_pop_corr_pars
  sim_list$FishAge_pop_corr_pars_agg <- FishAge_pop_corr_pars_agg
  sim_list$FishAgeComps_pop_Type <- FishAgeComps_pop_Type

  sim_list$comp_fishlen_pop_like <- comp_fishlen_pop_like
  sim_list$ISS_FishLenComps_pop <- ISS_FishLenComps_pop
  sim_list$ln_FishLen_pop_theta <- ln_FishLen_pop_theta
  sim_list$ln_FishLen_pop_theta_agg <- ln_FishLen_pop_theta_agg
  sim_list$FishLen_pop_corr_pars <- FishLen_pop_corr_pars
  sim_list$FishLen_pop_corr_pars_agg <- FishLen_pop_corr_pars_agg
  sim_list$FishLenComps_pop_Type <- FishLenComps_pop_Type

  # Length compositions selected at length
  sim_list$fish_len_comp_sel <- as.numeric(FishLenComps_sel == "length") # 1 where the length comps select at length
  sim_list$fish_sel_l <- fish_sel_l_input
  sim_list$ret_sel_l <- ret_sel_l_input # NULL keeps retention at age

  # Retention and discards
  sim_list$ret_sel <- ret_sel_input
  sim_list$dmr <- dmr_input
  sim_list$discard_units <- discard_units
  sim_list$ln_sigmaD <- ln_sigmaD
  sim_list$ln_sigmaD_pop <- ln_sigmaD_pop

  # Discard age compositions
  sim_list$comp_fishage_discard_like <- comp_fishage_discard_like
  sim_list$ISS_FishAgeComps_discard <- ISS_FishAgeComps_discard
  sim_list$ln_FishAge_discard_theta <- ln_FishAge_discard_theta
  sim_list$ln_FishAge_discard_theta_agg <- ln_FishAge_discard_theta_agg
  sim_list$FishAge_discard_corr_pars <- FishAge_discard_corr_pars
  sim_list$FishAge_discard_corr_pars_agg <- FishAge_discard_corr_pars_agg
  sim_list$FishAgeComps_discard_Type <- FishAgeComps_discard_Type

  # Discard length compositions
  sim_list$comp_fishlen_discard_like <- comp_fishlen_discard_like
  sim_list$ISS_FishLenComps_discard <- ISS_FishLenComps_discard
  sim_list$ln_FishLen_discard_theta <- ln_FishLen_discard_theta
  sim_list$ln_FishLen_discard_theta_agg <- ln_FishLen_discard_theta_agg
  sim_list$FishLen_discard_corr_pars <- FishLen_discard_corr_pars
  sim_list$FishLen_discard_corr_pars_agg <- FishLen_discard_corr_pars_agg
  sim_list$FishLenComps_discard_Type <- FishLenComps_discard_Type

  # Discard age compositions (population specific)
  sim_list$comp_fishage_discard_pop_like <- comp_fishage_discard_pop_like
  sim_list$ISS_FishAgeComps_discard_pop <- ISS_FishAgeComps_discard_pop
  sim_list$ln_FishAge_discard_pop_theta <- ln_FishAge_discard_pop_theta
  sim_list$ln_FishAge_discard_pop_theta_agg <- ln_FishAge_discard_pop_theta_agg
  sim_list$FishAge_discard_pop_corr_pars <- FishAge_discard_pop_corr_pars
  sim_list$FishAge_discard_pop_corr_pars_agg <- FishAge_discard_pop_corr_pars_agg
  sim_list$FishAgeComps_discard_pop_Type <- FishAgeComps_discard_pop_Type

  # Discard length compositions (population specific)
  sim_list$comp_fishlen_discard_pop_like <- comp_fishlen_discard_pop_like
  sim_list$ISS_FishLenComps_discard_pop <- ISS_FishLenComps_discard_pop
  sim_list$ln_FishLen_discard_pop_theta <- ln_FishLen_discard_pop_theta
  sim_list$ln_FishLen_discard_pop_theta_agg <- ln_FishLen_discard_pop_theta_agg
  sim_list$FishLen_discard_pop_corr_pars <- FishLen_discard_pop_corr_pars
  sim_list$FishLen_discard_pop_corr_pars_agg <- FishLen_discard_pop_corr_pars_agg
  sim_list$FishLenComps_discard_pop_Type <- FishLenComps_discard_pop_Type

  # whether a data source reports once a season or once a year, and the season an annual total lands in
  n_fish <- sim_list$n_fish_fleets
  sim_list$Catch_seas_Type <- parse_seas_agg_spec(Catch_seas_Type, "Catch_seas_Type", n_fish)
  sim_list$Catch_pop_seas_Type <- parse_seas_agg_spec(Catch_pop_seas_Type, "Catch_pop_seas_Type", n_fish)
  sim_list$FishIdx_seas_Type <- parse_seas_agg_spec(FishIdx_seas_Type, "FishIdx_seas_Type", n_fish)
  sim_list$FishIdx_pop_seas_Type <- parse_seas_agg_spec(FishIdx_pop_seas_Type, "FishIdx_pop_seas_Type", n_fish)
  sim_list$FishAgeComps_seas_Type <- parse_seas_agg_spec(FishAgeComps_seas_Type, "FishAgeComps_seas_Type", n_fish)
  sim_list$Discard_seas_Type <- parse_seas_agg_spec(Discard_seas_Type, "Discard_seas_Type", n_fish)
  sim_list$Discard_pop_seas_Type <- parse_seas_agg_spec(Discard_pop_seas_Type, "Discard_pop_seas_Type", n_fish)
  sim_list$FishLenComps_seas_Type <- parse_seas_agg_spec(FishLenComps_seas_Type, "FishLenComps_seas_Type", n_fish)
  sim_list$FishAgeComps_pop_seas_Type <- parse_seas_agg_spec(FishAgeComps_pop_seas_Type, "FishAgeComps_pop_seas_Type", n_fish)
  sim_list$FishLenComps_pop_seas_Type <- parse_seas_agg_spec(FishLenComps_pop_seas_Type, "FishLenComps_pop_seas_Type", n_fish)
  sim_list$FishAgeComps_discard_seas_Type <- parse_seas_agg_spec(FishAgeComps_discard_seas_Type, "FishAgeComps_discard_seas_Type", n_fish)
  sim_list$FishLenComps_discard_seas_Type <- parse_seas_agg_spec(FishLenComps_discard_seas_Type, "FishLenComps_discard_seas_Type", n_fish)
  sim_list$FishAgeComps_discard_pop_seas_Type <- parse_seas_agg_spec(FishAgeComps_discard_pop_seas_Type, "FishAgeComps_discard_pop_seas_Type", n_fish)
  sim_list$FishLenComps_discard_pop_seas_Type <- parse_seas_agg_spec(FishLenComps_discard_pop_seas_Type, "FishLenComps_discard_pop_seas_Type", n_fish)
  sim_list <- store_seas_agg_slot(sim_list, seas_agg_slot, n_fish)

  # an mvn index is one draw over a covariance the season layout defines, so it cannot be collapsed
  if(any(sim_list$FishIdx_seas_Type == 1 & FishIdx_LikeType == 2)) {
    stop("FishIdx_seas_Type is 'aggSeas' for a fleet whose FishIdx_LikeType is 'mvn'. A multivariate ",
         "normal index is drawn once over a covariance built from the observed cells, so its seasons ",
         "cannot be summed after the draw. Use a lognormal or normal index for an annual total.")
  }

  return(sim_list)

} # end function

#' Set up survey inputs for the operating model
#'
#' Sets up survey selectivity, catchability and timing, and how survey indices and
#' compositions are simulated in the operating model. Most data sources have a
#' population-specific counterpart (\code{_pop}), drawn from each population's own
#' numbers. Call after \code{\link{Setup_Sim_Dim}}.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#' @param srv_sel_input Survey selectivity at age \code{[n_pop x n_regions x n_yrs x n_seas
#'   x n_ages x n_sexes x n_srv_fleets x n_sims]} (required).
#' @param ObsSrvIdx_SE Observation error for the survey index \code{[n_regions x n_yrs x
#'   n_seas x n_srv_fleets]} (default = \code{0.2}).
#' @param ln_sigmaSrvIdxAA Observation error for the survey index at age, log scale
#'   \code{[n_obs_ages x n_sexes x n_srv_fleets]} (default = \code{log(0.2)}). The sex
#'   dimension is required.
#' @param UseSrvIdxAA Indicator for whether the survey index at age is simulated
#'   \code{[n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x n_srv_fleets]}
#'   (default = \code{0}). The index at age is read through \code{AgeingError_srv_input}
#'   onto the observed ages. A data source summed over sexes has its flag in the first
#'   sex.
#' @param ObsSrvIdxAA_SE Reported standard errors for the survey index at age, dimensioned
#'   as \code{UseSrvIdxAA} (default = \code{NULL}, zeros). Only read when
#'   \code{SrvIdxAA_sigma_form} uses the data.
#' @param SrvIdxAA_Type Which dimensions the survey index at age is reported by
#'   (default = \code{"spltRaggS"}). One value for all fleets, one per fleet, or year and
#'   fleet specifications such as \code{"spltRaggS_Year_1-20_Fleet_1"}. Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Summed over regions and sexes
#'     \item \code{"spltRaggS"} (\code{1}): Split by region, summed over sexes
#'     \item \code{"aggRspltS"} (\code{2}): Summed over regions, split by sex
#'     \item \code{"spltRspltS"} (\code{3}): Split by region and sex
#'   }
#'   A summed dimension is stored in its first region or sex.
#' @param SrvIdxAA_LikeType Error distribution for the survey index at age,
#'   \code{"lognormal"} (\code{0}) or \code{"normal"} (\code{1}), one value for all fleets
#'   or one per fleet (default = \code{"lognormal"}).
#' @param SrvIdxAA_sigma_form Where the observation error for the survey index at age
#'   comes from (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): \code{ln_sigmaSrvIdxAA} alone
#'     \item \code{"data"} (\code{1}): \code{ObsSrvIdxAA_SE} alone
#'     \item \code{"est_additive"} (\code{2}): The sum of both
#'     \item \code{"est_quadrature"} (\code{3}): Both, added in quadrature
#'   }
#' @param use_srv_idx_aa Indicator for whether each fleet's index at age is simulated
#'   \code{[n_srv_fleets]} (default = \code{0}).
#' @param AgeObsCorr_srv_idx Correlation of the index at age residuals, one value for all
#'   fleets or one per fleet, as in \code{\link{Setup_Mod_SrvIdx_and_Comps}}
#'   (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"} (\code{0}): Independent across ages
#'     \item \code{"1dar1"} (\code{1}): AR1 across ages
#'     \item \code{"us"} (\code{2}): Unstructured across ages
#'     \item \code{"2dar1"} (\code{3}): AR1 across ages and observed years
#'   }
#' @param trans_rho_srv_idx Correlation across ages for the index at age, unconstrained
#'   \code{[n_regions x n_sexes x n_srv_fleets]} (default = \code{NULL}, zero).
#' @param trans_rho_srv_idx_year Correlation across years for the index at age,
#'   unconstrained \code{[n_regions x n_sexes x n_srv_fleets]} (default = \code{NULL},
#'   zero).
#' @param trans_rho_srv_idx_us Unstructured correlation parameters for the index at age,
#'   one per pair of observed ages, unconstrained \code{[n_pairs x n_regions x n_sexes x
#'   n_srv_fleets]} (default = \code{NULL}, zero).
#' @param SrvIdxAA_seas_Type Whether the index at age is drawn each season or once a year,
#'   one value for all fleets or one per fleet (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Drawn each season
#'     \item \code{"aggSeas"} (\code{1}): Drawn once a year from all seasons summed, into
#'       the season its \code{UseSrvIdxAA} flags name
#'   }
#' @param UseSrvIdxAA_pop Indicator for whether the population-specific index at age is
#'   simulated \code{[n_pop x n_regions x n_yrs x n_seas x n_obs_ages x n_sexes x
#'   n_srv_fleets]} (default = \code{NULL}, none).
#' @param ln_sigmaSrvIdxAA_pop Observation error for the population-specific index at age,
#'   log scale \code{[n_pop x n_obs_ages x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, \code{log(0.2)}).
#' @param ObsSrvIdxAA_pop_SE Reported standard errors for the population-specific index at
#'   age, dimensioned as \code{UseSrvIdxAA_pop} (default = \code{NULL}, zeros).
#' @param SrvIdxAA_pop_Type Which dimensions the population-specific index at age is
#'   reported by, with the options of \code{SrvIdxAA_Type} (default = \code{"spltRaggS"}).
#' @param SrvIdxAA_pop_LikeType Error distribution for the population-specific index at
#'   age, with the options of \code{SrvIdxAA_LikeType} (default = \code{"lognormal"}).
#' @param SrvIdxAA_pop_sigma_form Where the observation error for the population-specific
#'   index at age comes from, with the options of \code{SrvIdxAA_sigma_form}
#'   (default = \code{"none"}).
#' @param SrvIdxAA_pop_seas_Type Whether the population-specific index at age is drawn
#'   each season or once a year, as \code{SrvIdxAA_seas_Type} (default = \code{0}).
#' @param AgeObsCorr_srv_idx_pop Correlation of the population-specific index at age
#'   residuals, with the options of \code{AgeObsCorr_srv_idx} (default = \code{"iid"}).
#' @param trans_rho_srv_idx_pop Correlation across ages for the population-specific index
#'   at age, unconstrained \code{[n_pop x n_regions x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, zero).
#' @param trans_rho_srv_idx_pop_year Correlation across years for the population-specific
#'   index at age, unconstrained \code{[n_pop x n_regions x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, zero).
#' @param trans_rho_srv_idx_pop_us Unstructured correlation parameters for the
#'   population-specific index at age, unconstrained \code{[n_pairs x n_pop x n_regions x
#'   n_sexes x n_srv_fleets]} (default = \code{NULL}, zero).
#' @param ObsSrvIdx_pop_SE Observation error for the population-specific survey index
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_srv_fleets]} (default = \code{0.2}).
#' @param srv_q_input Survey catchability \code{[n_regions x n_yrs x n_srv_fleets x
#'   n_sims]} (default = \code{1}).
#' @param t_srv Survey timing as a fraction of the season (of the year when
#'   \code{n_seas = 1}) \code{[n_regions x n_seas x n_srv_fleets]} (default = \code{1}).
#' @param srv_idx_type Survey index type \code{[n_srv_fleets]} (default = \code{1}).
#'   Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance index
#'     \item \code{"biom"} (\code{1}): Biomass index
#'     \item \code{"none"} (\code{999}): No index
#'   }
#' @param srv_idx_ages Ages counted in each fleet's index, a 0/1 array \code{[n_ages x
#'   n_srv_fleets]}, as \code{srv_idx_ages} in the estimation model
#'   (default = \code{NULL}, all ages).
#' @param SrvIdx_LikeType Error distribution for each fleet's index \code{[n_srv_fleets]}
#'   (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"lognormal"} (\code{0}): Lognormal
#'     \item \code{"normal"} (\code{1}): Normal
#'     \item \code{"mvn"} (\code{2}): Multivariate normal, drawn from \code{SrvIdx_Cov}
#'       instead of \code{ObsSrvIdx_SE} (see \code{\link{cov_to_factor}})
#'   }
#'   The population-specific index of an \code{"mvn"} fleet stays lognormal.
#' @param sigmaSrvIdx_form How the survey index sd combines \code{ObsSrvIdx_SE} with an
#'   estimated part, as \code{sigmaSrvIdx_spec} in \code{\link{Setup_Mod_SrvIdx_and_Comps}}
#'   (default = \code{"fix"}). Options:
#'   \itemize{
#'     \item \code{"fix"} (\code{0}): \code{ObsSrvIdx_SE} alone
#'     \item \code{"est_additive"} (\code{1}): \code{SE + sigma}
#'     \item \code{"est_quadrature"} (\code{2}): \code{sqrt(SE^2 + sigma^2)}
#'     \item \code{"est_replace"} (\code{3}): \code{sigma} alone
#'   }
#' @param ln_sigmaSrvIdx Estimated part of the survey index sd, log scale
#'   \code{[n_srv_fleets]} (default = \code{NULL}). Required when \code{sigmaSrvIdx_form}
#'   is not \code{"fix"}.
#' @param sigmaSrvIdx_pop_form How the population-specific survey index sd is formed, with
#'   the options of \code{sigmaSrvIdx_form} (default = \code{"fix"}).
#' @param ln_sigmaSrvIdx_pop Estimated part of the population-specific survey index sd, log
#'   scale \code{[n_srv_fleets]} (default = \code{NULL}).
#' @param SrvIdx_seas_Type Whether the survey index is drawn each season or once a year,
#'   one value for all fleets or one per fleet (default = \code{NULL}, \code{"spltSeas"}).
#'   Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Drawn each season
#'     \item \code{"aggSeas"} (\code{1}): Drawn once a year as the season total, into the
#'       season named in \code{seas_agg_slot}
#'   }
#'   Cannot be \code{"aggSeas"} for an \code{"mvn"} fleet. An estimation model fit to these
#'   data should flag the same season in its \code{Use} array and set the matching
#'   argument in \code{\link{Setup_Mod_SrvIdx_and_Comps}}.
#' @param SrvIdx_pop_seas_Type Whether the population-specific survey index is drawn each
#'   season or once a year, with the options of \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}).
#' @param SrvAgeComps_seas_Type Whether survey age compositions are drawn each season or
#'   once a year, with the options of \code{SrvIdx_seas_Type} (default = \code{NULL}). A
#'   year total is drawn from the numbers summed over the year.
#' @param SrvLenComps_seas_Type Whether survey length compositions are drawn each season or
#'   once a year, with the options of \code{SrvIdx_seas_Type} (default = \code{NULL}).
#' @param SrvAgeComps_pop_seas_Type Whether population-specific survey age compositions are
#'   drawn each season or once a year, with the options of \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}).
#' @param SrvLenComps_pop_seas_Type Whether population-specific survey length compositions
#'   are drawn each season or once a year, with the options of \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}).
#' @param seas_agg_slot Named list, by survey data source (\code{"SrvIdx"},
#'   \code{"SrvAgeComps_pop"}, and so on), of the season each fleet's year total is written
#'   into, each an integer matrix \code{[n_yrs x n_srv_fleets]} (default = \code{NULL},
#'   season 1). See \code{\link{Setup_Sim_Fishing}}.
#' @param SrvIdx_Cov List with one fixed covariance matrix per fleet, over that fleet's
#'   fitted index observations in the order they appear in \code{UseSrvIdx}
#'   (default = \code{NULL}). Required for \code{"mvn"} fleets.
#' @param UseSrvIdx Indicator array from the estimation model \code{[n_regions x n_yrs x
#'   n_seas x n_srv_fleets]}, used to place each simulated observation in
#'   \code{SrvIdx_Cov} (default = \code{NULL}). Required for \code{"mvn"} fleets. The year
#'   dimension may be shorter than \code{n_yrs}, in which case later years use the mean
#'   scale and loading.
#' @param SrvIdx_CV Coefficient of variation of each \code{"mvn"} fleet's index
#'   \code{[n_srv_fleets]}, \code{NA} for other fleets (default = \code{NULL}). If supplied,
#'   the index sd is \code{SrvIdx_CV} times the true index, so it follows the population. Years
#'   in \code{SrvIdx_Cov} keep their own sd, and \code{SrvIdx_Cov} can be left out to use the
#'   coefficient of variation in every year.
#' @param SrvIdx_Corr Correlation between any two index observations of each \code{"mvn"}
#'   fleet \code{[n_srv_fleets]}, from 0 to less than 1 (default = \code{NULL}). Required with
#'   \code{SrvIdx_CV}, and used in every year in place of the correlations in
#'   \code{SrvIdx_Cov}.
#' @param comp_srv_caal_like Conditional age-at-length likelihood for each fleet
#'   \code{[n_srv_fleets]} (default = \code{999}). Options:
#'   \itemize{
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param ISS_Srv_caal Number of fish aged in each length bin \code{[n_regions x n_yrs x
#'   n_seas x n_caal_lens x n_sexes x n_srv_fleets x n_sims]} (default = \code{NULL}, no
#'   conditional age-at-length). Conditional age-at-length is simulated when this is
#'   supplied and \code{comp_srv_caal_like} is not \code{"none"}. A bin whose sample size
#'   rounds to zero is skipped. Requires \code{n_lens}.
#' @param ln_Srv_caal_theta Overdispersion for the Dirichlet-multinomial, log scale
#'   \code{[n_regions x n_sexes x n_srv_fleets]} (default = \code{NULL}, \code{log(1)}).
#' @param ln_Srv_caal_theta_agg Overdispersion for aggregated conditional age-at-length, log
#'   scale \code{[n_srv_fleets]} (default = \code{NULL}, \code{log(1)}).
#' @param Srv_caal_Type Conditional age-at-length structure \code{[n_yrs x n_srv_fleets]}
#'   (default = \code{999}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Pooled across regions and sexes
#'     \item \code{"spltRspltS"} (\code{1}): Split by region and sex, each sex in a length
#'       bin drawn as its own sample
#'     \item \code{"spltRjntS"} (\code{2}): Split by region, one sample across ages and
#'       sexes
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param comp_srvage_like Survey age composition likelihood for each fleet
#'   \code{[n_srv_fleets]} (default = \code{0}). Options:
#'   \itemize{
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"iid-Logistic-Normal"} (\code{2}): Logistic-normal, independent bins
#'     \item \code{"1d-Logistic-Normal"} (\code{3}): Logistic-normal, AR1 across bins
#'     \item \code{"2d-Logistic-Normal"} (\code{4}): Logistic-normal, AR1 across bins and a
#'       constant correlation across sexes. Requires \code{"spltRjntS"} compositions
#'     \item \code{"iid-Logistic-Normal-miss0"} (\code{5}): As \code{2}, with the variance
#'       divided by the input sample size
#'     \item \code{"1d-Logistic-Normal-miss0"} (\code{6}): As \code{3}, with the variance
#'       divided by the input sample size and a positive correlation
#'     \item \code{"2d-Logistic-Normal-miss0"} (\code{7}): As \code{4}, with the variance
#'       divided by the input sample size and positive correlations
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param ISS_SrvAgeComps Input sample size for survey age compositions \code{[n_regions x
#'   n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]} (default = \code{100}).
#' @param ln_SrvAge_theta Overdispersion (Dirichlet-multinomial) or sd (logistic-normal)
#'   for survey age compositions, log scale \code{[n_regions x n_sexes x n_srv_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_SrvAge_theta_agg Overdispersion or sd for aggregated survey age compositions,
#'   log scale \code{[n_srv_fleets]} (default = \code{log(1)}).
#' @param SrvAge_corr_pars_agg Correlation across bins for aggregated survey age
#'   compositions, unconstrained \code{[n_srv_fleets]} (default = \code{0.01}).
#' @param SrvAge_corr_pars Correlation parameters for survey age compositions,
#'   unconstrained \code{[n_regions x n_sexes x n_srv_fleets x 2]} (default = \code{0.01}).
#'   The first is the correlation across bins and the second the correlation across
#'   sexes.
#' @param SrvAgeComps_Type Survey age composition structure \code{[n_yrs x n_srv_fleets]}
#'   (default = \code{2}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Aggregated across regions and sexes
#'     \item \code{"spltRspltS"} (\code{1}): Split by region and sex
#'     \item \code{"spltRjntS"} (\code{2}): Split by region, joint by sex
#'     \item \code{"none"} (\code{999}): Not simulated
#'   }
#' @param comp_srvlen_like Survey length composition likelihood for each fleet, with the
#'   options of \code{comp_srvage_like} (default = \code{0}).
#' @param ISS_SrvLenComps Input sample size for survey length compositions
#'   \code{[n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x n_sims]}
#'   (default = \code{100}).
#' @param ln_SrvLen_theta Overdispersion or sd for survey length compositions, log scale
#'   \code{[n_regions x n_sexes x n_srv_fleets]} (default = \code{log(1)}).
#' @param ln_SrvLen_theta_agg Overdispersion or sd for aggregated survey length
#'   compositions, log scale \code{[n_srv_fleets]} (default = \code{log(1)}).
#' @param SrvLen_corr_pars_agg Correlation across bins for aggregated survey length
#'   compositions, unconstrained \code{[n_srv_fleets]} (default = \code{0.01}).
#' @param SrvLen_corr_pars Correlation parameters for survey length compositions, as
#'   \code{SrvAge_corr_pars} \code{[n_regions x n_sexes x n_srv_fleets x 2]}
#'   (default = \code{0.01}).
#' @param SrvLenComps_Type Survey length composition structure, with the options of
#'   \code{SrvAgeComps_Type} (default = \code{2}).
#' @param comp_srvage_pop_like Population-specific survey age composition likelihood, with
#'   the options of \code{comp_srvage_like} (default = \code{0}).
#' @param ISS_SrvAgeComps_pop Input sample size for population-specific survey age
#'   compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x
#'   n_sims]} (default = \code{100}).
#' @param ln_SrvAge_pop_theta Overdispersion or sd for population-specific survey age
#'   compositions, log scale \code{[n_pop x n_regions x n_sexes x n_srv_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_SrvAge_pop_theta_agg Overdispersion or sd for aggregated population-specific
#'   survey age compositions, log scale \code{[n_pop x n_srv_fleets]}
#'   (default = \code{log(1)}).
#' @param SrvAge_pop_corr_pars Correlation parameters for population-specific survey age
#'   compositions, unconstrained \code{[n_pop x n_regions x n_sexes x n_srv_fleets x 2]}
#'   (default = \code{0.01}).
#' @param SrvAge_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific survey age compositions, unconstrained \code{[n_pop x
#'   n_srv_fleets]} (default = \code{0.01}).
#' @param SrvAgeComps_pop_Type Population-specific survey age composition structure, with
#'   the options of \code{SrvAgeComps_Type} (default = \code{2}).
#' @param comp_srvlen_pop_like Population-specific survey length composition likelihood,
#'   with the options of \code{comp_srvage_like} (default = \code{0}).
#' @param ISS_SrvLenComps_pop Input sample size for population-specific survey length
#'   compositions \code{[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_srv_fleets x
#'   n_sims]} (default = \code{100}).
#' @param ln_SrvLen_pop_theta Overdispersion or sd for population-specific survey length
#'   compositions, log scale \code{[n_pop x n_regions x n_sexes x n_srv_fleets]}
#'   (default = \code{log(1)}).
#' @param ln_SrvLen_pop_theta_agg Overdispersion or sd for aggregated population-specific
#'   survey length compositions, log scale \code{[n_pop x n_srv_fleets]}
#'   (default = \code{log(1)}).
#' @param SrvLen_pop_corr_pars Correlation parameters for population-specific survey length
#'   compositions, unconstrained \code{[n_pop x n_regions x n_sexes x n_srv_fleets x 2]}
#'   (default = \code{0.01}).
#' @param SrvLen_pop_corr_pars_agg Correlation across bins for aggregated
#'   population-specific survey length compositions, unconstrained \code{[n_pop x
#'   n_srv_fleets]} (default = \code{0.01}).
#' @param SrvLenComps_pop_Type Population-specific survey length composition structure,
#'   with the options of \code{SrvAgeComps_Type} (default = \code{2}).
#' @param SrvLenComps_sel Whether survey length compositions are selected at age or at
#'   length, as in \code{\link{Setup_Mod_SrvIdx_and_Comps}} \code{[n_srv_fleets]}
#'   (default = \code{"age"}). Options:
#'   \itemize{
#'     \item \code{"age"} (\code{0}): Selected at age
#'     \item \code{"length"} (\code{1}): The numbers at each age are spread over length and
#'       selected with \code{srv_sel_l_input}
#'   }
#' @param srv_sel_l_input Survey selectivity at length \code{[n_regions x n_yrs x n_lens x
#'   n_sexes x n_srv_fleets x n_sims]} (default = \code{NULL}). Required when any
#'   \code{SrvLenComps_sel = "length"}.
#'
#' @return Updated \code{sim_list} with the survey inputs, character options converted to
#'   integer codes.
#'
#' @export Setup_Sim_Survey
#' @family Simulation Setup
Setup_Sim_Survey <- function(sim_list,
                             srv_sel_input,
                             ObsSrvIdx_SE = array(0.2, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,  sim_list$n_srv_fleets)),
                             ln_sigmaSrvIdxAA = array(log(0.2), dim = c(sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             UseSrvIdxAA = array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             ObsSrvIdxAA_SE = NULL,
                             SrvIdxAA_Type = "spltRaggS",
                             SrvIdxAA_LikeType = "lognormal",
                             SrvIdxAA_sigma_form = "none",
                             use_srv_idx_aa = rep(0, sim_list$n_srv_fleets),
                             AgeObsCorr_srv_idx = "iid",
                             trans_rho_srv_idx = NULL,
                             trans_rho_srv_idx_year = NULL,
                             trans_rho_srv_idx_us = NULL,
                             SrvIdxAA_seas_Type = 0,
                             UseSrvIdxAA_pop = NULL,
                             ln_sigmaSrvIdxAA_pop = NULL,
                             ObsSrvIdxAA_pop_SE = NULL,
                             SrvIdxAA_pop_Type = "spltRaggS",
                             SrvIdxAA_pop_LikeType = "lognormal",
                             SrvIdxAA_pop_sigma_form = "none",
                             SrvIdxAA_pop_seas_Type = 0,
                             AgeObsCorr_srv_idx_pop = "iid",
                             trans_rho_srv_idx_pop = NULL,
                             trans_rho_srv_idx_pop_year = NULL,
                             trans_rho_srv_idx_pop_us = NULL,
                             ObsSrvIdx_pop_SE = array(0.2, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas,  sim_list$n_srv_fleets)),
                             srv_q_input = array(1, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_srv_fleets, sim_list$n_sims)),
                             t_srv = array(1, dim = c(sim_list$n_regions, sim_list$n_seas, sim_list$n_srv_fleets)),
                             srv_idx_type = array(1, dim = c(sim_list$n_srv_fleets)),
                             srv_idx_ages = NULL,
                             SrvIdx_LikeType = rep(0, sim_list$n_srv_fleets),
                             sigmaSrvIdx_form = "fix",
                             ln_sigmaSrvIdx = NULL,
                             sigmaSrvIdx_pop_form = "fix",
                             ln_sigmaSrvIdx_pop = NULL,
                             SrvIdx_seas_Type = NULL,
                             SrvIdx_pop_seas_Type = NULL,
                             SrvAgeComps_seas_Type = NULL,
                             SrvLenComps_seas_Type = NULL,
                             SrvAgeComps_pop_seas_Type = NULL,
                             SrvLenComps_pop_seas_Type = NULL,
                             seas_agg_slot = NULL,
                             SrvIdx_Cov = NULL,
                             UseSrvIdx = NULL,
                             SrvIdx_CV = NULL,
                             SrvIdx_Corr = NULL,
                             comp_srv_caal_like = rep(999, sim_list$n_srv_fleets),
                             ISS_Srv_caal = NULL,
                             ln_Srv_caal_theta = NULL,
                             ln_Srv_caal_theta_agg = NULL,
                             Srv_caal_Type = array(999, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
                             comp_srvage_like = rep(0, sim_list$n_srv_fleets),
                             ISS_SrvAgeComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
                             ln_SrvAge_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             ln_SrvAge_theta_agg = rep(log(1), sim_list$n_srv_fleets),
                             SrvAge_corr_pars_agg = rep(0.01, sim_list$n_srv_fleets),
                             SrvAge_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
                             SrvAgeComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
                             comp_srvlen_like = rep(0, sim_list$n_srv_fleets),
                             ISS_SrvLenComps = array(100, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
                             ln_SrvLen_theta = array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             ln_SrvLen_theta_agg = rep(log(1), sim_list$n_srv_fleets),
                             SrvLen_corr_pars_agg = rep(0.01, sim_list$n_srv_fleets),
                             SrvLen_corr_pars = array(0.01, dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
                             SrvLenComps_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
                             comp_srvage_pop_like = rep(0, sim_list$n_srv_fleets),
                             ISS_SrvAgeComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
                             ln_SrvAge_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             ln_SrvAge_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
                             SrvAge_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
                             SrvAge_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
                             SrvAgeComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),
                             comp_srvlen_pop_like = rep(0, sim_list$n_srv_fleets),
                             ISS_SrvLenComps_pop = array(100, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)),
                             ln_SrvLen_pop_theta = array(log(1), dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets)),
                             ln_SrvLen_pop_theta_agg = array(log(1), dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
                             SrvLen_pop_corr_pars = array(0.01, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets, 2)),
                             SrvLen_pop_corr_pars_agg = array(0.01, dim = c(sim_list$n_pop, sim_list$n_srv_fleets)),
                             SrvLenComps_pop_Type = array(2, dim = c(sim_list$n_yrs, sim_list$n_srv_fleets)),

                             # Length compositions selected at length
                             SrvLenComps_sel = rep("age", sim_list$n_srv_fleets),
                             srv_sel_l_input = NULL
                             ) {

  # Convert Options to Codes ------------------------------------------------
  # Convert character inputs to numeric codes
  # the composition likelihoods as the estimation model codes them, the miss0 forms dropping empty bins
  comp_like_codes <- list(Multinomial = 0, `Dirichlet-Multinomial` = 1,
                          `iid-Logistic-Normal` = 2, `1d-Logistic-Normal` = 3, `2d-Logistic-Normal` = 4,
                          `iid-Logistic-Normal-miss0` = 5, `1d-Logistic-Normal-miss0` = 6, `2d-Logistic-Normal-miss0` = 7,
                          none = 999)
  srv_idx_type <- convert_to_numeric(srv_idx_type, list(abd = 0, biom = 1, none = 999))
  SrvIdx_LikeType <- convert_to_numeric(SrvIdx_LikeType, list(lognormal = 0, normal = 1, mvn = 2))
  sigmaSrvIdx_form <- convert_to_numeric(sigmaSrvIdx_form, list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3))
  sigmaSrvIdx_pop_form <- convert_to_numeric(sigmaSrvIdx_pop_form, list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3))
  comp_srvage_like <- convert_to_numeric(comp_srvage_like, comp_like_codes)
  comp_srvlen_like <- convert_to_numeric(comp_srvlen_like, comp_like_codes)
  SrvAgeComps_Type <- convert_to_numeric(SrvAgeComps_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  SrvLenComps_Type <- convert_to_numeric(SrvLenComps_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  SrvAgeComps_pop_Type <- convert_to_numeric(SrvAgeComps_pop_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  SrvLenComps_pop_Type <- convert_to_numeric(SrvLenComps_pop_Type,  list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  comp_srvage_pop_like <- convert_to_numeric(comp_srvage_pop_like, comp_like_codes)
  comp_srvlen_pop_like <- convert_to_numeric(comp_srvlen_pop_like, comp_like_codes)
  SrvLenComps_sel <- convert_to_name(SrvLenComps_sel, c(age = 0, length = 1), "SrvLenComps_sel") # name or code

  # Input Validation --------------------------------------------------------
  # a 2d logistic normal correlates bins across sexes, so it needs the composition joint by sex
  check_sim_2d_comp(comp_srvage_like, SrvAgeComps_Type, "comp_srvage_like", "SrvAgeComps_Type")
  check_sim_2d_comp(comp_srvlen_like, SrvLenComps_Type, "comp_srvlen_like", "SrvLenComps_Type")
  check_sim_2d_comp(comp_srvage_pop_like, SrvAgeComps_pop_Type, "comp_srvage_pop_like", "SrvAgeComps_pop_Type")
  check_sim_2d_comp(comp_srvlen_pop_like, SrvLenComps_pop_Type, "comp_srvlen_pop_like", "SrvLenComps_pop_Type")

  # Validate dimensions of all input parameters
  check_sim_dimensions(
    srv_sel_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_ages = sim_list$n_ages,
    n_sexes = sim_list$n_sexes,
    n_pop = sim_list$n_pop,
    n_seas = sim_list$n_seas,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "srv_sel_input"
  )

  # selex at length checks
  if(length(SrvLenComps_sel) != sim_list$n_srv_fleets || !all(SrvLenComps_sel %in% c("age", "length"))) stop("SrvLenComps_sel must be one of age or length for each survey fleet")
  srv_sel_l_dim <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_lens, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)
  if(any(SrvLenComps_sel == "length") && (is.null(srv_sel_l_input) || !identical(as.numeric(dim(srv_sel_l_input)), as.numeric(srv_sel_l_dim)))) {
    stop("SrvLenComps_sel = 'length' selects the length compositions at length, so srv_sel_l_input must be n_regions x n_yrs x n_lens x n_sexes x n_srv_fleets x n_sims")
  }

  # index age checks
  if(!is.null(srv_idx_ages) && (!identical(as.numeric(dim(srv_idx_ages)), as.numeric(c(sim_list$n_ages, sim_list$n_srv_fleets))) || !all(srv_idx_ages %in% c(0, 1)))) {
    stop("srv_idx_ages must be a 0/1 array n_ages x n_srv_fleets, 1 for the ages each fleet's index counts")
  }

  check_sim_dimensions(
    srv_q_input,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "srv_q_input"
  )
  check_sim_dimensions(
    ObsSrvIdx_SE,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ObsSrvIdx_SE"
  )
  check_sim_dimensions(
    ObsSrvIdx_pop_SE,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ObsSrvIdx_pop_SE"
  )
  check_sim_dimensions(
    t_srv,
    n_regions = sim_list$n_regions,
    n_seas = sim_list$n_seas,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "t_srv"
  )
  check_sim_dimensions(SrvIdx_LikeType, n_srv_fleets = sim_list$n_srv_fleets, what = "SrvIdx_LikeType")

  # Multivariate normal index fleets draw from the supplied covariance rather than
  # the SE array, so the covariance is validated and factor-decomposed once here.
  srv_idx_cv <- parse_idx_cv_corr(SrvIdx_CV, SrvIdx_Corr, SrvIdx_LikeType, sim_list$n_srv_fleets, "SrvIdx")
  srv_idx_mvn <- NULL
  if(any(SrvIdx_LikeType == 2)) srv_idx_mvn <- vector("list", sim_list$n_srv_fleets)

  # a fleet with a cv does not need a covariance
  cov_like <- SrvIdx_LikeType
  for(sf in seq_len(sim_list$n_srv_fleets)) {
    has_cov <- length(SrvIdx_Cov) >= sf && !is.null(SrvIdx_Cov[[sf]])
    if(!is.na(srv_idx_cv$cv[sf]) && !has_cov) cov_like[sf] <- 0
  } # end sf loop

  if(any(cov_like == 2)) {
    if(is.null(UseSrvIdx)) stop("UseSrvIdx must be supplied when any SrvIdx_LikeType is mvn, to position each observation in the covariance.")
    if(length(dim(UseSrvIdx)) != 4 || any(dim(UseSrvIdx)[c(1,3,4)] != c(sim_list$n_regions, sim_list$n_seas, sim_list$n_srv_fleets)) || dim(UseSrvIdx)[2] > sim_list$n_yrs) {
      stop("UseSrvIdx must be an n_regions x (at most n_yrs) x n_seas x n_srv_fleets array.")
    }
    srv_idx_mvn <- build_idx_factor(SrvIdx_Cov, cov_like, UseSrvIdx, sim_list$n_srv_fleets, "SrvIdx_Cov")
  }

  # Validate survey age composition parameters
  check_sim_dimensions(comp_srvage_like, n_srv_fleets = sim_list$n_srv_fleets, what = "comp_srvage_like")
  check_sim_dimensions(
    ISS_SrvAgeComps,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_SrvAgeComps"
  )
  check_sim_dimensions(
    ln_SrvAge_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvAge_theta"
  )
  check_sim_dimensions(ln_SrvAge_theta_agg, n_srv_fleets = sim_list$n_srv_fleets, what = "ln_SrvAge_theta_agg")
  check_sim_dimensions(SrvAge_corr_pars_agg, n_srv_fleets = sim_list$n_srv_fleets, what = "SrvAge_corr_pars_agg")
  check_sim_dimensions(
    SrvAge_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvAge_corr_pars"
  )
  check_sim_dimensions(
    SrvAgeComps_Type,
    n_years = sim_list$n_yrs,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvAgeComps_Type"
  )
  check_sim_dimensions(comp_srvage_pop_like, n_srv_fleets = sim_list$n_srv_fleets, what = "comp_srvage_pop_like")
  check_sim_dimensions(
    ISS_SrvAgeComps_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_SrvAgeComps_pop"
  )
  check_sim_dimensions(
    ln_SrvAge_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvAge_pop_theta"
  )
  check_sim_dimensions(
    ln_SrvAge_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvAge_pop_theta_agg"
  )
  check_sim_dimensions(
    SrvAge_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvAge_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    SrvAge_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvAge_pop_corr_pars"
  )
  check_sim_dimensions(
    SrvAgeComps_pop_Type,
    n_years = sim_list$n_yrs,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvAgeComps_pop_Type"
  )


  # Validate survey length composition parameters
  check_sim_dimensions(comp_srvlen_like, n_srv_fleets = sim_list$n_srv_fleets, what = "comp_srvlen_like")
  check_sim_dimensions(
    ISS_SrvLenComps,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_SrvLenComps"
  )
  check_sim_dimensions(
    ln_SrvLen_theta,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvLen_theta"
  )
  check_sim_dimensions(ln_SrvLen_theta_agg, n_srv_fleets = sim_list$n_srv_fleets, what = "ln_SrvLen_theta_agg")
  check_sim_dimensions(SrvLen_corr_pars_agg, n_srv_fleets = sim_list$n_srv_fleets, what = "SrvLen_corr_pars_agg")
  check_sim_dimensions(
    SrvLen_corr_pars,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvLen_corr_pars"
  )
  check_sim_dimensions(
    SrvLenComps_Type,
    n_years = sim_list$n_yrs,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvLenComps_Type"
  )
  check_sim_dimensions(comp_srvlen_pop_like, n_srv_fleets = sim_list$n_srv_fleets, what = "comp_srvlen_pop_like")
  check_sim_dimensions(
    ISS_SrvLenComps_pop,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_years = sim_list$n_yrs,
    n_seas = sim_list$n_seas,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    n_sims = sim_list$n_sims,
    what = "ISS_SrvLenComps_pop"
  )
  check_sim_dimensions(
    ln_SrvLen_pop_theta,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvLen_pop_theta"
  )
  check_sim_dimensions(
    ln_SrvLen_pop_theta_agg,
    n_pop = sim_list$n_pop,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "ln_SrvLen_pop_theta_agg"
  )
  check_sim_dimensions(
    SrvLen_pop_corr_pars_agg,
    n_pop = sim_list$n_pop,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvLen_pop_corr_pars_agg"
  )
  check_sim_dimensions(
    SrvLen_pop_corr_pars,
    n_pop = sim_list$n_pop,
    n_regions = sim_list$n_regions,
    n_sexes = sim_list$n_sexes,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvLen_pop_corr_pars"
  )
  check_sim_dimensions(
    SrvLenComps_pop_Type,
    n_years = sim_list$n_yrs,
    n_srv_fleets = sim_list$n_srv_fleets,
    what = "SrvLenComps_pop_Type"
  )

  # Populate Simulation List ------------------------------------------------
  # output into list
  sim_list$srv_sel <- srv_sel_input
  sim_list$srv_len_comp_sel <- as.numeric(SrvLenComps_sel == "length") # 1 where the length comps select at length
  sim_list$srv_sel_l <- srv_sel_l_input
  sim_list$srv_q <- srv_q_input
  sim_list$ObsSrvIdx_SE <- ObsSrvIdx_SE
  srv_aa_dim <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages,
                  sim_list$n_sexes, sim_list$n_srv_fleets) # on the observed ages the ageing error reads onto
  check_at_age_shape(ln_sigmaSrvIdxAA, c(sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets), "ln_sigmaSrvIdxAA")
  check_at_age_shape(UseSrvIdxAA, srv_aa_dim, "UseSrvIdxAA")
  check_at_age_shape(ObsSrvIdxAA_SE, srv_aa_dim, "ObsSrvIdxAA_SE")
  sim_list$ln_sigmaSrvIdxAA <- ln_sigmaSrvIdxAA
  sim_list$UseSrvIdxAA <- UseSrvIdxAA
  if(is.null(ObsSrvIdxAA_SE) && !is.null(dim(sim_list$UseSrvIdxAA))) {
    sim_list$ObsSrvIdxAA_SE <- array(0, dim = dim(sim_list$UseSrvIdxAA))
  } else {
    sim_list$ObsSrvIdxAA_SE <- ObsSrvIdxAA_SE
  }
  # a conditioned model built before these settings existed passes them through
  # as NULL, which means the default rather than an error
  if(is.null(SrvIdxAA_Type)) SrvIdxAA_Type <- "spltRaggS"
  if(is.null(SrvIdxAA_LikeType)) SrvIdxAA_LikeType <- "lognormal"
  if(is.null(SrvIdxAA_sigma_form)) SrvIdxAA_sigma_form <- "none"
  sim_list$SrvIdxAA_Type <- at_age_type_matrix(SrvIdxAA_Type, sim_list$n_srv_fleets, sim_list$n_yrs, "SrvIdxAA_Type")
  sim_list$SrvIdxAA_LikeType <- rep_len(convert_to_numeric(SrvIdxAA_LikeType, list(lognormal = 0, normal = 1)), sim_list$n_srv_fleets)
  sim_list$SrvIdxAA_sigma_form <- rep_len(convert_to_numeric(SrvIdxAA_sigma_form, list(none = 0, data = 1, est_additive = 2, est_quadrature = 3)), sim_list$n_srv_fleets)
  sim_list$use_srv_idx_aa <- use_srv_idx_aa
  sim_list <- sim_at_age_corr_setup(sim_list, "srv_idx", AgeObsCorr_srv_idx, trans_rho_srv_idx, trans_rho_srv_idx_year, trans_rho_srv_idx_us, sim_list$n_srv_fleets)
  sim_list$SrvIdxAA_seas_Type <- parse_seas_agg_spec(SrvIdxAA_seas_Type, "SrvIdxAA_seas_Type", sim_list$n_srv_fleets)

  # the population-specific index at age, with a leading population dim and nothing drawn by default
  srv_aa_pop_dim <- c(sim_list$n_pop, srv_aa_dim)
  srv_sigma_pop_dim <- c(sim_list$n_pop, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets)
  sim_list$UseSrvIdxAA_pop <- if(is.null(UseSrvIdxAA_pop)) array(0, dim = srv_aa_pop_dim) else UseSrvIdxAA_pop
  if(is.null(ln_sigmaSrvIdxAA_pop)) {
    sim_list$ln_sigmaSrvIdxAA_pop <- array(log(0.2), dim = srv_sigma_pop_dim)
  } else {
    sim_list$ln_sigmaSrvIdxAA_pop <- ln_sigmaSrvIdxAA_pop
  }
  if(is.null(ObsSrvIdxAA_pop_SE)) {
    sim_list$ObsSrvIdxAA_pop_SE <- array(0, dim = srv_aa_pop_dim)
  } else {
    sim_list$ObsSrvIdxAA_pop_SE <- ObsSrvIdxAA_pop_SE
  }
  check_at_age_shape(sim_list$UseSrvIdxAA_pop, srv_aa_pop_dim, "UseSrvIdxAA_pop")
  check_at_age_shape(sim_list$ln_sigmaSrvIdxAA_pop, srv_sigma_pop_dim, "ln_sigmaSrvIdxAA_pop")
  check_at_age_shape(sim_list$ObsSrvIdxAA_pop_SE, srv_aa_pop_dim, "ObsSrvIdxAA_pop_SE")
  sim_list$SrvIdxAA_pop_Type <- at_age_type_matrix(if(is.null(SrvIdxAA_pop_Type)) "spltRaggS" else SrvIdxAA_pop_Type, sim_list$n_srv_fleets, sim_list$n_yrs, "SrvIdxAA_pop_Type")
  sim_list$SrvIdxAA_pop_LikeType <- rep_len(convert_to_numeric(if(is.null(SrvIdxAA_pop_LikeType)) "lognormal" else SrvIdxAA_pop_LikeType,
                                                               list(lognormal = 0, normal = 1)), sim_list$n_srv_fleets)
  sim_list$SrvIdxAA_pop_sigma_form <- rep_len(convert_to_numeric(if(is.null(SrvIdxAA_pop_sigma_form)) "none" else SrvIdxAA_pop_sigma_form,
                                                                 list(none = 0, data = 1, est_additive = 2, est_quadrature = 3)), sim_list$n_srv_fleets)
  sim_list$SrvIdxAA_pop_seas_Type <- parse_seas_agg_spec(SrvIdxAA_pop_seas_Type, "SrvIdxAA_pop_seas_Type", sim_list$n_srv_fleets)
  sim_list <- sim_at_age_corr_setup(sim_list, "srv_idx_pop", AgeObsCorr_srv_idx_pop, trans_rho_srv_idx_pop, trans_rho_srv_idx_pop_year, trans_rho_srv_idx_pop_us,
                                    sim_list$n_srv_fleets, pop = TRUE)
  sim_list$ObsSrvIdx_pop_SE <- ObsSrvIdx_pop_SE
  sim_list$t_srv <- t_srv
  sim_list$srv_idx_type <- srv_idx_type
  # ages in the index total
  if(is.null(srv_idx_ages)) {
    sim_list$srv_idx_ages <- array(1, dim = c(sim_list$n_ages, sim_list$n_srv_fleets))
  } else {
    sim_list$srv_idx_ages <- srv_idx_ages
  }
  sim_list$SrvIdx_LikeType <- SrvIdx_LikeType # survey index error structure
  sim_list <- store_idx_sigma(sim_list, "SrvIdx", sigmaSrvIdx_form, ln_sigmaSrvIdx, sim_list$n_srv_fleets) # estimated part of the index sd
  sim_list <- store_idx_sigma(sim_list, "SrvIdx_pop", sigmaSrvIdx_pop_form, ln_sigmaSrvIdx_pop, sim_list$n_srv_fleets)
  if(!is.null(srv_idx_mvn)) {
    sim_list$srv_idx_mvn <- srv_idx_mvn # factor parameters for mvn index fleets
    sim_list$SrvIdx_CV <- srv_idx_cv$cv # sd relative to the true index, NA for fleets that use their covariance alone
    sim_list$SrvIdx_Corr <- srv_idx_cv$corr
    sim_list$srv_idx_u <- matrix(NA, sim_list$n_srv_fleets, sim_list$n_sims) # shared factor draw, filled per fleet and replicate
  }

  # Survey age compositions
  sim_list$comp_srvage_like <- comp_srvage_like
  sim_list$ISS_SrvAgeComps <- ISS_SrvAgeComps
  sim_list$ln_SrvAge_theta <- ln_SrvAge_theta
  sim_list$ln_SrvAge_theta_agg <- ln_SrvAge_theta_agg
  sim_list$SrvAge_corr_pars_agg <- SrvAge_corr_pars_agg
  sim_list$SrvAge_corr_pars <- SrvAge_corr_pars
  sim_list$SrvAgeComps_Type <- SrvAgeComps_Type

  # Survey conditional age-at-length
  comp_srv_caal_like <- convert_to_numeric(comp_srv_caal_like, list(Multinomial = 0, `Dirichlet-Multinomial` = 1, none = 999))
  Srv_caal_Type <- convert_to_numeric(Srv_caal_Type, list(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999))
  if(is.null(ln_Srv_caal_theta)) ln_Srv_caal_theta <- array(log(1), dim = c(sim_list$n_regions, sim_list$n_sexes, sim_list$n_srv_fleets))
  if(is.null(ln_Srv_caal_theta_agg)) ln_Srv_caal_theta_agg <- rep(log(1), sim_list$n_srv_fleets)
  sim_list$do_srv_caal <- !is.null(ISS_Srv_caal) && any(comp_srv_caal_like != 999)
  if(sim_list$do_srv_caal) {
    if(is.null(sim_list$n_lens)) stop("ISS_Srv_caal was supplied, but the simulation has no length bins (n_lens is NULL)")
    n_caal_lens <- if(is.null(sim_list$n_caal_lens)) sim_list$n_lens else sim_list$n_caal_lens # age-at-length rows
    if(length(dim(ISS_Srv_caal)) != 7 || !all(dim(ISS_Srv_caal) == c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, n_caal_lens, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))) {
      stop("Dimensions of ISS_Srv_caal are not correct. Should be n_regions, n_years, n_seas, n_caal_lens, n_sexes, n_srv_fleets, and n_sims")
    }
  }
  sim_list$comp_srv_caal_like <- comp_srv_caal_like
  sim_list$ISS_Srv_caal <- ISS_Srv_caal
  sim_list$ln_Srv_caal_theta <- ln_Srv_caal_theta
  sim_list$ln_Srv_caal_theta_agg <- ln_Srv_caal_theta_agg
  sim_list$Srv_caal_Type <- Srv_caal_Type

  # Survey length compositions
  sim_list$comp_srvlen_like <- comp_srvlen_like
  sim_list$ISS_SrvLenComps <- ISS_SrvLenComps
  sim_list$ln_SrvLen_theta <- ln_SrvLen_theta
  sim_list$ln_SrvLen_theta_agg <- ln_SrvLen_theta_agg
  sim_list$SrvLen_corr_pars_agg <- SrvLen_corr_pars_agg
  sim_list$SrvLen_corr_pars <- SrvLen_corr_pars
  sim_list$SrvLenComps_Type <- SrvLenComps_Type

  # Population-specific stuff
  sim_list$comp_srvage_pop_like <- comp_srvage_pop_like
  sim_list$ISS_SrvAgeComps_pop <- ISS_SrvAgeComps_pop
  sim_list$ln_SrvAge_pop_theta <- ln_SrvAge_pop_theta
  sim_list$ln_SrvAge_pop_theta_agg <- ln_SrvAge_pop_theta_agg
  sim_list$SrvAge_pop_corr_pars <- SrvAge_pop_corr_pars
  sim_list$SrvAge_pop_corr_pars_agg <- SrvAge_pop_corr_pars_agg
  sim_list$SrvAgeComps_pop_Type <- SrvAgeComps_pop_Type

  sim_list$comp_srvlen_pop_like <- comp_srvlen_pop_like
  sim_list$ISS_SrvLenComps_pop <- ISS_SrvLenComps_pop
  sim_list$ln_SrvLen_pop_theta <- ln_SrvLen_pop_theta
  sim_list$ln_SrvLen_pop_theta_agg <- ln_SrvLen_pop_theta_agg
  sim_list$SrvLen_pop_corr_pars <- SrvLen_pop_corr_pars
  sim_list$SrvLen_pop_corr_pars_agg <- SrvLen_pop_corr_pars_agg
  sim_list$SrvLenComps_pop_Type <- SrvLenComps_pop_Type

  # whether a data source reports once a season or once a year, and the season an annual total lands in
  n_srv <- sim_list$n_srv_fleets
  sim_list$SrvIdx_seas_Type <- parse_seas_agg_spec(SrvIdx_seas_Type, "SrvIdx_seas_Type", n_srv)
  sim_list$SrvIdx_pop_seas_Type <- parse_seas_agg_spec(SrvIdx_pop_seas_Type, "SrvIdx_pop_seas_Type", n_srv)
  sim_list$SrvAgeComps_seas_Type <- parse_seas_agg_spec(SrvAgeComps_seas_Type, "SrvAgeComps_seas_Type", n_srv)
  sim_list$SrvLenComps_seas_Type <- parse_seas_agg_spec(SrvLenComps_seas_Type, "SrvLenComps_seas_Type", n_srv)
  sim_list$SrvAgeComps_pop_seas_Type <- parse_seas_agg_spec(SrvAgeComps_pop_seas_Type, "SrvAgeComps_pop_seas_Type", n_srv)
  sim_list$SrvLenComps_pop_seas_Type <- parse_seas_agg_spec(SrvLenComps_pop_seas_Type, "SrvLenComps_pop_seas_Type", n_srv)
  sim_list <- store_seas_agg_slot(sim_list, seas_agg_slot, n_srv)

  # an mvn index is one draw over a covariance the season layout defines, so it cannot be collapsed
  if(any(sim_list$SrvIdx_seas_Type == 1 & SrvIdx_LikeType == 2)) {
    stop("SrvIdx_seas_Type is 'aggSeas' for a survey whose SrvIdx_LikeType is 'mvn'. A multivariate ",
         "normal index is drawn once over a covariance built from the observed cells, so its seasons ",
         "cannot be summed after the draw. Use a lognormal or normal index for an annual total.")
  }

  return(sim_list)

} # end function
