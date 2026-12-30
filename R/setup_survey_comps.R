# Stage 1 of 3: model setup
#
# Survey index and composition inputs. Setup_Mod_SrvIdx_and_Comps reads the indices and the age and length
# compositions and sets the composition likelihood. Mirrors the fishery side but has no discards.

#' Set up survey indices and composition data
#'
#' Sets up the observed survey indices (aggregated and at age), age and length compositions,
#' and conditional age-at-length data, for both the pooled and population-specific data
#' sources, with their likelihoods, overdispersion parameters and mapping. Input sample
#' sizes left as \code{NULL} are summed from the observed compositions each year. Call after
#' \code{\link{Setup_Mod_Dim}}.
#'
#' @param input_list Input list with \code{$data}, \code{$par} and \code{$map}.
#' @param ObsSrvIdx Observed survey index
#'   \code{[n_regions x n_years x n_seas x n_srv_fleets]} (required).
#' @param ObsSrvIdx_SE Standard errors for \code{ObsSrvIdx}, with the same dimensions
#'   (required), on the log scale for a lognormal index.
#' @param UseSrvIdx Indicator for whether to fit each index observation
#'   \code{[n_regions x n_years x n_seas x n_srv_fleets]} (required).
#' @param ObsSrvIdxAA Observed survey index at age \code{[n_regions x n_years x n_seas x
#'   n_obs_ages x n_sexes x n_srv_fleets]} (default = \code{NULL}). Supplying this fits the
#'   index at age directly, with each age its own observation and its own catchability. Ages
#'   are the columns of the fleet's ageing error matrix, and an index summed over sexes goes
#'   in the first sex. A fleet uses either this or \code{ObsSrvIdx}, not both.
#' @param UseSrvIdxAA Indicator for whether to fit each index-at-age observation, with the
#'   same dimensions as \code{ObsSrvIdxAA} (default = \code{NULL}).
#' @param ObsSrvIdxAA_SE Standard errors for \code{ObsSrvIdxAA}, with the same dimensions
#'   (default = \code{NULL}). Only used when \code{SrvIdxAA_sigma_form} uses the reported
#'   standard errors.
#' @param ObsSrvIdxAA_pop Observed population-specific survey index at age, as
#'   \code{ObsSrvIdxAA} with a leading \code{n_pop} dimension (default = \code{NULL}).
#' @param UseSrvIdxAA_pop Indicator for whether to fit each population-specific index-at-age
#'   observation, with the same dimensions as \code{ObsSrvIdxAA_pop}
#'   (default = \code{NULL}).
#' @param ObsSrvIdxAA_pop_SE Standard errors for \code{ObsSrvIdxAA_pop}, with the same
#'   dimensions (default = \code{NULL}). Only used when \code{SrvIdxAA_pop_sigma_form} uses
#'   the reported standard errors.
#' @param sigmaSrvIdxAA_key Key for sharing the index-at-age observation error
#'   \code{[n_obs_ages x n_sexes x n_srv_fleets]} (default = \code{NULL}). Equal entries
#'   share a parameter, \code{NA} excludes one, and a key shared across sexes repeats its
#'   entries for each sex. The age shape of catchability is set through selectivity (the
#'   \code{"nonparfree"} form in \code{\link{Setup_Mod_Srvsel_and_Q}}), not here.
#' @param sigmaSrvIdxAA_spec Whether the index-at-age observation error is estimated,
#'   \code{"est"} or \code{"fix"} (default = \code{"est"}).
#' @param sigmaSrvIdxAA_pop_key Key for sharing the population-specific index-at-age
#'   observation error, as in \code{sigmaSrvIdxAA_key} (default = \code{NULL}).
#' @param sigmaSrvIdxAA_pop_spec Whether the population-specific index-at-age observation
#'   error is estimated, \code{"est"} or \code{"fix"} (default = \code{"est"}).
#' @param SrvIdxAA_Type Which dimensions the index at age is reported by, as one value for
#'   all fleets, one value per fleet, or year and fleet specifications such as
#'   \code{"spltRaggS_Year_1-20_Fleet_1"} (default = \code{"spltRaggS"}). Options:
#'   \itemize{
#'     \item \code{"agg"} (\code{0}): Summed over regions and sexes
#'     \item \code{"spltRaggS"} (\code{1}): Split by region, summed over sexes
#'     \item \code{"aggRspltS"} (\code{2}): Summed over regions, split by sex
#'     \item \code{"spltRspltS"} (\code{3}): Split by region and sex
#'   }
#'   An observation summed over a dimension goes in the first slot of it.
#' @param SrvIdxAA_pop_Type Which dimensions the population-specific index at age is
#'   reported by, with the same options as \code{SrvIdxAA_Type}
#'   (default = \code{"spltRaggS"}).
#' @param SrvIdxAA_LikeType Likelihood for the index at age, \code{"lognormal"} or
#'   \code{"normal"}, one value for all fleets or one per fleet
#'   (default = \code{"lognormal"}).
#' @param SrvIdxAA_pop_LikeType Likelihood for the population-specific index at age,
#'   \code{"lognormal"} or \code{"normal"} (default = \code{"lognormal"}).
#' @param SrvIdxAA_sigma_form Where the index-at-age observation error comes from
#'   (default = \code{"none"}). Options:
#'   \itemize{
#'     \item \code{"none"}: The estimated parameter only
#'     \item \code{"data"}: The reported standard errors only (\code{ObsSrvIdxAA_SE})
#'     \item \code{"est_additive"}: Both, with the estimated part added
#'     \item \code{"est_quadrature"}: Both, with the estimated part added in quadrature
#'   }
#' @param SrvIdxAA_pop_sigma_form Where the population-specific index-at-age observation
#'   error comes from, with the same options as \code{SrvIdxAA_sigma_form}
#'   (default = \code{"none"}).
#' @param AgeObsCorr_srv_idx Correlation across ages for the index at age, one value for all
#'   fleets or one per fleet (default = \code{"iid"}). Options:
#'   \itemize{
#'     \item \code{"iid"}: Independent
#'     \item \code{"1dar1"}: AR1 across ages
#'     \item \code{"us"}: Unstructured
#'     \item \code{"2dar1"}: Separable AR1 across ages and years
#'   }
#'   See \code{\link{Setup_Mod_Catch_and_F}}.
#' @param AgeObsCorr_srv_idx_pop Correlation across ages for the population-specific index
#'   at age, with the same options as \code{AgeObsCorr_srv_idx} (default = \code{"iid"}).
#' @param rho_srv_idx_spec How the index-at-age correlation parameters
#'   \code{[n_regions x n_sexes x n_srv_fleets]} are estimated (default = \code{NULL},
#'   which is \code{"est_shared_r_s"}, one per fleet). Options:
#'   \itemize{
#'     \item \code{"est_all"}: One for each region, sex and fleet
#'     \item \code{"est_shared_<dims>"}: Shared across the dimensions named, from \code{r}
#'       (region), \code{s} (sex) and \code{f} (fleet), in that order and joined by
#'       underscores (e.g., \code{"est_shared_r_f"})
#'     \item \code{"fix"}: Fixed at the starting values
#'   }
#' @param rho_srv_idx_pop_spec How the population-specific index-at-age correlation
#'   parameters are estimated (default = \code{NULL}, which is \code{"est_shared_p_r_s"},
#'   one per fleet). Same options as \code{rho_srv_idx_spec}, and can also be shared
#'   across \code{p} (population), which comes first.
#' @param sigmaSrvIdx_spec How the survey index observation error is estimated, one value
#'   per fleet (default = \code{"fix"}). Options:
#'   \itemize{
#'     \item \code{"fix"} (\code{0}): Reported standard errors used as given
#'     \item \code{"est_additive"} (\code{1}): An estimated component added to the reported
#'       standard errors
#'     \item \code{"est_quadrature"} (\code{2}): An estimated component added in quadrature
#'     \item \code{"est_replace"} (\code{3}): An estimated value in place of the reported
#'       standard errors
#'   }
#'   An estimated component is confounded with a likelihood weight (see
#'   \code{\link{Setup_Mod_Weighting}}), and cannot be used with a multivariate normal
#'   index.
#' @param sigmaSrvIdx_map Groups of fleets that share one \code{ln_sigmaSrvIdx} parameter,
#'   length \code{n_srv_fleets}, where fleets with the same value share a parameter and
#'   \code{NA} is fixed at its starting value (default = \code{NULL}, one parameter per
#'   fleet).
#' @param sigmaSrvIdx_pop_spec How the population-specific survey index observation error is
#'   estimated, with the same options as \code{sigmaSrvIdx_spec} (default = \code{"fix"}).
#' @param sigmaSrvIdx_pop_map Groups of fleets that share one \code{ln_sigmaSrvIdx_pop}
#'   parameter, as in \code{sigmaSrvIdx_map} (default = \code{NULL}, one parameter per
#'   fleet).
#' @param ObsSrvIdx_pop Observed population-specific survey index
#'   \code{[n_pop x n_regions x n_years x n_seas x n_srv_fleets]} (default = \code{NULL}).
#' @param ObsSrvIdx_pop_SE Standard errors for \code{ObsSrvIdx_pop}, with the same
#'   dimensions (default = \code{NULL}).
#' @param UseSrvIdx_pop Indicator for whether to fit each population-specific index
#'   observation \code{[n_pop x n_regions x n_years x n_seas x n_srv_fleets]}
#'   (default = all \code{0}).
#' @param srv_idx_type Index units for each fleet (required). Options:
#'   \itemize{
#'     \item \code{"abd"} (\code{0}): Abundance
#'     \item \code{"biom"} (\code{1}): Biomass
#'     \item \code{"none"} (\code{999}): No index
#'   }
#' @param ObsSrvAgeComps Observed survey age compositions \code{[n_regions x n_years x
#'   n_seas x n_obs_ages x n_sexes x n_srv_fleets]} (required), as counts or proportions
#'   (with proportions, supply \code{ISS_SrvAgeComps}). Ages are the observed ages of the
#'   ageing error matrix.
#' @param UseSrvAgeComps Indicator for whether to fit each age composition
#'   \code{[n_regions x n_years x n_seas x n_srv_fleets]} (required).
#' @param ObsSrvLenComps Observed survey length compositions \code{[n_regions x n_years x
#'   n_seas x n_lens x n_sexes x n_srv_fleets]} (required), where the length bins are the
#'   model's, or the columns of \code{LenBinMap} when given. Only checked when
#'   \code{fit_lengths = 1}.
#' @param UseSrvLenComps Indicator for whether to fit each length composition
#'   \code{[n_regions x n_years x n_seas x n_srv_fleets]} (required).
#' @param ISS_SrvAgeComps Input sample sizes for the age compositions \code{[n_regions x
#'   n_years x n_seas x n_sexes x n_srv_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsSrvAgeComps} following the composition type).
#' @param ISS_SrvLenComps Input sample sizes for the length compositions \code{[n_regions x
#'   n_years x n_seas x n_sexes x n_srv_fleets]} (default = \code{NULL}, summed from
#'   \code{ObsSrvLenComps} following the composition type).
#' @param SrvAgeComps_LikeType Likelihood for the age compositions, one value per fleet
#'   (required). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{999}): Not fit
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'     \item \code{"iid-Logistic-Normal"} (\code{2}): Logistic normal, iid
#'     \item \code{"1d-Logistic-Normal"} (\code{3}): Logistic normal, AR1 across bins
#'     \item \code{"2d-Logistic-Normal"} (\code{4}): Logistic normal, AR1 across bins and
#'       correlated across sexes
#'     \item \code{"iid-Logistic-Normal-miss0"} (\code{5}),
#'       \code{"1d-Logistic-Normal-miss0"} (\code{6}), \code{"2d-Logistic-Normal-miss0"}
#'       (\code{7}): The logistic normal forms with empty bins dropped
#'   }
#'   The \code{miss0} forms drop empty bins (rather than adding \code{addtocomp}) and divide
#'   their sd by the square root of the input sample size, and one-step-ahead residuals are
#'   not available for them. The 2d forms need compositions joint across sexes
#'   (\code{"spltRjntS"}).
#' @param SrvLenComps_LikeType Likelihood for the length compositions, with the same options
#'   as \code{SrvAgeComps_LikeType} (required).
#' @param SrvAgeComps_Type Age composition type by year and fleet, given as
#'   \code{"<type>_Year_x-y_Fleet_f"}, where \code{x} and \code{y} are year indices and
#'   \code{y} may be \code{"terminal"} (required). Options:
#'   \itemize{
#'     \item \code{"agg"}: Aggregated across regions and sexes
#'     \item \code{"spltRspltS"}: Split by region and sex
#'     \item \code{"spltRjntS"}: Split by region, joint across sexes
#'     \item \code{"none"}: Not fit
#'   }
#'   For example, \code{c("spltRjntS_Year_1-10_Fleet_1", "agg_Year_11-terminal_Fleet_1")}.
#'   Every year of every fleet must be covered.
#' @param SrvLenComps_Type Length composition type by year and fleet, in the same form as
#'   \code{SrvAgeComps_Type} (required).
#' @param ObsSrvAgeComps_pop Observed population-specific survey age compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}). Required when any \code{UseSrvAgeComps_pop = 1}.
#' @param UseSrvAgeComps_pop Indicator for whether to fit each population-specific age
#'   composition \code{[n_pop x n_regions x n_years x n_seas x n_srv_fleets]}
#'   (default = all \code{0}).
#' @param ISS_SrvAgeComps_pop Input sample sizes for the population-specific age
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsSrvAgeComps_pop}).
#' @param ObsSrvLenComps_pop Observed population-specific survey length compositions
#'   \code{[n_pop x n_regions x n_years x n_seas x n_lens x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}). Required when \code{fit_lengths = 1} and any
#'   \code{UseSrvLenComps_pop = 1}.
#' @param UseSrvLenComps_pop Indicator for whether to fit each population-specific length
#'   composition \code{[n_pop x n_regions x n_years x n_seas x n_srv_fleets]}
#'   (default = all \code{0}).
#' @param ISS_SrvLenComps_pop Input sample sizes for the population-specific length
#'   compositions \code{[n_pop x n_regions x n_years x n_seas x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsSrvLenComps_pop}).
#' @param SrvAgeComps_pop_LikeType Likelihood for the population-specific age compositions,
#'   with the same options as \code{SrvAgeComps_LikeType} (default = \code{"none"} for every
#'   fleet).
#' @param SrvLenComps_pop_LikeType Likelihood for the population-specific length
#'   compositions, with the same options as \code{SrvAgeComps_LikeType}
#'   (default = \code{"none"} for every fleet).
#' @param SrvAgeComps_pop_Type Population-specific age composition type, in the same form as
#'   \code{SrvAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param SrvLenComps_pop_Type Population-specific length composition type, in the same form
#'   as \code{SrvAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param srv_idx_ages Ages that contribute to each fleet's index, as a list with one
#'   element per fleet (age indices, or \code{NULL} for all ages) or an array
#'   \code{[n_ages x n_srv_fleets]} of 0/1 weights (default = \code{NULL}, all ages). The
#'   compositions are not affected. Restricting a fleet to one age gives an index of that
#'   age alone, such as an age-1 acoustic index.
#' @param SrvAgeComps_bins Age bins each fleet's age compositions are fit over, as a list
#'   with one element per fleet (bin indices, or \code{NULL} for all bins) or an array
#'   \code{[n_obs_ages x n_srv_fleets]} of 0/1 weights (default = \code{NULL}, all bins).
#'   Bins are the observed ages, after any ageing error. The observed and expected
#'   compositions are both renormalized over the bins kept, and each fleet must keep at
#'   least two bins. For compositions joint across sexes, the bins are dropped from each
#'   sex, so the sex ratio is the ratio within the bins kept.
#' @param SrvLenComps_bins Length bins each fleet's length compositions are fit over, as in
#'   \code{SrvAgeComps_bins} (default = \code{NULL}, all bins). Bins are the observed length
#'   bins, after any \code{LenBinMap}.
#' @param Srv_caal_bins Age bins each fleet's conditional age-at-length data are fit over,
#'   as in \code{SrvAgeComps_bins} and applied to every length bin (default = \code{NULL},
#'   all bins).
#' @param SrvAgeComps_pop_bins Age bins each fleet's population-specific age compositions
#'   are fit over, as in \code{SrvAgeComps_bins} (default = \code{NULL}, all bins).
#' @param SrvLenComps_pop_bins Length bins each fleet's population-specific length
#'   compositions are fit over, as in \code{SrvLenComps_bins} (default = \code{NULL}, all
#'   bins).
#' @param SrvIdx_LikeType Likelihood for each fleet's index (default = \code{"lognormal"}
#'   for every fleet). Options:
#'   \itemize{
#'     \item \code{"lognormal"} (\code{0}): Lognormal, with standard errors on the log scale
#'     \item \code{"normal"} (\code{1}): Normal, on the arithmetic scale
#'     \item \code{"mvn"} (\code{2}): Multivariate normal on the arithmetic scale, with a
#'       fixed covariance from \code{SrvIdx_Cov}
#'   }
#'   One-step-ahead residuals are only available for lognormal fleets. The
#'   population-specific index uses the same likelihood, except under \code{"mvn"}, where it
#'   stays lognormal.
#' @param SrvIdx_seas_Type Whether the survey index is fit by season or once a year in a
#'   seasonal model, one value for all fleets or one per fleet (default = \code{NULL},
#'   \code{"spltSeas"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"spltSeas"} (\code{0}): Fit in the season of the observation
#'     \item \code{"aggSeas"} (\code{1}): Prediction summed over the seasons of the year and
#'       fit to one observation
#'   }
#'   Under \code{"aggSeas"}, the observation sits in one season, and only that season can be
#'   turned on in each region and year of the matching \code{Use} array. The same options
#'   apply to the other \code{_seas_Type} arguments.
#' @param SrvIdx_pop_seas_Type Whether the population-specific survey index is fit by season
#'   or once a year, with the same options as \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param SrvIdxAA_seas_Type Whether the survey index at age observations are fit by season
#'   or once a year, with the same options as \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param SrvIdxAA_pop_seas_Type Whether the population-specific survey index at age
#'   observations are fit by season or once a year, with the same options as
#'   \code{SrvIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param SrvAgeComps_seas_Type Whether the survey age compositions are fit by season or
#'   once a year, with the same options as \code{SrvIdx_seas_Type} (default = \code{NULL},
#'   \code{"spltSeas"}).
#' @param SrvAgeComps_pop_seas_Type Whether the population-specific survey age compositions
#'   are fit by season or once a year, with the same options as \code{SrvIdx_seas_Type}
#'   (default = \code{NULL}, \code{"spltSeas"}).
#' @param SrvLenComps_seas_Type Whether the survey length compositions are fit by season or
#'   once a year, with the same options as \code{SrvIdx_seas_Type} (default = \code{NULL},
#'   \code{"spltSeas"}).
#' @param SrvLenComps_pop_seas_Type Whether the population-specific survey length
#'   compositions are fit by season or once a year, with the same options as
#'   \code{SrvIdx_seas_Type} (default = \code{NULL}, \code{"spltSeas"}).
#' @param SrvLenComps_sel Whether length-based selectivity is applied at age or at length,
#'   for each fleet (default = \code{"age"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"age"} (\code{0}): Selectivity applied at age, then fish are spread over
#'       lengths
#'     \item \code{"length"} (\code{1}): Fish spread over lengths first, then selectivity
#'       applied at length, so the longer fish of an age are selected more often
#'   }
#'   Requires length-based survey selectivity, and uses the survey's own age-length key at
#'   \code{t_srv}.
#' @param srv_waa_selected Indicator for whether a biomass index uses the mean weight of the
#'   fish the survey selects at each age,
#'   \eqn{\sum_l P(l \mid a) s(l) w(l) / \sum_l P(l \mid a) s(l)}, rather than the
#'   population mean weight, for each fleet (default = \code{0} for every fleet). Requires
#'   weight at age from a growth model and length-based survey selectivity.
#' @param SrvIdx_Cov Fixed covariance matrices for \code{"mvn"} fleets, as a list with one
#'   element per fleet (\code{NULL} for other fleets) (default = \code{NULL}). Each matrix
#'   is square, with one row per fitted observation, ordered as they appear in that fleet's
#'   \code{UseSrvIdx} (region varying fastest, then year, then season).
#' @param SrvIdx_Corr Correlation between any two index observations of each \code{"mvn"}
#'   fleet \code{[n_srv_fleets]}, from 0 to less than 1, and \code{NA} for fleets that use
#'   \code{SrvIdx_Cov} (default = \code{NULL}). The covariance is built from this and
#'   \code{ObsSrvIdx_SE}, on the arithmetic scale.
#' @param ObsSrv_caal Observed conditional age-at-length \code{[n_regions x n_years x n_seas
#'   x n_caal_lens x n_obs_ages x n_sexes x n_srv_fleets]} (default = \code{NULL}, no CAAL
#'   data). Each length row is the age composition of the fish aged from that length bin.
#' @param UseSrv_caal Indicator for whether to fit each length bin \code{[n_regions x
#'   n_years x n_seas x n_caal_lens x n_srv_fleets]} (default = \code{NULL}). Length bins
#'   with no aged fish are skipped.
#' @param ISS_Srv_caal Input sample sizes, the number of fish aged in each length bin
#'   \code{[n_regions x n_years x n_seas x n_caal_lens x n_sexes x n_srv_fleets]}
#'   (default = \code{NULL}, summed from \code{ObsSrv_caal}).
#' @param Srv_caal_LikeType Likelihood for the conditional age-at-length data, one value per
#'   fleet (default = \code{"none"} for every fleet). Options:
#'   \itemize{
#'     \item \code{"none"} (\code{999}): Not fit
#'     \item \code{"Multinomial"} (\code{0}): Multinomial
#'     \item \code{"Dirichlet-Multinomial"} (\code{1}): Dirichlet-multinomial
#'   }
#'   The logistic normal forms are not available, since each length bin's age sample is
#'   generally small with many zeros.
#' @param Srv_caal_Type Conditional age-at-length composition type, in the same form as
#'   \code{SrvAgeComps_Type} (default = \code{"none"} for every fleet and year).
#' @param ... Starting values for the overdispersion and correlation parameters.
#'
#' @return Updated \code{input_list} with survey index and composition data, parameters and
#'   mapping.
#'
#' @export Setup_Mod_SrvIdx_and_Comps
#' @importFrom stringr str_detect
#' @family Model Setup
Setup_Mod_SrvIdx_and_Comps <- function(input_list,
                                       ObsSrvIdx,
                                       ObsSrvIdx_SE,
                                       UseSrvIdx,
                                       ObsSrvIdxAA = NULL,
                                       UseSrvIdxAA = NULL,
                                       ObsSrvIdxAA_SE = NULL,
                                       ObsSrvIdxAA_pop = NULL,
                                       UseSrvIdxAA_pop = NULL,
                                       ObsSrvIdxAA_pop_SE = NULL,
                                       sigmaSrvIdxAA_key = NULL,
                                       sigmaSrvIdxAA_spec = "est",
                                       sigmaSrvIdxAA_pop_key = NULL,
                                       sigmaSrvIdxAA_pop_spec = "est",
                                       SrvIdxAA_Type = "spltRaggS",
                                       SrvIdxAA_pop_Type = "spltRaggS",
                                       SrvIdxAA_LikeType = "lognormal",
                                       SrvIdxAA_pop_LikeType = "lognormal",
                                       SrvIdxAA_sigma_form = "none",
                                       SrvIdxAA_pop_sigma_form = "none",
                                       AgeObsCorr_srv_idx = "iid",
                                       AgeObsCorr_srv_idx_pop = "iid",
                                       rho_srv_idx_spec = NULL,
                                       rho_srv_idx_pop_spec = NULL,
                                       sigmaSrvIdx_spec = "fix",
                                       sigmaSrvIdx_map = NULL,
                                       sigmaSrvIdx_pop_spec = "fix",
                                       sigmaSrvIdx_pop_map = NULL,
                                       ObsSrvIdx_pop = NULL,
                                       ObsSrvIdx_pop_SE = NULL,
                                       UseSrvIdx_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
                                       srv_idx_type,
                                       ObsSrvAgeComps,
                                       UseSrvAgeComps,
                                       ObsSrvLenComps,
                                       UseSrvLenComps,
                                       ISS_SrvAgeComps = NULL,
                                       ISS_SrvLenComps = NULL,
                                       SrvAgeComps_LikeType,
                                       SrvLenComps_LikeType,
                                       SrvAgeComps_Type,
                                       SrvLenComps_Type,
                                       ObsSrvAgeComps_pop = NULL,
                                       UseSrvAgeComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
                                       ISS_SrvAgeComps_pop = NULL,
                                       ObsSrvLenComps_pop = NULL,
                                       UseSrvLenComps_pop = array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_srv_fleets)),
                                       ISS_SrvLenComps_pop = NULL,
                                       SrvAgeComps_pop_LikeType = rep("none", input_list$data$n_srv_fleets),
                                       SrvLenComps_pop_LikeType = rep("none", input_list$data$n_srv_fleets),
                                       SrvAgeComps_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_srv_fleets, sep = ''),
                                       SrvLenComps_pop_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_srv_fleets, sep = ''),
                                       srv_idx_ages = NULL,
                                       SrvAgeComps_bins = NULL,
                                       SrvLenComps_bins = NULL,
                                       Srv_caal_bins = NULL,
                                       SrvAgeComps_pop_bins = NULL,
                                       SrvLenComps_pop_bins = NULL,
                                       SrvIdx_LikeType = rep("lognormal", input_list$data$n_srv_fleets),
                                       SrvIdx_seas_Type = NULL,
                                       SrvIdx_pop_seas_Type = NULL,
                                       SrvIdxAA_seas_Type = NULL,
                                       SrvIdxAA_pop_seas_Type = NULL,
                                       SrvAgeComps_seas_Type = NULL,
                                       SrvAgeComps_pop_seas_Type = NULL,
                                       SrvLenComps_seas_Type = NULL,
                                       SrvLenComps_pop_seas_Type = NULL,
                                       SrvLenComps_sel = rep("age", input_list$data$n_srv_fleets),
                                       srv_waa_selected = rep(0, input_list$data$n_srv_fleets),
                                       SrvIdx_Cov = NULL,
                                       SrvIdx_Corr = NULL,

                                       # Conditional Age-at-Length
                                       ObsSrv_caal = NULL,
                                       UseSrv_caal = NULL,
                                       ISS_Srv_caal = NULL,
                                       Srv_caal_LikeType = rep("none", input_list$data$n_srv_fleets),
                                       Srv_caal_Type = paste("none_Year_1-terminal_Fleet_", 1:input_list$data$n_srv_fleets, sep = ''),
                                       ...
                                       ) {

  messages_list <<- character(0) # string to attach to for printing messages
  starting_values <- list(...)
  if(input_list$store_config) input_list$config$Setup_Mod_SrvIdx_and_Comps <- mget(names(formals()))[-1]

  # options can be names or integer codes, so codes become names here
  srv_idx_type <- convert_to_name(srv_idx_type, c(abd = 0, biom = 1, none = 999), "srv_idx_type")
  SrvAgeComps_LikeType <- convert_to_name(SrvAgeComps_LikeType, comp_like_type_codes, "SrvAgeComps_LikeType")
  SrvLenComps_LikeType <- convert_to_name(SrvLenComps_LikeType, comp_like_type_codes, "SrvLenComps_LikeType")
  SrvAgeComps_pop_LikeType <- convert_to_name(SrvAgeComps_pop_LikeType, comp_like_type_codes, "SrvAgeComps_pop_LikeType")
  SrvLenComps_pop_LikeType <- convert_to_name(SrvLenComps_pop_LikeType, comp_like_type_codes, "SrvLenComps_pop_LikeType")
  Srv_caal_LikeType <- convert_to_name(Srv_caal_LikeType, comp_like_type_codes, "Srv_caal_LikeType")
  SrvLenComps_sel <- convert_to_name(SrvLenComps_sel, c(age = 0, length = 1), "SrvLenComps_sel")

  # Input Validation --------------------------------------------------------

  # Survey Indices
  check_data_dimensions(
    ObsSrvIdx,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvIdx'
  )
  check_data_dimensions(
    ObsSrvIdx_SE,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvIdx_SE'
  )
  check_data_dimensions(
    UseSrvIdx,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'UseSrvIdx'
  )
  if(any(UseSrvIdx_pop == 1)) {
    check_data_dimensions(
      ObsSrvIdx_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_srv_fleets = input_list$data$n_srv_fleets,
      what = 'ObsSrvIdx_pop'
    )
    check_data_dimensions(
      ObsSrvIdx_pop_SE,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_srv_fleets = input_list$data$n_srv_fleets,
      what = 'ObsSrvIdx_pop_SE'
    )
    check_data_dimensions(
      UseSrvIdx_pop,
      n_pop = input_list$data$n_pop,
      n_regions = input_list$data$n_regions,
      n_years = length(input_list$data$years),
      n_seas = input_list$data$n_seas,
      n_srv_fleets = input_list$data$n_srv_fleets,
      what = 'UseSrvIdx_pop'
    )
  }
  if(!all(srv_idx_type %in% c("biom", "abd", "none"))) stop("Invalid specification for srv_idx_type. Should be abd, biom, or none")

  # Survey compositions
  check_data_dimensions(
    ObsSrvAgeComps,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvAgeComps'
  )
  check_data_dimensions(
    UseSrvAgeComps,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'UseSrvAgeComps'
  )
  check_data_dimensions(
    UseSrvLenComps,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'UseSrvLenComps'
  )
  if(input_list$data$fit_lengths == 1) check_data_dimensions(
    ObsSrvLenComps,
    n_seas = input_list$data$n_seas,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_lens = obs_len_bins(input_list),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvLenComps'
  )
  if(!is.null(ISS_SrvAgeComps)) check_data_dimensions(
    ISS_SrvAgeComps,
    n_seas = input_list$data$n_seas,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ISS_SrvAgeComps'
  )
  if(!is.null(ISS_SrvLenComps)) check_data_dimensions(
    ISS_SrvLenComps,
    n_seas = input_list$data$n_seas,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ISS_SrvLenComps'
  )
  check_data_dimensions(SrvAgeComps_LikeType, n_srv_fleets = input_list$data$n_srv_fleets, what = 'SrvAgeComps_LikeType')
  check_data_dimensions(SrvLenComps_LikeType, n_srv_fleets = input_list$data$n_srv_fleets, what = 'SrvLenComps_LikeType')
  check_comp_like_type(SrvAgeComps_LikeType, "SrvAgeComps_LikeType")
  check_comp_like_type(SrvLenComps_LikeType, "SrvLenComps_LikeType")

  # Survey compositions (population-specific)
  if(any(UseSrvAgeComps_pop == 1)) check_data_dimensions(
    ObsSrvAgeComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvAgeComps_pop'
  )
  check_data_dimensions(
    UseSrvAgeComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'UseSrvAgeComps_pop'
  )
  check_data_dimensions(
    UseSrvLenComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_years = length(input_list$data$years),
    n_seas = input_list$data$n_seas,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'UseSrvLenComps_pop'
  )
  if(input_list$data$fit_lengths == 1 && any(UseSrvLenComps_pop == 1)) check_data_dimensions(
    ObsSrvLenComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_lens = obs_len_bins(input_list),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ObsSrvLenComps_pop'
  )
  if(!is.null(ISS_SrvAgeComps_pop)) check_data_dimensions(
    ISS_SrvAgeComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ISS_SrvAgeComps_pop'
  )
  if(!is.null(ISS_SrvLenComps_pop)) check_data_dimensions(
    ISS_SrvLenComps_pop,
    n_pop = input_list$data$n_pop,
    n_regions = input_list$data$n_regions,
    n_seas = input_list$data$n_seas,
    n_years = length(input_list$data$years),
    n_sexes = input_list$data$n_sexes,
    n_srv_fleets = input_list$data$n_srv_fleets,
    what = 'ISS_SrvLenComps_pop'
  )
  check_data_dimensions(SrvAgeComps_pop_LikeType, n_srv_fleets = input_list$data$n_srv_fleets, what = 'SrvAgeComps_pop_LikeType')
  check_data_dimensions(SrvLenComps_pop_LikeType, n_srv_fleets = input_list$data$n_srv_fleets, what = 'SrvLenComps_pop_LikeType')
  check_comp_like_type(SrvAgeComps_pop_LikeType, "SrvAgeComps_pop_LikeType")
  check_comp_like_type(SrvLenComps_pop_LikeType, "SrvLenComps_pop_LikeType")

  # checking to make sure defaults are not applied
  if(any(UseSrvAgeComps_pop == 1)) {
    if(is.null(ObsSrvAgeComps_pop)) stop("ObsSrvAgeComps_pop is NULL, but UseSrvAgeComps_pop contains 1s!")
    if(any(str_detect(SrvAgeComps_pop_LikeType, "none"))) warning("SrvAgeComps_pop_LikeType has nones, but UseSrvAgeComps_pop contains 1s! Please verify!")
    if(any(str_detect(SrvAgeComps_pop_Type, "none"))) warning("SrvAgeComps_pop_Type has nones, but UseSrvAgeComps_pop contains 1s! Please verify!")
  }

  if(any(UseSrvLenComps_pop == 1)) {
    if(is.null(ObsSrvLenComps_pop)) stop("ObsSrvLenComps_pop is NULL, but UseSrvAgeComps_pop contains 1s!")
    if(any(str_detect(SrvLenComps_pop_LikeType, "none"))) warning("SrvLenComps_pop_LikeType has nones, but UseSrvAgeComps_pop contains 1s! Please verify!")
    if(any(str_detect(SrvLenComps_pop_Type, "none"))) warning("SrvLenComps_pop_Type has nones, but UseSrvAgeComps_pop contains 1s! Please verify!")
  }

  # Survey Index Options ----------------------------------------------------

  srv_idx_type_vals <- array(NA, dim = c(input_list$data$n_srv_fleets))
  for(f in 1:input_list$data$n_srv_fleets) {
    if(srv_idx_type[f] == 'biom') srv_idx_type_vals[f] <- 1 # biomass
    if(srv_idx_type[f] == 'abd') srv_idx_type_vals[f] <- 0 # abundance
    if(srv_idx_type[f] == 'none') srv_idx_type_vals[f] <- 999 # none
    collect_message(paste("Survey Index", "for survey fleet", f, "specified as:" , srv_idx_type[f]))
  } # end f loop


  # Survey Age Composition Options ------------------------------------------

  comp_srvage_like_vals <- vector()
  for(f in 1:input_list$data$n_srv_fleets) {
    if(SrvAgeComps_LikeType[f] == 'none') comp_srvage_like_vals <- c(comp_srvage_like_vals, 999)
    if(SrvAgeComps_LikeType[f] == "Multinomial") comp_srvage_like_vals <- c(comp_srvage_like_vals, 0)
    if(SrvAgeComps_LikeType[f] == "Dirichlet-Multinomial") comp_srvage_like_vals <- c(comp_srvage_like_vals, 1)
    if(SrvAgeComps_LikeType[f] == "iid-Logistic-Normal") comp_srvage_like_vals <- c(comp_srvage_like_vals, 2)
    if(SrvAgeComps_LikeType[f] == "1d-Logistic-Normal") comp_srvage_like_vals <- c(comp_srvage_like_vals, 3)
    if(SrvAgeComps_LikeType[f] == "2d-Logistic-Normal") comp_srvage_like_vals <- c(comp_srvage_like_vals, 4)
    if(SrvAgeComps_LikeType[f] == "iid-Logistic-Normal-miss0") comp_srvage_like_vals <- c(comp_srvage_like_vals, 5)
    if(SrvAgeComps_LikeType[f] == "1d-Logistic-Normal-miss0") comp_srvage_like_vals <- c(comp_srvage_like_vals, 6)
    if(SrvAgeComps_LikeType[f] == "2d-Logistic-Normal-miss0") comp_srvage_like_vals <- c(comp_srvage_like_vals, 7)
    collect_message(paste("Survey Age Composition Likelihoods", "for survey fleet", f, "specified as:" , SrvAgeComps_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_srvage_like_vals, "SrvAgeComps_LikeType")

  # Specifying composition type
  SrvAgeComps_Type_Mat <- parse_year_fleet_spec(
    SrvAgeComps_Type, "SrvAgeComps_Type", input_list$data$n_srv_fleets, length(input_list$data$years),
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_srvage_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Specifying composition likelihood for population-specific data
  comp_srvage_pop_like_vals <- vector()
  for(f in 1:input_list$data$n_srv_fleets) {
    if(SrvAgeComps_pop_LikeType[f] == 'none') comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 999)
    if(SrvAgeComps_pop_LikeType[f] == "Multinomial") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 0)
    if(SrvAgeComps_pop_LikeType[f] == "Dirichlet-Multinomial") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 1)
    if(SrvAgeComps_pop_LikeType[f] == "iid-Logistic-Normal") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 2)
    if(SrvAgeComps_pop_LikeType[f] == "1d-Logistic-Normal") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 3)
    if(SrvAgeComps_pop_LikeType[f] == "2d-Logistic-Normal") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 4)
    if(SrvAgeComps_pop_LikeType[f] == "iid-Logistic-Normal-miss0") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 5)
    if(SrvAgeComps_pop_LikeType[f] == "1d-Logistic-Normal-miss0") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 6)
    if(SrvAgeComps_pop_LikeType[f] == "2d-Logistic-Normal-miss0") comp_srvage_pop_like_vals <- c(comp_srvage_pop_like_vals, 7)
    collect_message(paste("Population Survey Age Composition Likelihoods", "for survey fleet", f, "specified as:" , SrvAgeComps_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_srvage_pop_like_vals, "SrvAgeComps_pop_LikeType")

  # Specifying composition type
  SrvAgeComps_pop_Type_Mat <- parse_year_fleet_spec(
    SrvAgeComps_pop_Type, "SrvAgeComps_pop_Type", input_list$data$n_srv_fleets, length(input_list$data$years),
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_srvage_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Survey Length Composition Options ---------------------------------------

  comp_srvlen_like_vals <- vector()
  for(f in 1:input_list$data$n_srv_fleets) {
    if(SrvLenComps_LikeType[f] == 'none') comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 999)
    if(SrvLenComps_LikeType[f] == "Multinomial") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 0)
    if(SrvLenComps_LikeType[f] == "Dirichlet-Multinomial") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 1)
    if(SrvLenComps_LikeType[f] == "iid-Logistic-Normal") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 2)
    if(SrvLenComps_LikeType[f] == "1d-Logistic-Normal") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 3)
    if(SrvLenComps_LikeType[f] == "2d-Logistic-Normal") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 4)
    if(SrvLenComps_LikeType[f] == "iid-Logistic-Normal-miss0") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 5)
    if(SrvLenComps_LikeType[f] == "1d-Logistic-Normal-miss0") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 6)
    if(SrvLenComps_LikeType[f] == "2d-Logistic-Normal-miss0") comp_srvlen_like_vals <- c(comp_srvlen_like_vals, 7)
    collect_message(paste("Survey Length Composition Likelihoods", "for survey fleet", f, "specified as:" , SrvLenComps_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_srvlen_like_vals, "SrvLenComps_LikeType")

  SrvLenComps_Type_Mat <- parse_year_fleet_spec(
    SrvLenComps_Type, "SrvLenComps_Type", input_list$data$n_srv_fleets, length(input_list$data$years),
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_srvlen_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # Specifying composition likelihood for population-specific data
  comp_srvlen_pop_like_vals <- vector()
  for(f in 1:input_list$data$n_srv_fleets) {
    if(SrvLenComps_pop_LikeType[f] == 'none') comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 999)
    if(SrvLenComps_pop_LikeType[f] == "Multinomial") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 0)
    if(SrvLenComps_pop_LikeType[f] == "Dirichlet-Multinomial") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 1)
    if(SrvLenComps_pop_LikeType[f] == "iid-Logistic-Normal") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 2)
    if(SrvLenComps_pop_LikeType[f] == "1d-Logistic-Normal") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 3)
    if(SrvLenComps_pop_LikeType[f] == "2d-Logistic-Normal") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 4)
    if(SrvLenComps_pop_LikeType[f] == "iid-Logistic-Normal-miss0") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 5)
    if(SrvLenComps_pop_LikeType[f] == "1d-Logistic-Normal-miss0") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 6)
    if(SrvLenComps_pop_LikeType[f] == "2d-Logistic-Normal-miss0") comp_srvlen_pop_like_vals <- c(comp_srvlen_pop_like_vals, 7)
    collect_message(paste("Population Survey Length Composition Likelihoods", "for survey fleet", f, "specified as:" , SrvLenComps_pop_LikeType[f]))
  } # end f loop

  check_miss0_osa(input_list, comp_srvlen_pop_like_vals, "SrvLenComps_pop_LikeType")

  # Specifying composition type
  SrvLenComps_pop_Type_Mat <- parse_year_fleet_spec(
    SrvLenComps_pop_Type, "SrvLenComps_pop_Type", input_list$data$n_srv_fleets, length(input_list$data$years),
    c(agg = 0, spltRspltS = 1, spltRjntS = 2, none = 999),
    check = function(value, fleet) {
      if(value %in% c("agg", "spltRspltS") && comp_srvlen_pop_like_vals[fleet] %in% c(4, 7)) {
        paste("The 2d logistic normal correlates bins with sexes, so it needs a",
              "composition joint across sexes. Use spltRjntS for this fleet.")
      } else {
        NULL
      }
    })

  # whether length selectivity is applied at length or through the size-age transition. the
  # selectivity setup checks this against what it was given
  if(length(SrvLenComps_sel) != input_list$data$n_srv_fleets || !all(SrvLenComps_sel %in% c("age", "length"))) stop("SrvLenComps_sel must be one of age or length for each survey fleet")
  srv_len_comp_sel_vals <- as.numeric(SrvLenComps_sel == "length")
  for(sf in 1:input_list$data$n_srv_fleets) {
    if(SrvLenComps_sel[sf] == "length") collect_message("Survey length compositions for fleet ", sf, " apply selectivity at length")
  } # end sf loop

  # Survey Weight at Age Options ----------------------------------------------

  if(length(srv_waa_selected) != input_list$data$n_srv_fleets || !all(srv_waa_selected %in% c(0, 1))) stop("srv_waa_selected must be 0 or 1 for each survey fleet")
  if(any(srv_waa_selected == 1) && (is.null(input_list$data$derive_waa) || input_list$data$derive_waa != 1)) stop("srv_waa_selected = 1 needs waa_model = 'wt_len' in Setup_Mod_Biologicals")
  for(sf in which(srv_waa_selected == 1)) {
    collect_message("Survey fleet ", sf, " takes its biomass index on the selection-weighted weight at age")
  } # end sf loop

  # ISS Munging -------------------------------------------------------------

  # Survey Ages
  if(is.null(ISS_SrvAgeComps)) {
    collect_message("No ISS is specified for SrvAgeComps. ISS weighting is calculated by summing up values from ObsSrvAgeComps each year")
    ISS_SrvAgeComps <- array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes, input_list$data$n_srv_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:input_list$data$n_srv_fleets) {
        for(seas in 1:input_list$data$n_seas) {
          # if aggregated across sexes and regions (0)
          if(SrvAgeComps_Type_Mat[y,f] == 0) ISS_SrvAgeComps[1,y,seas,1,f] <- sum(ObsSrvAgeComps[,y,seas,,,f])
          # if split by region and sex
          if(SrvAgeComps_Type_Mat[y,f] == 1) ISS_SrvAgeComps[,y,seas,,f] <- apply(ObsSrvAgeComps[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(SrvAgeComps_Type_Mat[y,f] == 2) ISS_SrvAgeComps[,y,seas,1,f] <- apply(ObsSrvAgeComps[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Survey Lengths
  if(is.null(ISS_SrvLenComps)) {
    collect_message("No ISS is specified for SrvLenComps. ISS weighting is calculated by summing up values from ObsSrvLenComps each year")
    ISS_SrvLenComps <- array(0, dim = c(input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes, input_list$data$n_srv_fleets))
    for(y in seq_along(input_list$data$years)) {
      for(f in 1:input_list$data$n_srv_fleets) {
        for(seas in 1:input_list$data$n_seas) {
          # if aggregated across sexes and regions (0)
          if(SrvLenComps_Type_Mat[y,f] == 0) ISS_SrvLenComps[1,y,seas,1,f] <- sum(ObsSrvLenComps[,y,seas,,,f])
          # if split by region and sex
          if(SrvLenComps_Type_Mat[y,f] == 1) ISS_SrvLenComps[,y,seas,,f] <- apply(ObsSrvLenComps[,y,seas,,,f, drop = FALSE], c(1,4), sum)
          # if split by region, joint by sex
          if(SrvLenComps_Type_Mat[y,f] == 2) ISS_SrvLenComps[,y,seas,1,f] <- apply(ObsSrvLenComps[,y,seas,,,f, drop = FALSE], 1, sum)
        } # end seas loop
      } # end f loop
    } # end y loop
  }

  # Srvery Ages
  if(is.null(ISS_SrvAgeComps_pop)) {
    collect_message("No ISS is specified for pop_SrvAgeComps. ISS weighting is calculated by summing up values from ObsSrvAgeComps_pop each year")
    ISS_SrvAgeComps_pop <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes, input_list$data$n_srv_fleets))
    for(p in 1:input_list$data$n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:input_list$data$n_srv_fleets) {
          for(seas in 1:input_list$data$n_seas) {
            # if aggregated across sexes and regions (0) or joint across sexes
            if(SrvAgeComps_pop_Type_Mat[y,f] == 0) ISS_SrvAgeComps_pop[p,1,y,seas,1,f] <- sum(ObsSrvAgeComps_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(SrvAgeComps_pop_Type_Mat[y,f] == 1) ISS_SrvAgeComps_pop[p,,y,seas,,f] <- apply(ObsSrvAgeComps_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(SrvAgeComps_pop_Type_Mat[y,f] == 2) ISS_SrvAgeComps_pop[p,,y,seas,1,f] <- apply(ObsSrvAgeComps_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }

  # Srvery Lengths
  if(is.null(ISS_SrvLenComps_pop)) {
    collect_message("No ISS is specified for pop_SrvLenComps. ISS weighting is calculated by summing up values from ObsSrvLenComps_pop each year")
    ISS_SrvLenComps_pop <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, length(input_list$data$years), input_list$data$n_seas, input_list$data$n_sexes, input_list$data$n_srv_fleets))
    for(p in 1:input_list$data$n_pop) {
      for(y in seq_along(input_list$data$years)) {
        for(f in 1:input_list$data$n_srv_fleets) {
          for(seas in 1:input_list$data$n_seas) {
            # if aggregated across sexes and regions (0)
            if(SrvLenComps_pop_Type_Mat[y,f] == 0) ISS_SrvLenComps_pop[p,1,y,seas,1,f] <- sum(ObsSrvLenComps_pop[p,,y,seas,,,f])
            # if split by region and sex
            if(SrvLenComps_pop_Type_Mat[y,f] == 1) ISS_SrvLenComps_pop[p,,y,seas,,f] <- apply(ObsSrvLenComps_pop[p,,y,seas,,,f, drop = FALSE], c(2,5), sum)
            # if split by region, joint by sex
            if(SrvLenComps_pop_Type_Mat[y,f] == 2) ISS_SrvLenComps_pop[p,,y,seas,1,f] <- apply(ObsSrvLenComps_pop[p,,y,seas,,,f, drop = FALSE], 2, sum)
          } # end seas loop
        } # end f loop
      } # end y loop
    } # end p loop
  }


  # Populate Data List ------------------------------------------------------

  input_list$data$ISS_SrvAgeComps <- ISS_SrvAgeComps
  input_list$data$ISS_SrvLenComps <- ISS_SrvLenComps
  input_list$data$ISS_SrvAgeComps_pop <- ISS_SrvAgeComps_pop
  input_list$data$ISS_SrvLenComps_pop <- ISS_SrvLenComps_pop

  # whether each data source is fit once a season or once a year as a season total
  n_srv <- input_list$data$n_srv_fleets
  input_list$data$SrvIdx_seas_Type <- parse_seas_agg_spec(SrvIdx_seas_Type, "SrvIdx_seas_Type", n_srv)
  input_list$data$SrvIdx_pop_seas_Type <- parse_seas_agg_spec(SrvIdx_pop_seas_Type, "SrvIdx_pop_seas_Type", n_srv)
  input_list$data$SrvIdxAA_seas_Type <- parse_seas_agg_spec(SrvIdxAA_seas_Type, "SrvIdxAA_seas_Type", n_srv)
  input_list$data$SrvIdxAA_pop_seas_Type <- parse_seas_agg_spec(SrvIdxAA_pop_seas_Type, "SrvIdxAA_pop_seas_Type", n_srv)
  input_list$data$SrvAgeComps_seas_Type <- parse_seas_agg_spec(SrvAgeComps_seas_Type, "SrvAgeComps_seas_Type", n_srv)
  input_list$data$SrvAgeComps_pop_seas_Type <- parse_seas_agg_spec(SrvAgeComps_pop_seas_Type, "SrvAgeComps_pop_seas_Type", n_srv)
  input_list$data$SrvLenComps_seas_Type <- parse_seas_agg_spec(SrvLenComps_seas_Type, "SrvLenComps_seas_Type", n_srv)
  input_list$data$SrvLenComps_pop_seas_Type <- parse_seas_agg_spec(SrvLenComps_pop_seas_Type, "SrvLenComps_pop_seas_Type", n_srv)

  # an aggregated observation is compared against the whole year, so only one season may be fit
  check_seas_agg_use(UseSrvIdx, input_list$data$SrvIdx_seas_Type, "UseSrvIdx")
  check_seas_agg_use(UseSrvIdx_pop, input_list$data$SrvIdx_pop_seas_Type, "UseSrvIdx_pop")
  check_seas_agg_use(UseSrvAgeComps, input_list$data$SrvAgeComps_seas_Type, "UseSrvAgeComps")
  check_seas_agg_use(UseSrvAgeComps_pop, input_list$data$SrvAgeComps_pop_seas_Type, "UseSrvAgeComps_pop")
  check_seas_agg_use(UseSrvLenComps, input_list$data$SrvLenComps_seas_Type, "UseSrvLenComps")
  check_seas_agg_use(UseSrvLenComps_pop, input_list$data$SrvLenComps_pop_seas_Type, "UseSrvLenComps_pop")

  # an aggregated composition is the whole model's, every region summed, kept in region one
  check_agg_comp_regions(UseSrvAgeComps, SrvAgeComps_Type_Mat, "UseSrvAgeComps")
  check_agg_comp_regions(UseSrvAgeComps_pop, SrvAgeComps_pop_Type_Mat, "UseSrvAgeComps_pop")
  check_agg_comp_regions(UseSrvLenComps, SrvLenComps_Type_Mat, "UseSrvLenComps")
  check_agg_comp_regions(UseSrvLenComps_pop, SrvLenComps_pop_Type_Mat, "UseSrvLenComps_pop")

  for(sf in 1:n_srv) {
    if(input_list$data$SrvIdx_seas_Type[sf] == 1) collect_message("Survey index for survey fleet ", sf, " is fit as a season total")
    if(input_list$data$SrvAgeComps_seas_Type[sf] == 1) collect_message("Survey age compositions for survey fleet ", sf, " are fit as a season total")
    if(input_list$data$SrvLenComps_seas_Type[sf] == 1) collect_message("Survey length compositions for survey fleet ", sf, " are fit as a season total")
  } # end sf loop
  # Survey index at age. A fleet fits this or the aggregated index, never both.
  input_list <- do_at_age_data_setup(input_list, ObsSrvIdxAA, UseSrvIdxAA, ObsSrvIdxAA_SE,
                                     "SrvIdxAA", "n_srv_fleets")
  input_list <- do_at_age_data_setup(input_list, ObsSrvIdxAA_pop, UseSrvIdxAA_pop, ObsSrvIdxAA_pop_SE,
                                     "SrvIdxAA", "n_srv_fleets", pop = TRUE)

  use_srv_idx_aa <- rep(0, input_list$data$n_srv_fleets)
  for(sf in 1:input_list$data$n_srv_fleets) {
    if(any(input_list$data$UseSrvIdxAA[,,,,,sf] == 1) ||
       any(input_list$data$UseSrvIdxAA_pop[,,,,,,sf] == 1)) {
      use_srv_idx_aa[sf] <- 1
      if(any(UseSrvIdx[,,,sf] == 1)) {
        stop("Survey fleet ", sf, " has both an aggregated index and an index at age in use. ",
             "A fleet fits one or the other.")
      }
    }
  } # end sf loop
  input_list$data$use_srv_idx_aa <- use_srv_idx_aa

  check_seas_agg_use(input_list$data$UseSrvIdxAA, input_list$data$SrvIdxAA_seas_Type, "UseSrvIdxAA")
  check_seas_agg_use(input_list$data$UseSrvIdxAA_pop, input_list$data$SrvIdxAA_pop_seas_Type, "UseSrvIdxAA_pop")

  # at-age observation error for both data sources. Catchability at age is not set
  # here; it lives in selectivity, through the "nonparfree" form.
  input_list <- do_at_age_type_setup(input_list, SrvIdxAA_Type, "SrvIdxAA", "n_srv_fleets", "UseSrvIdxAA")
  input_list <- do_at_age_type_setup(input_list, SrvIdxAA_pop_Type, "SrvIdxAA", "n_srv_fleets", "UseSrvIdxAA_pop", pop = TRUE)
  input_list <- do_at_age_like_setup(input_list, SrvIdxAA_LikeType, SrvIdxAA_sigma_form, "SrvIdxAA", "n_srv_fleets")
  input_list <- do_at_age_like_setup(input_list, SrvIdxAA_pop_LikeType, SrvIdxAA_pop_sigma_form, "SrvIdxAA", "n_srv_fleets", pop = TRUE)

  input_list <- do_age_corr_setup(input_list, AgeObsCorr_srv_idx, "srv_idx", "n_srv_fleets",
                                  "UseSrvIdxAA", starting_values, rho_srv_idx_spec)
  input_list <- do_age_corr_setup(input_list, AgeObsCorr_srv_idx_pop, "srv_idx", "n_srv_fleets",
                                  "UseSrvIdxAA_pop", starting_values, rho_srv_idx_pop_spec, pop = TRUE)

  input_list <- do_key_mapping(input_list, sigmaSrvIdxAA_key,
                               at_age_sigma_spec(sigmaSrvIdxAA_spec, SrvIdxAA_sigma_form, any(use_srv_idx_aa == 1)),
                               "ln_sigmaSrvIdxAA", "n_srv_fleets", "UseSrvIdxAA", starting_values)
  input_list <- do_key_mapping(input_list, sigmaSrvIdxAA_pop_key,
                               at_age_sigma_spec(sigmaSrvIdxAA_pop_spec, SrvIdxAA_pop_sigma_form,
                                                 any(input_list$data$UseSrvIdxAA_pop == 1)),
                               "ln_sigmaSrvIdxAA_pop", "n_srv_fleets", "UseSrvIdxAA_pop",
                               starting_values, pop = TRUE)

  input_list$data$ObsSrvIdx <- ObsSrvIdx
  input_list$data$ObsSrvIdx_SE <- ObsSrvIdx_SE
  input_list$data$UseSrvIdx <- UseSrvIdx
  input_list$data$ObsSrvIdx_pop <- ObsSrvIdx_pop
  input_list$data$ObsSrvIdx_pop_SE <- ObsSrvIdx_pop_SE
  input_list$data$UseSrvIdx_pop <- UseSrvIdx_pop
  input_list$data$ObsSrvAgeComps <- ObsSrvAgeComps
  input_list$data$UseSrvAgeComps <- UseSrvAgeComps
  input_list$data$ObsSrvLenComps <- ObsSrvLenComps
  input_list$data$UseSrvLenComps <- UseSrvLenComps
  input_list$data$ObsSrvAgeComps_pop <- ObsSrvAgeComps_pop
  input_list$data$UseSrvAgeComps_pop <- UseSrvAgeComps_pop
  input_list$data$ObsSrvLenComps_pop <- ObsSrvLenComps_pop
  input_list$data$UseSrvLenComps_pop <- UseSrvLenComps_pop
  input_list$data$SrvAgeComps_LikeType <- comp_srvage_like_vals
  input_list$data$SrvLenComps_LikeType <- comp_srvlen_like_vals
  input_list$data$SrvAgeComps_pop_LikeType <- comp_srvage_pop_like_vals
  input_list$data$SrvLenComps_pop_LikeType <- comp_srvlen_pop_like_vals
  input_list$data$SrvAgeComps_Type <- SrvAgeComps_Type_Mat
  input_list$data$SrvLenComps_Type <- SrvLenComps_Type_Mat
  input_list$data$srv_idx_type <- srv_idx_type_vals
  input_list$data$srv_len_comp_sel <- srv_len_comp_sel_vals
  input_list$data$srv_waa_selected <- srv_waa_selected
  input_list$data$SrvAgeComps_pop_Type <- SrvAgeComps_pop_Type_Mat
  input_list$data$SrvLenComps_pop_Type <- SrvLenComps_pop_Type_Mat

  ## Index age selection and error structure --------------------------------
  if(!all(SrvIdx_LikeType %in% c("lognormal", "normal", "mvn"))) stop("Invalid specification for SrvIdx_LikeType. Should be lognormal, normal, or mvn")
  check_fleet_spec_length(SrvIdx_LikeType, input_list$data$n_srv_fleets, "SrvIdx_LikeType")

  srv_idx_like_vals <- convert_to_numeric(SrvIdx_LikeType, list(lognormal = 0, normal = 1, mvn = 2))
  srv_idx_ages_arr <- parse_bin_subset(srv_idx_ages, length(input_list$data$ages), input_list$data$n_srv_fleets, "srv_idx_ages")

  # build the covariance from the standard errors and correlation
  if(!is.null(SrvIdx_Corr)) {
    if(length(SrvIdx_Corr) != input_list$data$n_srv_fleets) stop("SrvIdx_Corr must have one value per survey fleet (NA for fleets without one).")
    if(is.null(SrvIdx_Cov)) SrvIdx_Cov <- vector("list", input_list$data$n_srv_fleets)
    for(f in 1:input_list$data$n_srv_fleets) {
      if(is.na(SrvIdx_Corr[f])) next
      if(srv_idx_like_vals[f] != 2) stop("SrvIdx_Corr is supplied for survey fleet ", f, ", whose SrvIdx_LikeType is not mvn.")
      if(length(SrvIdx_Cov) >= f && !is.null(SrvIdx_Cov[[f]])) stop("Supply either SrvIdx_Cov or SrvIdx_Corr for survey fleet ", f, ", not both.")
      idx_dim <- dim(UseSrvIdx)[1:3] # region, year, season
      SrvIdx_Cov[[f]] <- build_corr_cov(array(ObsSrvIdx_SE[,,,f], dim = idx_dim), array(UseSrvIdx[,,,f], dim = idx_dim), SrvIdx_Corr[f], f, "SrvIdx")
    } # end f loop
  }

  srv_idx_cov_parsed <- parse_idx_cov(SrvIdx_Cov, srv_idx_like_vals, UseSrvIdx, input_list$data$n_srv_fleets, "SrvIdx_Cov")

  for(f in 1:input_list$data$n_srv_fleets) {
    collect_message(paste("Survey Index likelihood for survey fleet", f, "specified as:", SrvIdx_LikeType[f]))
    if(sum(srv_idx_ages_arr[,f]) != length(input_list$data$ages)) {
      collect_message(paste("Survey Index for survey fleet", f, "is restricted to ages:", paste(which(srv_idx_ages_arr[,f] == 1), collapse = ", ")))
    }
  } # end f loop

  input_list$data$SrvIdx_LikeType <- srv_idx_like_vals
  input_list$data$srv_idx_ages <- srv_idx_ages_arr
  # composition bin restrictions. each data source is indexed on its own observed bins, so age data
  # sources are bounded by the observed age bins and length data sources by the length bins
  n_obs_age_bins <- obs_bin_count(input_list, ObsSrvAgeComps, 4, "age")
  n_obs_len_bins <- obs_bin_count(input_list, ObsSrvLenComps, 4, "len")
  # conditional age-at-length has its own observed age dimension, which need
  # not match the marginal age compositions, so it is measured off its own array
  n_obs_caal_bins <- obs_bin_count(input_list, ObsSrv_caal, 5, "age")
  # population-specific data sources likewise have their own arrays, with the
  # population dimension pushing the bins one place along
  n_obs_age_pop_bins <- obs_bin_count(input_list, ObsSrvAgeComps_pop, 5, "age")
  n_obs_len_pop_bins <- obs_bin_count(input_list, ObsSrvLenComps_pop, 5, "len")
  n_srv <- input_list$data$n_srv_fleets
  input_list$data$SrvAgeComps_bins <- check_comp_bins_min(parse_comp_bins(SrvAgeComps_bins, n_obs_age_bins, n_srv, "SrvAgeComps_bins"), comp_srvage_like_vals, "SrvAgeComps_bins")
  input_list$data$SrvLenComps_bins <- check_comp_bins_min(parse_comp_bins(SrvLenComps_bins, n_obs_len_bins, n_srv, "SrvLenComps_bins"), comp_srvlen_like_vals, "SrvLenComps_bins")
  input_list$data$Srv_caal_bins <- check_comp_bins_min(parse_comp_bins(Srv_caal_bins, n_obs_caal_bins, n_srv, "Srv_caal_bins"), ifelse(Srv_caal_LikeType == "none", 999, 0), "Srv_caal_bins")
  input_list$data$SrvAgeComps_pop_bins <- check_comp_bins_min(parse_comp_bins(SrvAgeComps_pop_bins, n_obs_age_pop_bins, n_srv, "SrvAgeComps_pop_bins"), comp_srvage_pop_like_vals, "SrvAgeComps_pop_bins")
  input_list$data$SrvLenComps_pop_bins <- check_comp_bins_min(parse_comp_bins(SrvLenComps_pop_bins, n_obs_len_pop_bins, n_srv, "SrvLenComps_pop_bins"), comp_srvlen_pop_like_vals, "SrvLenComps_pop_bins")

  # Reconcile the use flags with the restriction, so the fitting likelihood and
  # the residual routines agree on which blocks have data
  UseSrvAgeComps <- drop_empty_fitted_blocks(ObsSrvAgeComps, UseSrvAgeComps, input_list$data$SrvAgeComps_bins, 4, "SrvAgeComps")
  UseSrvLenComps <- drop_empty_fitted_blocks(ObsSrvLenComps, UseSrvLenComps, input_list$data$SrvLenComps_bins, 4, "SrvLenComps")
  UseSrvAgeComps_pop <- drop_empty_fitted_blocks(ObsSrvAgeComps_pop, UseSrvAgeComps_pop, input_list$data$SrvAgeComps_pop_bins, 5, "SrvAgeComps_pop")
  UseSrvLenComps_pop <- drop_empty_fitted_blocks(ObsSrvLenComps_pop, UseSrvLenComps_pop, input_list$data$SrvLenComps_pop_bins, 5, "SrvLenComps_pop")
  # written back over the copies stored before the restriction was known
  input_list$data$UseSrvAgeComps <- UseSrvAgeComps
  input_list$data$UseSrvLenComps <- UseSrvLenComps
  input_list$data$UseSrvAgeComps_pop <- UseSrvAgeComps_pop
  input_list$data$UseSrvLenComps_pop <- UseSrvLenComps_pop

  input_list$data$SrvIdx_Cov <- srv_idx_cov_parsed

  # Populate Parameter List -------------------------------------------------

  # Dispersion parameters for the survey age comps
  input_list$par$ln_SrvAge_theta <- array(0, dim = c(input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets))
  input_list$par$ln_SrvAge_theta <- use_starting_value(input_list$par$ln_SrvAge_theta, starting_values, "ln_SrvAge_theta")

  # logistic normal correlation parameters for survey age comps
  input_list$par$SrvAge_corr_pars <- array(0.01, dim = c(input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets, 2))
  input_list$par$SrvAge_corr_pars <- use_starting_value(input_list$par$SrvAge_corr_pars, starting_values, "SrvAge_corr_pars")

  # aggregated
  input_list$par$ln_SrvAge_theta_agg <- array(0, dim = c(input_list$data$n_srv_fleets))
  input_list$par$ln_SrvAge_theta_agg <- use_starting_value(input_list$par$ln_SrvAge_theta_agg, starting_values, "ln_SrvAge_theta_agg")

  # aggregated correlation parameters
  input_list$par$SrvAge_corr_pars_agg <- array(0.01, dim = c(input_list$data$n_srv_fleets))
  input_list$par$SrvAge_corr_pars_agg <- use_starting_value(input_list$par$SrvAge_corr_pars_agg, starting_values, "SrvAge_corr_pars_agg")

  # Dispersion parameters for survey length comps
  input_list$par$ln_SrvLen_theta <- array(0, dim = c(input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets))
  input_list$par$ln_SrvLen_theta <- use_starting_value(input_list$par$ln_SrvLen_theta, starting_values, "ln_SrvLen_theta")

  # logistic normal correlation parameters for survey length comps
  input_list$par$SrvLen_corr_pars <- array(0.01, dim = c(input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets, 2))
  input_list$par$SrvLen_corr_pars <- use_starting_value(input_list$par$SrvLen_corr_pars, starting_values, "SrvLen_corr_pars")

  # aggregated
  input_list$par$ln_SrvLen_theta_agg <- array(0, dim = c(input_list$data$n_srv_fleets))
  input_list$par$ln_SrvLen_theta_agg <- use_starting_value(input_list$par$ln_SrvLen_theta_agg, starting_values, "ln_SrvLen_theta_agg")

  input_list$par$SrvLen_corr_pars_agg <- array(0.01, dim = c(input_list$data$n_srv_fleets))
  input_list$par$SrvLen_corr_pars_agg <- use_starting_value(input_list$par$SrvLen_corr_pars_agg, starting_values, "SrvLen_corr_pars_agg")

  # Dispersion parameters for the population survey age comps
  input_list$par$ln_SrvAge_pop_theta <- array(0, dim = c(input_list$data$n_pop, input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets))
  input_list$par$ln_SrvAge_pop_theta <- use_starting_value(input_list$par$ln_SrvAge_pop_theta, starting_values, "ln_SrvAge_pop_theta")

  # logistic normal correlation parameters for population survey age comps
  input_list$par$SrvAge_pop_corr_pars <- array(0.01, dim = c(input_list$data$n_pop,input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets, 2))
  input_list$par$SrvAge_pop_corr_pars <- use_starting_value(input_list$par$SrvAge_pop_corr_pars, starting_values, "SrvAge_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_SrvAge_pop_theta_agg <- array(0, dim = c(input_list$data$n_pop,input_list$data$n_srv_fleets))
  input_list$par$ln_SrvAge_pop_theta_agg <- use_starting_value(input_list$par$ln_SrvAge_pop_theta_agg, starting_values, "ln_SrvAge_pop_theta_agg")

  # aggregated population correlation parameters
  input_list$par$SrvAge_pop_corr_pars_agg <- array(0.01, dim = c(input_list$data$n_pop,input_list$data$n_srv_fleets))
  input_list$par$SrvAge_pop_corr_pars_agg <- use_starting_value(input_list$par$SrvAge_pop_corr_pars_agg, starting_values, "SrvAge_pop_corr_pars_agg")

  # Dispersion parameters for population survey length comps
  input_list$par$ln_SrvLen_pop_theta <- array(0, dim = c(input_list$data$n_pop,input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets))
  input_list$par$ln_SrvLen_pop_theta <- use_starting_value(input_list$par$ln_SrvLen_pop_theta, starting_values, "ln_SrvLen_pop_theta")

  # logistic normal correlation parameters for population survey length comps
  input_list$par$SrvLen_pop_corr_pars <- array(0.01, dim = c(input_list$data$n_pop,input_list$data$n_regions, input_list$data$n_sexes, input_list$data$n_srv_fleets, 2))
  input_list$par$SrvLen_pop_corr_pars <- use_starting_value(input_list$par$SrvLen_pop_corr_pars, starting_values, "SrvLen_pop_corr_pars")

  # aggregated population pars
  input_list$par$ln_SrvLen_pop_theta_agg <- array(0, dim = c(input_list$data$n_pop,input_list$data$n_srv_fleets))
  input_list$par$ln_SrvLen_pop_theta_agg <- use_starting_value(input_list$par$ln_SrvLen_pop_theta_agg, starting_values, "ln_SrvLen_pop_theta_agg")

  input_list$par$SrvLen_pop_corr_pars_agg <- array(0.01, dim = c(input_list$data$n_pop, input_list$data$n_srv_fleets))
  input_list$par$SrvLen_pop_corr_pars_agg <- use_starting_value(input_list$par$SrvLen_pop_corr_pars_agg, starting_values, "SrvLen_pop_corr_pars_agg")


  # Survey index observation error stuff
  input_list$par$ln_sigmaSrvIdx <- rep(log(0.01), input_list$data$n_srv_fleets)
  input_list$par$ln_sigmaSrvIdx <- use_starting_value(input_list$par$ln_sigmaSrvIdx, starting_values, "ln_sigmaSrvIdx")

  input_list$par$ln_sigmaSrvIdx_pop <- rep(log(0.01), input_list$data$n_srv_fleets)
  input_list$par$ln_sigmaSrvIdx_pop <- use_starting_value(input_list$par$ln_sigmaSrvIdx_pop, starting_values, "ln_sigmaSrvIdx_pop")
  sigmaIdx_specs <- c("fix", "est_additive", "est_quadrature", "est_replace")
  for(spec_name in c("sigmaSrvIdx_spec", "sigmaSrvIdx_pop_spec")) {
    spec_value <- get(spec_name)
    if(!spec_value %in% sigmaIdx_specs) stop(spec_name, " is '", spec_value, "', which is not recognized. Valid options: ",
                                    paste(sigmaIdx_specs, collapse = ", "))
  } # end spec_name loop

  sigmaIdx_forms <- list(fix = 0, est_additive = 1, est_quadrature = 2, est_replace = 3)
  input_list$data$sigmaSrvIdx_form <- convert_to_numeric(sigmaSrvIdx_spec, sigmaIdx_forms)
  input_list$data$sigmaSrvIdx_pop_form <- convert_to_numeric(sigmaSrvIdx_pop_spec, sigmaIdx_forms)

  # Check sigma is not estimated if using MVN index
  if(sigmaSrvIdx_spec != "fix" && any(srv_idx_like_vals == 2)) {
    stop("sigmaSrvIdx_spec is '", sigmaSrvIdx_spec, "' but survey fleet(s) ",
         paste(which(srv_idx_like_vals == 2), collapse = ", "),
         " use a multivariate normal index likelihood, which takes its scale from ",
         "SrvIdx_Cov and ignores the standard deviation. Fix the estimated sigma for ",
         "those fleets through sigmaSrvIdx_map, or use a lognormal or normal likelihood.")
  }

  # Mapping Options ---------------------------------------------------------

  input_list <- do_sigmaIdx_mapping(input_list, sigmaSrvIdx_spec, "n_srv_fleets",
                                    "ln_sigmaSrvIdx", sigmaSrvIdx_map)
  input_list <- do_sigmaIdx_mapping(input_list, sigmaSrvIdx_pop_spec, "n_srv_fleets",
                                    "ln_sigmaSrvIdx_pop", sigmaSrvIdx_pop_map)

  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "SrvAge", fleet_field = "n_srv_fleets")
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "SrvLen", fleet_field = "n_srv_fleets")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "SrvAge", fleet_field = "n_srv_fleets")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "SrvLen", fleet_field = "n_srv_fleets")

  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "SrvAge", has_pop = TRUE, fleet_field = "n_srv_fleets")
  input_list <- do_comp_theta_mapping(input_list, comp_prefix = "SrvLen", has_pop = TRUE, fleet_field = "n_srv_fleets")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "SrvAge", has_pop = TRUE, fleet_field = "n_srv_fleets")
  input_list <- do_comp_corr_pars_mapping(input_list, comp_prefix = "SrvLen", has_pop = TRUE, fleet_field = "n_srv_fleets")

  # Conditional Age-at-Length --------------------------------------------------
  input_list <- setup_caal_source(
    input_list,
    ObsCAAL = ObsSrv_caal,
    UseCAAL = UseSrv_caal,
    ISS_CAAL = ISS_Srv_caal,
    CAAL_LikeType = Srv_caal_LikeType,
    CAAL_Type = Srv_caal_Type,
    fleet_type = "Srv"
  )

  # Print Messages ----------------------------------------------------------
  if(input_list$verbose) {
    for(msg in messages_list) {
      message(msg)
    } # end msg loop
  }

  return(input_list)

} # end function
