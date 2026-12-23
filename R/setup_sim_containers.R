# Stage 1 of 3: model setup
#
# Allocates the arrays the operating model fills in. Called early in the Setup_Sim_* chain so the
# later stages have somewhere to write.

#' Set up containers for the operating model
#'
#' Sets up the zero-filled arrays the operating model writes into, dimensioned from
#' \code{sim_list}. Call after \code{\link{Setup_Sim_Dim}} and before running the
#' operating model.
#'
#' @param sim_list Simulation list from \code{\link{Setup_Sim_Dim}}.
#'
#' @return Updated \code{sim_list} with the containers:
#'   \describe{
#'     \item{Biological}{\code{NAA}, \code{NAA_bef}, \code{NAA_aft} (before and after
#'       fishing) and \code{NAA0} (unfished, for dynamic \eqn{B_0}) \code{[n_pop x n_regions
#'       x (n_yrs + 1) x n_seas x n_ages x n_sexes x n_sims]}, where the extra year holds
#'       the numbers after the final year; \code{ZAA} over \code{n_yrs}; \code{Rec},
#'       \code{SSB}, \code{Dynamic_SSB0}, \code{Total_Biom} and \code{ln_RecDevs}
#'       \code{[n_pop x n_regions x n_yrs x n_sims]}; \code{eff_SSB} \code{[n_pop x n_yrs x
#'       n_sims]}; and \code{ln_InitDevs} \code{[n_pop x n_regions x (n_ages - 1) x n_sexes
#'       x n_sims]}.}
#'     \item{Fishery}{\code{ObsCatch}, \code{TrueCatch}, \code{ObsFishIdx},
#'       \code{TrueFishIdx}, \code{ObsDiscard} and \code{TrueDiscard} \code{[n_regions x
#'       n_yrs x n_seas x n_fish_fleets x n_sims]}; the age and length compositions
#'       (\code{ObsFishAgeComps}, \code{ObsFishLenComps} and their \code{_discard}
#'       versions) and conditional age-at-length (\code{ObsFish_caal}); the at-age data
#'       (\code{TrueCatchAA}, \code{ObsCatchAA}, \code{TrueDiscardAA},
#'       \code{ObsDiscardAA}); and the true catch and discards at age and length
#'       (\code{CAA}, \code{DAA}, \code{CAL}, \code{DAL}) \code{[n_pop x n_regions x n_yrs x
#'       n_seas x n_ages x n_sexes x n_fish_fleets x n_sims]}, with \code{n_lens} in place
#'       of \code{n_ages} for length.}
#'     \item{Survey}{\code{ObsSrvIdx} and \code{TrueSrvIdx} \code{[n_regions x n_yrs x
#'       n_seas x n_srv_fleets x n_sims]}; \code{ObsSrvAgeComps}, \code{ObsSrvLenComps},
#'       \code{ObsSrv_caal}, \code{TrueSrvIdxAA} and \code{ObsSrvIdxAA}; and the true index
#'       at age and length (\code{SrvIAA}, \code{SrvIAL}) \code{[n_pop x n_regions x n_yrs x
#'       n_seas x n_ages x n_sexes x n_srv_fleets x n_sims]}.}
#'   }
#'   The catch, discard, index, composition and at-age containers also have a
#'   population-specific (\code{_pop}) version with a leading \code{n_pop} dimension.
#'
#' @export Setup_Sim_Containers
#' @family Simulation Setup
Setup_Sim_Containers <- function(sim_list) {

  # backwards compatibility for obs lens
  if(is.null(sim_list$n_obs_lens)) sim_list$n_obs_lens <- sim_list$n_lens
  if(is.null(sim_list$n_caal_lens)) sim_list$n_caal_lens <- sim_list$n_lens

  # Biological Containers
  sim_list$NAA_aft = sim_list$NAA_bef = sim_list$NAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs + 1, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims))
  sim_list$NAA0 <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs + 1, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims))
  sim_list$ZAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_sims))
  sim_list$Rec <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
  sim_list$SSB <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
  sim_list$eff_SSB <- array(0, dim = c(sim_list$n_pop, sim_list$n_yrs, sim_list$n_sims))
  sim_list$Dynamic_SSB0 <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
  sim_list$Total_Biom <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
  sim_list$ln_RecDevs <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_sims))
  sim_list$ln_InitDevs <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_ages - 1, sim_list$n_sexes, sim_list$n_sims))

  # Fishery Containers
  # Aggregated (pooled across populations)
  sim_list$ObsCatch <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueCatch <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  aa_fish <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages,
               sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims)
  aa_srv <- c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages,
              sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims)
  sim_list$TrueCatchAA <- array(0, dim = aa_fish)
  sim_list$ObsCatchAA <- array(0, dim = aa_fish)
  sim_list$TrueDiscardAA <- array(0, dim = aa_fish)
  sim_list$ObsDiscardAA <- array(0, dim = aa_fish)
  sim_list$TrueSrvIdxAA <- array(0, dim = aa_srv)
  sim_list$ObsSrvIdxAA <- array(0, dim = aa_srv)
  # population-specific at-age data, never summed over populations
  sim_list$TrueCatchAA_pop <- array(0, dim = c(sim_list$n_pop, aa_fish))
  sim_list$ObsCatchAA_pop <- array(0, dim = c(sim_list$n_pop, aa_fish))
  sim_list$TrueDiscardAA_pop <- array(0, dim = c(sim_list$n_pop, aa_fish))
  sim_list$ObsDiscardAA_pop <- array(0, dim = c(sim_list$n_pop, aa_fish))
  sim_list$TrueSrvIdxAA_pop <- array(0, dim = c(sim_list$n_pop, aa_srv))
  sim_list$ObsSrvIdxAA_pop <- array(0, dim = c(sim_list$n_pop, aa_srv))
  sim_list$ObsFishIdx <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueFishIdx <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishAgeComps <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishLenComps <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  # Conditional age-at-length, one age composition per length bin
  sim_list$ObsFish_caal <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_caal_lens, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsDiscard <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueDiscard <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishAgeComps_discard <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishLenComps_discard <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))

  # Population-specific
  sim_list$ObsCatch_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueCatch_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishIdx_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueFishIdx_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishAgeComps_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishLenComps_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsDiscard_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$TrueDiscard_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishAgeComps_discard_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$ObsFishLenComps_discard_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))

  # True catch-at-age/length (always pop-resolved)
  sim_list$CAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$CAL <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$DAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))
  sim_list$DAL <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_lens, sim_list$n_sexes, sim_list$n_fish_fleets, sim_list$n_sims))

  # Survey Containers
  # Aggregated (pooled across populations)
  sim_list$ObsSrvIdx <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$TrueSrvIdx <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$ObsSrvAgeComps <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$ObsSrvLenComps <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$ObsSrv_caal <- array(0, dim = c(sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_caal_lens, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))

  # Population-specific
  sim_list$ObsSrvIdx_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$TrueSrvIdx_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$ObsSrvAgeComps_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_ages, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$ObsSrvLenComps_pop <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_obs_lens, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))

  # True index-at-age/length (always pop-resolved)
  sim_list$SrvIAA <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_ages, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))
  sim_list$SrvIAL <- array(0, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs, sim_list$n_seas, sim_list$n_lens, sim_list$n_sexes, sim_list$n_srv_fleets, sim_list$n_sims))

  return(sim_list)

} # end function
