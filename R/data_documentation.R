# Package data Roxygen documentation for the example datasets shipped in data/. No code.

#' Sablefish data for single region case study
#'
#' A dataset containing the necessary elements for the Alaska sablefish case study.
#'
#' @format A list with multiple components needed for the single region sablefish model
#' @source 2024 Federal Alaska Sablefish Assessment
"sgl_rg_sable_data"

#' Sablefish data for multi region (5 area) case study
#'
#' A dataset containing the necessary elements for the Alaska sablefish spatial case study.
#'
#' @format A list with multiple components needed for the multi (5) region sablefish model
#' @source Cheng et al. 2025, Fish and Fisheries; Panmictic Panacea? Demonstrating Good Practices for Developing Spatial Stock Assessments through Application to Alaska Sablefish (Anoplopoma fimbria)
"mlt_rg_sable_data"

#' EBS Walleye Pollock data for single region case study
#'
#' A dataset containing the necessary elements for the EBS Walleye Pollock case study.
#'
#' @format A list with multiple components needed for the single region walleye pollock model
#' @source 2024 Federal EBS Walleye Pollock Assessment
"sgl_rg_ebswp_data"

#' EBS walleye pollock data for the Rceattle case study
#'
#' A data list containing inputs for the September 2026 eastern Bering Sea walleye
#' pollock base model (Model 26.0), 1964 to 2024 at ages 1 to 15 (plus group). Data include
#' catch, age compositions and an early CPUE index from one fishery, bottom trawl and
#' acoustic trawl survey indices and age compositions, the acoustic vessels of opportunity
#' index, and the acoustic age 1 index (\code{inputs}). The estimates \code{Rceattle}
#' returns for the same inputs (\code{rceattle}) are also included, which are used to start
#' and check the bridge.
#'
#' @format Data list containing inputs and outputs for the 2026 EBS Pollock Assessment
#' @source Ianelli, J., Wassermann, S., McCarthy, A., McGilliard, C., Siddon, E.,
#'   Shotwell, K., Adams, G., Lauffenburger, N. 2026. 2026 Assessment of Eastern
#'   Bering Sea Walleye Pollock. North Pacific Fishery Management Council.
"sgl_rg_ebswp_m26_data"

#' Sablefish data for multi region (3 area) case study
#'
#' A dataset containing the necessary elements for the Alaska sablefish spatial case study.
#'
#' @format A list with multiple components needed for the multi (3) region sablefish model
#' @source Cheng et al. 2025, Fish and Fisheries; Panmictic Panacea? Demonstrating Good Practices for Developing Spatial Stock Assessments through Application to Alaska Sablefish (Anoplopoma fimbria)
"three_rg_sable_data"


#' Sablefish report for single region case study
#'
#' A report containing results for the Alaska sablefish case study.
#'
#' @format Report file from the single region sablefish case study
#' @source 2024 Federal Alaska Sablefish Assessment
"sgl_rg_sable_rep"

#' Sablefish report for 5 region case study
#'
#' A report containing results for the spatial Alaska sablefish case study.
#'
#' @format Report file from the 5 region sablefish case study
#' @source Cheng et al. 2025, Fish and Fisheries; Panmictic Panacea? Demonstrating Good Practices for Developing Spatial Stock Assessments through Application to Alaska Sablefish (Anoplopoma fimbria)
"mlt_rg_sable_rep"

#' Sablefish report for 3 region case study
#'
#' A report containing results for the spatial Alaska sablefish case study.
#'
#' @format Report file from the 3 region sablefish case study
#' @source Cheng et al. 2025, Fish and Fisheries; Panmictic Panacea? Demonstrating Good Practices for Developing Spatial Stock Assessments through Application to Alaska Sablefish (Anoplopoma fimbria)
"three_rg_sable_rep"

#' BSAI blackspotted and rougheye rockfish data for single region case study
#'
#' A data list containing inputs for the BSAI blackspotted and rougheye rockfish case
#' study (dimensions, biologicals, catch, indices and compositions), together with the ADMB
#' maximum likelihood estimates and derived quantities used to check the bridge.
#'
#' @format A list with components \code{inputs} (model dimensions and data), \code{mle}
#'   (ADMB maximum likelihood estimates), and \code{admb} (ADMB derived quantities and
#'   likelihood components for bridge comparison)
"sgl_rg_rebs_data"

#' GOA northern rockfish data for single region case study
#'
#' A data list containing inputs for the GOA northern rockfish case study (dimensions,
#' biologicals, catch, indices and compositions), together with the ADMB maximum likelihood
#' estimates, derived quantities and likelihood components used to check the bridge.
#'
#' @format A list with model inputs at the top level, \code{mle} (ADMB maximum likelihood
#'   estimates), and \code{admb} (ADMB derived quantities and likelihood components for
#'   bridge comparison)
#' @source 2024 Federal GOA Northern Rockfish Assessment
"sgl_rg_goa_nork_data"

#' BSAI northern rockfish data for single region case study
#'
#' A data list containing inputs for the BSAI northern rockfish case study (dimensions,
#' biologicals, catch, indices and compositions), together with the ADMB maximum likelihood
#' estimates, derived quantities and likelihood components used to check the bridge.
#'
#' @format A list with model inputs at the top level, \code{mle} (ADMB maximum likelihood
#'   estimates), and \code{admb} (ADMB derived quantities and likelihood components for
#'   bridge comparison)
#' @source 2023 Federal BSAI Northern Rockfish Assessment
"sgl_rg_bsai_nork_data"

#' BSAI Pacific ocean perch data for single region case study
#'
#' A data list containing inputs for the BSAI Pacific ocean perch case study (dimensions,
#' biologicals, catch, two survey indices and compositions), together with the ADMB maximum
#' likelihood estimates, derived quantities and likelihood components used to check the
#' bridge.
#'
#' @format A list with model inputs at the top level, \code{mle} (ADMB maximum likelihood
#'   estimates), and \code{admb} (ADMB derived quantities and likelihood components for
#'   bridge comparison)
#' @source 2024 Federal BSAI Pacific Ocean Perch Assessment
"sgl_rg_bsai_pop_data"

#' BSAI Atka mackerel data for single region case study
#'
#' A data list containing inputs for the BSAI Atka mackerel case study (dimensions,
#' biologicals, catch, survey index and compositions), together with the AMAK maximum
#' likelihood estimates, derived quantities and likelihood components used to check the
#' bridge.
#'
#' @format A list with model inputs at the top level, \code{mle} (AMAK maximum likelihood
#'   estimates), and \code{amak} (AMAK derived quantities and likelihood components for
#'   bridge comparison)
#' @source 2024 Federal BSAI Atka Mackerel Assessment, Model 16.0b
"sgl_rg_bsai_atka_data"

#' West Coast sablefish data for single region case study
#'
#' A data list containing inputs for the 2025 West Coast sablefish case study (dimensions,
#' biologicals, catch, four survey indices, a recruitment index, and sexed and unsexed
#' compositions), together with the assessment's selectivity parameters and time blocks,
#' maximum likelihood estimates, and derived quantities and likelihood components used to
#' check the bridge.
#'
#' @format A list with model inputs at the top level, \code{sel_fish}, \code{sel_srv} and
#'   \code{sel_male} (the assessment's double normal selectivity parameters, which of them
#'   are estimated, and which blocks share one), \code{mle} (the assessment's maximum
#'   likelihood estimates, read from its parameter file at twelve significant digits), and
#'   \code{ss3} (derived quantities and likelihood components for bridge comparison)
#' @source 2025 Pacific Fishery Management Council West Coast Sablefish Assessment
"sgl_rg_wc_sablefish_data"

#' GOA rex sole bridge data (Model 25.1)
#'
#' A data list containing inputs for the 2025 Gulf of Alaska rex sole assessment (Model
#' 25.1), which has two regions with growth estimated separately in each, survey conditional
#' age-at-length, and an ageing error matrix. The assessment's report quantities
#' (\code{$ss3}) and maximum likelihood estimates (\code{$mle}) are also included, which are
#' used in the rex sole regression test to evaluate SPoRC at the assessment's estimates.
#' Built by \code{dev/rex_bridge/R/build_rex_data.R} from Carey McGilliard's goa_rex
#' repository.
#'
#' @format A named list of observation arrays, biological inputs, the
#'   assessment's configuration, \code{$mle} (parameter values) and \code{$ss3} (report
#'   quantities: numbers at age, spawning biomass, recruitment, total biomass,
#'   catch, indices, growth tables, age-length keys, selectivity, one block of
#'   conditional age-at-length expected values, likelihood components).
#' @source \url{https://github.com/careymcgilliard/goa_rex}
"mlt_rg_goa_rex_data"


#' EBS Pacific cod bridge data (Model 24.1)
#'
#' A data list containing inputs for the 2024 eastern Bering Sea Pacific cod assessment
#' (Model 24.1). The model is single region and single sex, with Richards growth (annual
#' deviations on the length at the young reference age and on K, applied by cohort),
#' length-based double normal selectivity with two fishery blocks and annual deviations on
#' the survey width, compositions on coarser length bins than the population, and two
#' ageing error definitions. The assessment's report quantities (\code{$ss3}), weight and
#' fecundity at age by year (\code{$wtatage}), and maximum likelihood estimates
#' (\code{$mle}) are also included, which are used in the Pacific cod regression test to
#' evaluate SPoRC at the assessment's estimates. Built by
#' \code{dev/pcod_bridge/R/build_pcod_data.R} from the AFSC EBS_PCOD repository.
#'
#' @format A named list of observation arrays, biological inputs, the
#'   assessment's configuration, \code{$LenBinMap} (the population-to-data length bin map),
#'   \code{$MatAA} (maturity at age as the share of the weight at age that
#'   spawns), \code{$wtatage} (weight and fecundity at age by year),
#'   \code{$mle} (parameter values) and \code{$ss3} (report quantities:
#'   numbers at age, spawning biomass, recruitment, total biomass, catch, the
#'   index, growth parameters by year, selectivity at length and age, expected
#'   compositions, likelihood components and deviation penalties).
#' @source \url{https://github.com/afsc-assessments/EBS_PCOD}
"sgl_rg_ebs_pcod_data"

#' BSAI northern rock sole data for single region assessment case study
#'
#' A data list containing inputs for the 2024 BSAI Northern Rock Sole Assessment (flatfish
#' model, Model 24.2), together with the assessment's maximum likelihood estimates and
#' reported outputs. The model is two sex, with sex-specific natural mortality, initial
#' numbers at age estimated freely for each sex, time-varying logistic fishery selectivity
#' with a male offset, and a survey biomass index timed in July with survey compositions
#' timed at January 1.
#'
#' @format Data list for single region northern rock sole assessment
#' @source McGilliard, C. R., Palsson, W., Haehn, R. 2024. Assessment of the northern rock sole stock in the Bering Sea and Aleutian Islands. North Pacific Fishery Management Council, Anchorage, AK.
"sgl_rg_bsai_nrs_data"

#' Northeast Arctic cod data for the SAM case study
#'
#' A data list containing inputs for the Northeast Arctic cod assessment fit with the
#' State-space Assessment Model (SAM), 1946 to 2024 at ages 3 to 15 (plus group). Data
#' include catch at age from one fishery and survey indices at age from five surveys. The
#' estimates SAM returns for the same data are also included, which are used to check the
#' bridge.
#'
#' @format A list with components \code{inputs} (dimensions, weight, maturity and natural
#'   mortality at age, catch and survey observations at age with their use flags, survey
#'   timing, and SAM's observation error, catchability and F key matrices, shifted to start
#'   at one), \code{sam} (SAM's estimates of log numbers and log F at age, log
#'   catchability, observation and process standard deviations, the F correlation across
#'   ages, spawning biomass and the negative log-likelihood, under compound symmetry in F),
#'   and \code{fit_summary} (SAM's negative log-likelihood under independent, compound
#'   symmetric and AR1 F increments).
#' @source ICES Arctic Fisheries Working Group input files for Northeast Arctic
#'   cod, catches 1946 to 2023 and surveys to 2024, fit with \code{samjr}, the R
#'   implementation of SAM (Nielsen, A., Berg, C. W. 2014. Estimation of
#'   time-varying selectivity in stock assessments using state-space models.
#'   Fisheries Research 158: 96-101).
"sgl_rg_neacod_data"

#' Gulf of Alaska walleye pollock data for the Rceattle case study
#'
#' A data list containing inputs for the two models proposed for the 2026 Gulf of Alaska
#' walleye pollock assessment (models 26a and 26b), 1970 to 2026 at ages 1 to 10 (plus
#' group). Data include catch and age compositions from one fishery, indices and age
#' compositions from four surveys, the covariate used for Shelikof Strait catchability, and
#' the ten ecosystem series used in model 26b. The estimates \code{Rceattle} returns for the
#' same inputs are also included, which are used to check the bridge.
#'
#' @format Data list containing inputs and outputs for the 2026 GOA Pollock Assessment
#' @source Monnahan, C., Adams, G., Lauffenberger, N. 2026. Gulf of Alaska pollock
#'   model updates. Alaska Fisheries Science Center, September 2026.
"sgl_rg_goa_pollock_data"

#' Northern Southeast Inside sablefish data for the TMB case study
#'
#' A data list containing inputs for the 2025 Northern Southeast Inside (NSEI) sablefish
#' assessment of the Alaska Department of Fish and Game, a sex-structured statistical
#' catch-at-age model written in TMB, 1975 to 2025 at ages 2 to 31 (plus group). Data
#' include landed catch, age and length compositions from one fishery, a longline survey
#' index with age and length compositions, a fishery CPUE index, and a mark-recapture
#' abundance index. The estimates the TMB model returns for the same inputs are also
#' included, which are used to check the bridge.
#'
#' @format Data list containing inputs and outputs for the 2025 NSEI sablefish Assessment
#' @source Lambert, A. W., Ehresmann, R. K. 2026. 2026 Northern Southeast Inside
#'   Subdistrict sablefish management plan and stock assessment. Alaska Department
#'   of Fish and Game, Division of Commercial Fisheries, July 2026. Model code
#'   \code{scaa_mod_v23_Aaron2.cpp}, run \code{v23_3f_3s_2016_NEW_FINAL}, at
#'   \url{https://github.com/commfish/seak_sablefish}.
"sgl_rg_nsei_sablefish_data"

#' Dusky data for single region assessment case study
#'
#' A data list containing inputs for the 2024 GOA Dusky Rockfish Assessment
#'
#' @format Data list for single region dusky rockfish assessment
#' @source Omori, K. L., Williams, B. C., Hulson, P.-J., Ferriss, B. 2024. Assessment of the dusky rockfish stock in the Gulf of Alaska. North Pacific Fishery Management Council, Anchorage, AK.
"sgl_rg_dusky_data"

#' Dusky model outputs from single region model
#'
#' A list containing inputs and outputs for the 2024 GOA Dusky Rockfish Assessment
#'
#' @format Data list for single region dusky rockfish assessment
#' @source Omori, K. L., Williams, B. C., Hulson, P.-J., Ferriss, B. 2024. Assessment of the dusky rockfish stock in the Gulf of Alaska. North Pacific Fishery Management Council, Anchorage, AK.
"dusky_rtmb_model"
