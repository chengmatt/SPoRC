# Stage 2 of 3: objective function
#
# Evaluates selectivity at age or length for every parametric and non parametric form the package
# supports, including the time varying ones.

# Selectivity Curves --------------------------------------------------------

#' A selectivity parameter in one year
#'
#' Returns the parameter times \code{exp(dev)}, or the parameter plus \code{dev} when the
#' deviations for that parameter are added on the natural scale.
#'
#' @param value Parameter on the natural scale (e.g., the age at 50\% selection).
#' @param dev Deviation for that year.
#' @param additive Whether the deviation is added (\code{TRUE}) or multiplied as
#'   \code{exp(dev)} (\code{FALSE}).
#'
#' @return The parameter value in that year.
#'
#' @keywords internal
sel_par_dev = function(value, dev, additive) {
  if(additive) return(value + dev)
  return(value * exp(dev))
} # end function

#' Calculate selectivity
#'
#' Computes selectivity at age or length for one region, year and sex, under any of the
#' parametric, semi-parametric and non-parametric forms, with or without time variation.
#' The equations are in the model equations vignette.
#'
#' @param Selex_Model Selectivity form, as an integer code:
#'   \itemize{
#'     \item \code{"logist1"} (\code{0}): Logistic with b50 and slope
#'     \item \code{"gamma"} (\code{1}): Gamma dome with bin at peak and curvature
#'     \item \code{"exponential"} (\code{2}): Power function, \eqn{1/\text{bin}^{p}}
#'     \item \code{"logist2"} (\code{3}): Logistic with b50 and b95
#'     \item \code{"dbnrml"} (\code{4}): Double normal with a plateau (six parameters)
#'     \item \code{"nonpar"} (\code{5}): Non-parametric on the logit scale, standardized
#'       over years and bins together
#'     \item \code{"asymplogist1"} (\code{6}): Logistic with b50 and slope, scaled by an
#'       asymptote \eqn{\alpha \in (0,1)}
#'     \item \code{"asymplogist2"} (\code{7}): Logistic with b50 and b95, scaled by an
#'       asymptote \eqn{\alpha \in (0,1)}
#'     \item \code{"bicubic"} (\code{8}): Bicubic spline over a grid of bin and year
#'       nodes, with no parameter deviations (\code{TimeVary_Model} 1 or 2)
#'     \item \code{"nonparlog"} (\code{9}): Non-parametric on the log scale, with each
#'       year standardized to a mean of one over \code{sel_norm_bins}
#'     \item \code{"nonparfree"} (\code{10}): Non-parametric on the log scale, not
#'       standardized
#'     \item \code{"desclogist1"} (\code{11}): Descending logistic with b50 and slope
#'     \item \code{"dbllogist1"} (\code{12}): Double logistic, an ascending logistic times
#'       a descending one (not rescaled to peak at one)
#'   }
#' @param TimeVary_Model Time variation, as an integer code:
#'   \itemize{
#'     \item \code{"none"} (\code{0}): None
#'     \item \code{"iid"} (\code{1}): iid deviations on the parameters
#'     \item \code{"rw"} (\code{2}): Random walk deviations on the parameters
#'     \item \code{"3dmarg"} (\code{3}): 3D GMRF deviations (marginal variance) at each
#'       bin
#'     \item \code{"3dcond"} (\code{4}): 3D GMRF deviations (conditional variance) at each
#'       bin
#'     \item \code{"2dar1"} (\code{5}): Separable 2D AR(1) deviations at each bin
#'   }
#' @param pars Selectivity parameters on the transformed scale, in the order each form
#'   takes:
#'   \itemize{
#'     \item \code{0} and \code{11}: \code{c(ln_b50, ln_slope)}
#'     \item \code{1}: \code{c(ln_bmax, ln_delta)}
#'     \item \code{2}: \code{c(ln_power)}
#'     \item \code{3}: \code{c(ln_b50, ln_b95)}
#'     \item \code{4}: \code{c(p1, ..., p6)}, where \code{p1} is the bin the plateau
#'       starts at (on the bin scale), and \code{p5} and \code{p6} give the selectivity at
#'       the first and last bins
#'     \item \code{5}: One logit value per bin
#'     \item \code{6}: \code{c(logit_alpha, ln_b50, ln_k)}
#'     \item \code{7}: \code{c(logit_alpha, ln_b50, ln_b95)}
#'     \item \code{8}: The grid of bin and year nodes, filled by column into an
#'       \code{n_yr_nodes} by \code{n_bin_nodes} matrix
#'     \item \code{9} and \code{10}: One log value per bin
#'     \item \code{12}: \code{c(ln_b50_asc, ln_slope_asc, ln_b50_desc, ln_slope_desc)}
#'   }
#' @param ln_seldevs Log-scale deviations
#'   \code{[n_regions x n_years x n_parameters_or_bins x n_sexes x 1]}. Under
#'   \code{TimeVary_Model} 1 and 2 they apply to the parameters (after exponentiating),
#'   and under 3 to 5 they multiply the curve at each bin. Under \code{Selex_Model} 5, 9
#'   and 10 they are added to the logit or log values at each bin.
#' @param Region Region index.
#' @param Year Year index (absolute), also the row of \code{Wyr_bicubic} used under
#'   \code{Selex_Model = 8}.
#' @param Bin Bins (ages or lengths).
#' @param Sex Sex index.
#' @param Wbin_bicubic Natural cubic spline weights \code{[length(Bin) x n_bin_nodes]}
#'   from \code{\link{Get_Natural_Cubic_Spline_Weights}}, which map the bin nodes to
#'   \code{Bin} (default = \code{NULL}). Only used under \code{Selex_Model = 8}.
#' @param Wyr_bicubic Spline weights \code{[n_yrs_total x n_yr_nodes]}, which map the year
#'   nodes to each model year (default = \code{NULL}). Only used under
#'   \code{Selex_Model = 8}. A single column of ones gives a spline over bins only.
#' @param n_bin_nodes_bicubic,n_yr_nodes_bicubic Number of bin and year nodes for this
#'   fleet and block (default = \code{NULL}, the number of columns of \code{Wbin_bicubic}
#'   and \code{Wyr_bicubic}). Needed when the weight matrices are padded with zeros
#'   because another block shares the array.
#' @param bin_devs Log-scale deviations
#'   \code{[n_regions x n_years x n_bins x n_sexes x 1]} used for the bins in
#'   \code{bin_dev_bins} (default = \code{NULL}).
#' @param bin_dev_bins Bins whose selectivity is \code{exp(bin_devs)} rather than the
#'   functional form (default = \code{NULL}, none). Applied last, after any
#'   standardization.
#' @param sel_norm_bins Bins averaged over when standardizing under \code{Selex_Model = 9}
#'   (default = \code{NULL}, all bins).
#' @param n_sel_bins Bin beyond which selectivity is kept at that bin's value
#'   (default = \code{NULL}, none, as is \code{0}). Applied after the form and its
#'   parameter deviations, and before the bin-level deviations and \code{bin_dev_bins}.
#'   Not used under \code{Selex_Model = 8}.
#' @param apical Height the double normal builds up to and plateaus at
#'   (default = \code{1}). A sex with an apical offset passes
#'   \code{exp(ln_*sel_sex_scale)} here, which leaves the first and last bins in place.
#'   Only used under \code{Selex_Model = 4}.
#' @param dbnrml_raw Whether the double normal's ascending and descending limbs are left
#'   as raw Gaussians built up to \code{apical}, rather than anchored to \code{p5} and
#'   \code{p6} at the first and last bins, as 0 or 1 for each limb
#'   (default = \code{c(0, 0)}).
#' @param dbnrml_startbin Bin the double normal's ascending limb is anchored at
#'   (default = \code{1}, the first bin). With a later bin, \code{p5} is the selectivity
#'   at that bin and each bin \eqn{b} below it takes \eqn{(b / b_{start})^2} times that
#'   value.
#' @param devs_additive Whether each parameter's deviation is added (\code{TRUE},
#'   \code{par + dev}) or multiplied (\code{FALSE}, \code{par * exp(dev)}), one per
#'   parameter in the order of \code{pars} (default = \code{NULL}, all multiplied). Only
#'   used under \code{TimeVary_Model} 1 and 2.
#'
#' @return Selectivity at \code{Bin} on the natural scale. Any standardization across
#'   years is done in \code{\link{Get_Selex_Array}}.
#'
#' @keywords internal
Get_Selex = function(
  Selex_Model,
  TimeVary_Model,
  pars,
  ln_seldevs,
  Region,
  Year,
  Bin,
  Sex,
  Wbin_bicubic = NULL,
  Wyr_bicubic = NULL,
  n_bin_nodes_bicubic = NULL,
  n_yr_nodes_bicubic = NULL,
  bin_devs = NULL,
  bin_dev_bins = NULL,
  sel_norm_bins = NULL,
  n_sel_bins = NULL,
  apical = 1,
  dbnrml_raw = c(0, 0),
  dbnrml_startbin = 1,
  devs_additive = NULL
) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  selex = rep(0, length(Bin)) # Temporary container vector

  # TRUE where a parameter's deviation is added, FALSE where it multiplies. every one multiplies unless told otherwise
  if(is.null(devs_additive)) devs_additive = rep(FALSE, max(length(Bin), 6))

  # a non-parametric form has one parameter per bin, and any beyond those belong to a fleet with more
  if(Selex_Model %in% c(5, 9, 10)) pars = pars[seq_len(min(length(pars), length(Bin)))]

  if(Selex_Model == 0) { # logistic selectivity (b50 and slope)
    # Extract out and exponentiate the parameters here
    b50 = exp(pars[1]) # b50
    k = exp(pars[2]) # slope

    if(TimeVary_Model %in% c(1:2)) {
      b50 = sel_par_dev(b50, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # b50 parameter varying
      k = sel_par_dev(k, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # slope parameter varying
    } # end if iid or random walk

    selex = 1 / (1 + exp(-k * (Bin - b50))) # return parmetric form
  }

  if(Selex_Model == 1) { # gamma dome-shaped selectivity
    # Extract out and exponentiate the parameters here
    bmax = exp(pars[1]) # Bin at max selex
    delta = exp(pars[2]) # slope parameter

    if(TimeVary_Model %in% c(1:2)) {
      bmax = sel_par_dev(bmax, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # bmax parameter varying
      delta = sel_par_dev(delta, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # delta parameter varying
    } # end if iid or random walk

    # Now, calculate/derive power parameter + selex values
    p = (2 * delta^2) / (sqrt(bmax^2 + (4 * delta^2)) + bmax)
    selex = exp((bmax * log(Bin / bmax) + (bmax - Bin)) / p)
  }

  if(Selex_Model == 2) { # power function selectivity
    # Extract out and exponentiate the parameters here
    power = exp(pars[1]) # power parameter

    if(TimeVary_Model %in% c(1:2)) {
      power = sel_par_dev(power, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # power parameter varying
    } # end if iid or random walk

    selex = 1 / Bin^power # return parametric form
  }

  if(Selex_Model == 3) { # logistic selectivity (b50 and b95)

    # Extract out and exponentiate the parameters here
    b50 = exp(pars[1]) # b50
    b95 = exp(pars[2]) # b95

    if(TimeVary_Model %in% c(1:2)) {
      b50 = sel_par_dev(b50, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # b50 parameter varying
      b95 = sel_par_dev(b95, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # b95 parameter varying
    } # end if iid or random walk

    selex = 1 / (1 + 19^((b50 - Bin) / b95)) # 19 b/c 0.95 / (1 - 0.95) return parametric form
  }

  if(Selex_Model == 4) {

    # double normal with plateau. each limb is rescaled by its value at the end bin, so p5 and p6
    # are the selectivities there, with logistic joiners between the limbs and the plateau
    binwidth <- if(length(Bin) > 1) Bin[2] - Bin[1] else 1

    p1trans <- pars[1] # bin at the start of the plateau, on the bin scale
    p2trans <- p1trans + binwidth + (0.99 * max(Bin) - p1trans - binwidth) / (1 + exp(-1.0 * pars[2])) # bin at the end of the plateau
    p3trans <- exp(pars[3]) # ascending width
    p4trans <- exp(pars[4]) # descending width
    p5trans <- 1 / (1 + exp(-1.0 * pars[5])) # selectivity at the first bin
    p6trans <- 1 / (1 + exp(-1.0 * pars[6])) # selectivity at the last bin

    if(TimeVary_Model %in% c(1:2)) {
      p1trans = sel_par_dev(p1trans, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # p1 parameter varying
      p2trans = sel_par_dev(p2trans, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # p2 parameter varying
      p3trans = sel_par_dev(p3trans, ln_seldevs[Region, Year, 3, Sex, 1], devs_additive[3]) # p3 parameter varying
      p4trans = sel_par_dev(p4trans, ln_seldevs[Region, Year, 4, Sex, 1], devs_additive[4]) # p4 parameter varying
      p5trans = sel_par_dev(p5trans, ln_seldevs[Region, Year, 5, Sex, 1], devs_additive[5]) # p5 parameter varying
      p6trans = sel_par_dev(p6trans, ln_seldevs[Region, Year, 6, Sex, 1], devs_additive[6]) # p6 parameter varying
    } # end if iid or random walk

    # construct selectivity function. apical is the height the limbs build up to and the plateau
    # sits at, one for the reference sex; the endpoints are anchors that do not move with it
    startbin <- if(is.null(dbnrml_startbin) || dbnrml_startbin < 1) 1 else dbnrml_startbin
    asc_min <- exp(-((Bin[startbin] - p1trans)^2 / p3trans)) # ascending limb evaluated at the start bin (the first bin by default)
    dsc_min <- exp(-((max(Bin) - p2trans)^2 / p4trans)) # descending limb evaluated at the last bin
    # a raw limb is the Gaussian itself, built up to apical, with no anchoring at
    # the end bin, so p5 or p6 has no role
    if(dbnrml_raw[1] == 1) {
      asc <- apical * exp(-((Bin - p1trans)^2 / p3trans))
    } else {
      asc <- p5trans + (apical - p5trans) * (exp(-((Bin - p1trans)^2 / p3trans)) - asc_min) / (1 - asc_min)
    }
    if(dbnrml_raw[2] == 1) {
      dsc <- apical * exp(-((Bin - p2trans)^2 / p4trans))
    } else {
      dsc <- apical + (p6trans - apical) * (exp(-((Bin - p2trans)^2 / p4trans)) - 1) / (dsc_min - 1)
    }
    join1 <- 1 / (1 + exp(-(20 * (Bin - p1trans) / (1 + abs(Bin - p1trans))))) # joiner between the ascending limb and the plateau
    join2 <- 1 / (1 + exp(-(20 * (Bin - p2trans) / (1 + abs(Bin - p2trans))))) # joiner between the plateau and the descending limb
    selex <- asc * (1 - join1) + join1 * (apical * (1 - join2) + dsc * join2) # return parametric form
    # bins below the start bin fall off as the square of their bin relative to it
    if(startbin > 1) selex[1:(startbin - 1)] <- (Bin[1:(startbin - 1)] / Bin[startbin])^2 * selex[startbin]
  }

  if(Selex_Model == 5) {

    if(TimeVary_Model %in% c(1:2)) {
      pars = pars + ln_seldevs[Region, Year, , Sex, 1] # non-parametric parameters varying
    } # end if iid or random walk
    selex = RTMB::plogis(pars) # non parametric parameters

  } # end if non-parametric selectivity, logit space, standardized across all years

  if(Selex_Model == 6) {

    alpha = RTMB::plogis(pars[1]) # asymptote parameter
    b50 = exp(pars[2]) # b50 parameter
    k = exp(pars[3]) # slope parameter

    if(TimeVary_Model %in% c(1:2)) {
      alpha = sel_par_dev(alpha, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # alpha parameter varying
      b50 = sel_par_dev(b50, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # b50 parameter varying
      k = sel_par_dev(k, ln_seldevs[Region, Year, 3, Sex, 1], devs_additive[3]) # slope parameter varying
    } # end if iid or random walk

    selex = alpha / (1 + exp(-k * (Bin - b50))) # return parmetric form

  } # end if logistic selex with an asymptotic parameter, w/ b50 k parameterization

  if(Selex_Model == 7) {

    alpha = RTMB::plogis(pars[1]) # asymptote parameter
    b50 = exp(pars[2]) # b50 parameter
    b95 = exp(pars[3]) # b95 parameter

    if(TimeVary_Model %in% c(1:2)) {
      alpha = sel_par_dev(alpha, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # alpha parameter varying
      b50 = sel_par_dev(b50, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # b50 parameter varying
      b95 = sel_par_dev(b95, ln_seldevs[Region, Year, 3, Sex, 1], devs_additive[3]) # slope parameter varying
    } # end if iid or random walk

    selex = alpha / (1 + 19^((b50 - Bin) / b95)) # 19 b/c 0.95 / (1 - 0.95) return parametric form

  } # end if logistic selex with an asymptotic parameter, w/ b50 b95 parameterization

  if(Selex_Model == 8) { # bicubic spline (bin node x year node grid); generalizes bicubic, bin-only, and blocked-bin-only cubic spline forms

    n_bin_nodes = if(is.null(n_bin_nodes_bicubic)) ncol(Wbin_bicubic) else n_bin_nodes_bicubic
    n_yr_nodes = if(is.null(n_yr_nodes_bicubic)) ncol(Wyr_bicubic) else n_yr_nodes_bicubic

    # flattened log-selectivity grid -> (n_yr_nodes rows) x (n_bin_nodes cols) matrix
    node_par = matrix(pars[1:(n_yr_nodes * n_bin_nodes)], nrow = n_yr_nodes, ncol = n_bin_nodes)

    # trim Wbin_bicubic/Wyr_bicubic down to this block's true node-column width before
    # multiplying, in case they were zero-padded wider than n_bin_nodes/n_yr_nodes above
    bin_interp = node_par %*% t(Wbin_bicubic[, 1:n_bin_nodes, drop = FALSE]) # spline across bin nodes, evaluated at Bin, for every year node row (n_yr_nodes x length(Bin))
    yr_row = Wyr_bicubic[Year, 1:n_yr_nodes, drop = FALSE] # spline (or constant/blocked) weights across year nodes for this specific Year (1 x n_yr_nodes)
    log_sel = yr_row %*% bin_interp # 1 x length(Bin)

    selex = exp(as.vector(log_sel)) # return spline

  } # end if bicubic spline selectivity

  if(Selex_Model == 9) {

    # Non-parametric on the log scale, standardized so each year's selectivity averages to one across bins.
    if(TimeVary_Model %in% c(1:2)) pars = pars + ln_seldevs[Region, Year, , Sex, 1]
    selex = exp(pars)
    # Figure out which bins to normalize across
    norm_bins = if(is.null(sel_norm_bins) || length(sel_norm_bins) == 0) seq_along(selex) else sel_norm_bins
    selex = selex / mean(selex[norm_bins])

  } # end if non-parametric on the log scale, standardized within year

  if(Selex_Model == 10) {

    # Non-parametric on the log scale with no standardization at all
    if(TimeVary_Model %in% c(1:2)) pars = pars + ln_seldevs[Region, Year, , Sex, 1]
    selex = exp(pars)

  } # end if non-parametric on the log scale, free scale

  if(Selex_Model == 11) {

    b50 = exp(pars[1]) # bin where selectivity has fallen to half
    k = exp(pars[2]) # slope parameter

    if(TimeVary_Model %in% c(1:2)) {
      b50 = sel_par_dev(b50, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # b50 parameter varying
      k = sel_par_dev(k, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # slope parameter varying
    } # end if iid or random walk

    selex = 1 / (1 + exp(k * (Bin - b50))) # one minus the ascending logistic

  } # end if descending logistic selex, w/ b50 k parameterization

  if(Selex_Model == 12) {

    b50_asc = exp(pars[1]) # bin at half selection on the ascending limb
    k_asc = exp(pars[2]) # ascending slope
    b50_desc = exp(pars[3]) # bin at half selection on the descending limb
    k_desc = exp(pars[4]) # descending slope

    if(TimeVary_Model %in% c(1:2)) {
      b50_asc = sel_par_dev(b50_asc, ln_seldevs[Region, Year, 1, Sex, 1], devs_additive[1]) # ascending b50 varying
      k_asc = sel_par_dev(k_asc, ln_seldevs[Region, Year, 2, Sex, 1], devs_additive[2]) # ascending slope varying
      b50_desc = sel_par_dev(b50_desc, ln_seldevs[Region, Year, 3, Sex, 1], devs_additive[3]) # descending b50 varying
      k_desc = sel_par_dev(k_desc, ln_seldevs[Region, Year, 4, Sex, 1], devs_additive[4]) # descending slope varying
    } # end if iid or random walk

    asc = 1 / (1 + exp(-k_asc * (Bin - b50_asc))) # ascending logistic
    desc = 1 / (1 + exp(k_desc * (Bin - b50_desc))) # descending logistic
    selex = asc * desc # not rescaled, so the peak sits below one

  } # end if double logistic selex, w/ b50 k parameterization

  # Hold bins beyond n_sel_bins at the last computed bin's value.
  if(!is.null(n_sel_bins) && n_sel_bins > 0 && n_sel_bins < length(Bin) && Selex_Model != 8) {
    selex[(n_sel_bins + 1):length(Bin)] = selex[n_sel_bins]
  }

  # 3dgmrf model or 2dar1 (sel devs dimensioned as region, year, bin, sex)
  if(TimeVary_Model %in% c(3:5)) selex = selex * exp(ln_seldevs[Region,Year,,Sex, 1]) # varies semi-parametriclly

  # Named bins take a free annual value instead of whatever the form produced.
  # Applied last, so it overrides any within-form standardization
  if(!is.null(bin_dev_bins) && length(bin_dev_bins) > 0) {
    selex[bin_dev_bins] = exp(bin_devs[Region, Year, bin_dev_bins, Sex, 1])
  }

  return(selex)

} # end function

# Selectivity Arrays --------------------------------------------------------

#' Build the selectivity array for one selectivity type
#'
#' Calls \code{\link{Get_Selex}} over regions, years, fleets and sexes for one selectivity
#' type (retention, fishery or survey), and standardizes the result to a mean of one where
#' the form needs it (\code{Selex_Model = 5} or semi-parametric time variation). Fishery,
#' retention and survey selectivity differ only in the data arrays passed in.
#'
#' @param selex_type Whether selectivity is by age (\code{0}) or length (\code{1}).
#' @param bins Bins, \code{ages} when \code{selex_type = 0} and \code{lens} when
#'   \code{selex_type = 1}.
#' @param sel_blocks Selectivity block index \code{[n_regions x n_yrs x n_fleets]}.
#' @param sel_model Selectivity form \code{[n_regions x n_yrs x n_fleets]}, as integer
#'   codes (see \code{\link{Get_Selex}}).
#' @param fixed_sel_pars Fixed effect selectivity parameters
#'   \code{[n_regions x n_pars x n_blocks x n_sexes x n_fleets]}.
#' @param cont_tv_sel Time variation \code{[n_regions x n_fleets]}, as integer codes (see
#'   \code{\link{Get_Selex}}).
#' @param ln_seldevs Selectivity deviations
#'   \code{[n_regions x n_yrs_total x n_bins x n_sexes x n_fleets]}.
#' @param use_fixed_sel Whether each fleet's selectivity is estimated (\code{0}) or taken
#'   from \code{sel_input} (\code{1}), length \code{n_fleets}.
#' @param sel_input Fixed selectivity
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_bins x n_sexes x n_fleets]}.
#' @param bicubic_Wbin,bicubic_Wyr Bicubic spline weights for the bin and year nodes
#'   (\code{Selex_Model = 8} only).
#' @param bicubic_binnodes,bicubic_yrnodes Number of bin and year nodes in each block
#'   \code{[n_regions x n_yrs x n_fleets]} (\code{Selex_Model = 8} only).
#' @param n_pop,n_regions,n_yrs,n_proj_yrs_devs,n_seas,n_ages,n_lens,n_sexes,n_fleets
#'   Model dimensions.
#' @param bin_devs Log-scale deviations that replace selectivity at the bins in
#'   \code{bin_dev_bins} \code{[n_regions x n_yrs_total x n_bins x n_sexes x n_fleets]}
#'   (default = \code{NULL}). See \code{\link{Get_Selex}}.
#' @param bin_dev_bins Bins whose selectivity is taken from \code{bin_devs}, as 0 or 1
#'   \code{[n_bins x n_fleets]} (default = \code{NULL}, none).
#' @param sel_norm_bins Bins averaged over when standardizing under
#'   \code{Selex_Model = 9}, as 0 or 1 \code{[n_bins x n_fleets]} (default = \code{NULL},
#'   all bins).
#' @param sex_par_offset Whether each fleet's parameters for sexes beyond the first are
#'   offsets added to the first sex's parameters on the transformed (usually log) scale,
#'   \code{0} or \code{1} by fleet (default = \code{NULL}, all \code{0}). An offset of
#'   \eqn{\delta} then multiplies the first sex's natural-scale value by \eqn{e^{\delta}},
#'   and an offset of zero gives parameters shared across sexes.
#' @param sex_scale_offset Whether each fleet's curve for sexes beyond the first is
#'   multiplied by \code{exp(sex_scale[region, block, sex, fleet])}, \code{0} or \code{1}
#'   by fleet (default = \code{NULL}, all \code{0}). The scaled curve can exceed one. Not
#'   allowed with the non-parametric forms or semi-parametric time variation, which
#'   standardize the scale away.
#' @param sex_apical_offset Whether each fleet's double normal for sexes beyond the first
#'   builds up to \code{exp(sex_scale[region, block, sex, fleet])} rather than one,
#'   \code{0} or \code{1} by fleet (default = \code{NULL}). The first and last bins stay
#'   where their own parameters put them. Cannot be used with \code{sex_scale_offset} on
#'   the same fleet.
#' @param sex_scale Log-scale curve offsets
#'   \code{[n_regions x n_blocks x n_sexes x n_fleets]}, used when \code{sex_scale_offset}
#'   or \code{sex_apical_offset} is set for a fleet (default = \code{NULL}).
#' @param nselbins Plateau bin \code{[n_regions x n_yrs x n_fleets]} (\code{0} = none),
#'   beyond which selectivity is kept at that bin's value for the parametric forms
#'   (default = \code{NULL}). See \code{n_sel_bins} in \code{\link{Get_Selex}}.
#' @param dbnrml_raw Whether each fleet's double normal limbs are left as raw Gaussians
#'   rather than anchored to \code{p5} and \code{p6}, as 0 or 1 \code{[n_fleets x 2]}
#'   (ascending, descending) (default = \code{NULL}, both anchored). See
#'   \code{\link{Get_Selex}}.
#' @param dbnrml_startbin Bin each fleet's double normal anchors its ascending limb at,
#'   length \code{n_fleets} (default = \code{NULL}, the first bin). See
#'   \code{\link{Get_Selex}}.
#' @param devs_additive Whether each parameter's deviations are added on the natural scale
#'   (\code{1}) or multiplied (\code{0}), \code{[n_pars x n_fleets]}
#'   (default = \code{NULL}, all multiplied). See \code{\link{Get_Selex}}.
#' @param zero_bins Bins each fleet does not select (\code{1}), \code{[n_bins x n_fleets]}
#'   (default = \code{NULL}). These are set to zero last, for fleets whose selectivity is
#'   estimated.
#' @param sel_mean_std Whether each fleet's semi-parametric selectivity is divided by its
#'   mean over all fitted years and bins, \code{0} or \code{1} by fleet (default =
#'   \code{NULL}, \code{1} for every fleet).
#'
#' @return List with \code{same_yr}, the output of \code{\link{get_sel_same_yr}},
#'   \code{sel}, selectivity at age
#'   \code{[n_pop x n_regions x n_yrs_total x n_seas x n_ages x n_sexes x n_fleets]}, and
#'   \code{sel_l}, selectivity at length
#'   \code{[n_regions x n_yrs_total x n_lens x n_sexes x n_fleets]}. Only the array
#'   matching \code{selex_type} is filled. For length-based selectivity, \code{sel} is
#'   filled later through the size-age transition matrix.
#'
#' @keywords internal
Get_Selex_Array = function(selex_type,
                           bins,
                           sel_blocks,
                           sel_model,
                           fixed_sel_pars,
                           cont_tv_sel,
                           ln_seldevs,
                           use_fixed_sel,
                           sel_input,
                           bicubic_Wbin,
                           bicubic_Wyr,
                           bicubic_binnodes,
                           bicubic_yrnodes,
                           n_pop,
                           n_regions,
                           n_yrs,
                           n_proj_yrs_devs,
                           n_seas,
                           n_ages,
                           n_lens,
                           n_sexes,
                           n_fleets,
                           bin_devs = NULL,
                           bin_dev_bins = NULL,
                           sel_norm_bins = NULL,
                           sex_par_offset = NULL,
                           sex_scale_offset = NULL,
                           sex_apical_offset = NULL,
                           sex_scale = NULL,
                           nselbins = NULL,
                           dbnrml_raw = NULL,
                           dbnrml_startbin = NULL,
                           devs_additive = NULL,
                           zero_bins = NULL,
                           sel_mean_std = NULL) {

  "c" <- RTMB::ADoverload("c")
  "[<-" <- RTMB::ADoverload("[<-")

  sel = array(data = 0, dim = c(n_pop, n_regions, n_yrs + n_proj_yrs_devs, n_seas, n_ages, n_sexes, n_fleets)) # age-based selectivity
  sel_l = array(data = 0, dim = c(n_regions, n_yrs + n_proj_yrs_devs, n_lens, n_sexes, n_fleets)) # length-based selectivity

  # first year with the same curve, so a curve that repeats is only computed once
  same_yr = get_sel_same_yr(
    sel_blocks = sel_blocks,
    sel_model = sel_model,
    cont_tv_sel = cont_tv_sel,
    use_fixed_sel = use_fixed_sel,
    bin_dev_bins = bin_dev_bins,
    nselbins = nselbins,
    n_regions = n_regions,
    n_yrs = n_yrs,
    n_proj_yrs_devs = n_proj_yrs_devs,
    n_fleets = n_fleets
  )

  for(r in 1:n_regions) {
    for(y in 1:(n_yrs + n_proj_yrs_devs)) {
      for(f in 1:n_fleets) {

        # copy the curve from the first year that has it
        if(same_yr[r,y,f] < y) {
          if(selex_type == 0) sel[,r,y,,,,f] = sel[,r,same_yr[r,y,f],,,,f]
          if(selex_type == 1) sel_l[r,y,,,f] = sel_l[r,same_yr[r,y,f],,,f]
          next
        }

        y_idx = min(y, n_yrs) # projection years reuse the terminal year's block structure

        # estimating selectivity
        if(use_fixed_sel[f] == 0) {
          for(s in 1:n_sexes) {

            # Extract variables
            sel_blk_idx = sel_blocks[r,y_idx,f] # selectivity block index
            tmp_sel_model = sel_model[r,y_idx,f] # selectivity model
            tmp_n_bin_nodes = bicubic_binnodes[r,y_idx,f] # true bin-node count for this block (Selex_Model == 8 only)
            tmp_n_yr_nodes = bicubic_yrnodes[r,y_idx,f] # true year-node count for this block (Selex_Model == 8 only)

            # Extract out fixed-effect selectivity parameters for a given block. For a sex parameter offset, sexes beyond the first store additive offsets on the first sex's transformed-scale parameters
            tmp_sel_vec = fixed_sel_pars[r,,sel_blk_idx,s,f]
            if(!is.null(sex_par_offset) && s > 1 && sex_par_offset[f] == 1) tmp_sel_vec = fixed_sel_pars[r,,sel_blk_idx,1,f] + tmp_sel_vec

            # Extract bicubic spline interpolation weight matrices for this block
            tmp_Wbin = array(bicubic_Wbin[r,,,sel_blk_idx,f], dim = dim(bicubic_Wbin)[c(2,3)])
            tmp_Wyr = array(bicubic_Wyr[r,,,sel_blk_idx,f], dim = dim(bicubic_Wyr)[c(2,3)])

            # Compute selectivity functional form
            tmp_sel = Get_Selex(Selex_Model = tmp_sel_model, # selectivity model
                                TimeVary_Model = cont_tv_sel[r,f], # time varying model
                                pars = tmp_sel_vec, # fixed effect selectivity parameters
                                ln_seldevs = ln_seldevs[,,,,f, drop = FALSE], # Selectivity deviations
                                Region = r, # region index
                                Year = y, # year index
                                Bin = bins, # bin vector
                                Sex = s, # sex index
                                Wbin_bicubic = tmp_Wbin, # bicubic spline bin-node weight matrix (Selex_Model == 8 only)
                                Wyr_bicubic = tmp_Wyr, # bicubic spline year-node weight matrix (Selex_Model == 8 only)
                                n_bin_nodes_bicubic = tmp_n_bin_nodes, # true bin-node count for this block (Selex_Model == 8 only)
                                n_yr_nodes_bicubic = tmp_n_yr_nodes, # true year-node count for this block (Selex_Model == 8 only)
                                bin_devs = if(is.null(bin_devs)) NULL else bin_devs[,,,,f, drop = FALSE], # this fleet's bin-override deviations
                                bin_dev_bins = if(is.null(bin_dev_bins)) NULL else which(bin_dev_bins[,f] == 1), # bins this fleet overrides
                                sel_norm_bins = if(is.null(sel_norm_bins)) NULL else which(sel_norm_bins[,f] == 1), # bins this fleet standardizes over
                                n_sel_bins = if(is.null(nselbins)) NULL else nselbins[r,y_idx,f], # plateau bin for parametric forms (0 = none)
                                dbnrml_raw = if(is.null(dbnrml_raw)) c(0, 0) else dbnrml_raw[f,], # raw (unanchored) double normal limbs for this fleet
                                dbnrml_startbin = if(is.null(dbnrml_startbin)) 1 else dbnrml_startbin[f], # bin the ascending limb is anchored at
                                devs_additive = if(is.null(devs_additive)) NULL else devs_additive[,f] == 1, # TRUE for each parameter whose deviation is added
                                # a sex with an apical offset builds its limbs up to its own height,
                                # leaving the first and last bins where their own parameters put them
                                apical = if(!is.null(sex_apical_offset) && s > 1 && sex_apical_offset[f] == 1) exp(sex_scale[r,sel_blk_idx,s,f]) else 1
            )

            # For a sex scale offset, sexes beyond the first have a constant log-scale offset on the whole realized curve
            if(!is.null(sex_scale_offset) && s > 1 && sex_scale_offset[f] == 1) tmp_sel = tmp_sel * exp(sex_scale[r,sel_blk_idx,s,f])

            # Compute selectivity
            if(selex_type == 0) {
              for(p in 1:n_pop) {
                for(seas in 1:n_seas) {
                  sel[p,r,y,seas,,s,f] = tmp_sel # age-based selectivity
                } # end seas loop
              } # end p loop
            }
            if(selex_type == 1) sel_l[r,y,,s,f] = tmp_sel # input into length-based selectivity

          } # end s loop
        } else {

          # Input fixed selectivity; sel_input only spans n_yrs, so projection years reuse the terminal year
          if(selex_type == 0) {
            for(p in 1:n_pop) {
              for(seas in 1:n_seas) {
                sel[p,r,y,seas,,,f] = sel_input[p,r,y_idx,seas,,,f] # age-based selectivity
              } # end seas loop
            } # end p loop
          }
          # length-based selectivity has no population or season dimension, so read the first of each
          if(selex_type == 1) sel_l[r,y,,,f] = sel_input[1,r,y_idx,1,,,f]

        } # end if else for whether or not using fixed selex inputs

      } # end f loop
    } # end y loop
  } # end r loop

  # Mean standardizing to help with interpretability, over the fitted years so that projected years do not change them
  for(r in 1:n_regions) {
    for(f in 1:n_fleets) {

      # this fleet's semi-parametric selectivity is not scaled, so its years stay separate
      if(!is.null(sel_mean_std) && sel_mean_std[f] == 0) next

      # Selex_Model 9 standardizes within each year and Selex_Model 10 has its own scale, so both
      # are excluded rather than centered across years and bins
      if((cont_tv_sel[r,f] %in% 3:5 || any(sel_model[r,,f] == 5)) && !any(sel_model[r,,f] %in% c(9, 10))) {
        for(s in 1:n_sexes) {

          if(selex_type == 0) {
            tmp_mean = log(mean(sel[1,r,1:n_yrs,1,,s,f])) # indexing 1 for pop and season because those dims not estimated (depends on growth transition)
            for(p in 1:n_pop) {
              for(seas in 1:n_seas) {
                sel[p,r,,seas,,s,f] = exp(log(sel[p,r,,seas,,s,f]) - tmp_mean)
              } # end seas loop
            } # end p loop
          }
          if(selex_type == 1) sel_l[r,,,s,f] = exp(log(sel_l[r,,,s,f]) - log(mean(sel_l[r,1:n_yrs,,s,f]))) # length-based selectivity

        } # end s loop
      } # end if mean standardizing
    } # end f loop
  } # end r loop

  # bins a fleet does not select at all, set last so no standardization moves them
  if(!is.null(zero_bins)) {
    for(f in 1:n_fleets) {

      if(use_fixed_sel[f] == 1) next # a fixed selectivity is used as given
      fleet_zero = which(zero_bins[,f] == 1)
      if(length(fleet_zero) == 0) next
      if(selex_type == 0) sel[,,,,fleet_zero,,f] = 0 # ages
      if(selex_type == 1) sel_l[,,fleet_zero,,f] = 0 # length bins

    } # end f loop
  }

  return(list(sel = sel, sel_l = sel_l, same_yr = same_yr))

} # end function

#' First year with the same selectivity curve
#'
#' Two years of a region and fleet have the same curve when they are in the same block,
#' with the same form and plateau bin, and nothing varies by year within the block. A
#' fleet with selectivity deviations, a bicubic spline, bins replaced by deviations, or a
#' fixed selectivity keeps every year separate.
#'
#' @param sel_blocks,sel_model,cont_tv_sel,use_fixed_sel,bin_dev_bins,nselbins As in
#'   \code{\link{Get_Selex_Array}}.
#' @param n_regions,n_yrs,n_proj_yrs_devs,n_fleets Model dimensions.
#'
#' @return Year index \code{[n_regions x (n_yrs + n_proj_yrs_devs) x n_fleets]}, equal to
#'   the year itself where no earlier year has the same curve.
#'
#' @keywords internal
get_sel_same_yr = function(sel_blocks, sel_model, cont_tv_sel, use_fixed_sel, bin_dev_bins, nselbins,
                           n_regions, n_yrs, n_proj_yrs_devs, n_fleets) {

  n_all_yrs = n_yrs + n_proj_yrs_devs
  y_idx = pmin(1:n_all_yrs, n_yrs) # projection years reuse the terminal year's block structure
  same_yr = array(0, dim = c(n_regions, n_all_yrs, n_fleets))

  for(r in 1:n_regions) {
    for(f in 1:n_fleets) {

      varies = cont_tv_sel[r,f] != 0 || # deviations
        use_fixed_sel[f] != 0 || # input by year
        any(sel_model[r,,f] == 8) || # spline over years
        (!is.null(bin_dev_bins) && any(bin_dev_bins[,f] == 1)) # bins replaced by deviations

      if(varies) {
        same_yr[r,,f] = 1:n_all_yrs
      } else {
        plateau = if(is.null(nselbins)) rep(0, n_all_yrs) else nselbins[r,y_idx,f]
        curve = paste(sel_blocks[r,y_idx,f], sel_model[r,y_idx,f], plateau)
        same_yr[r,,f] = match(curve, curve)
      } # end if else for whether the curve varies by year

    } # end f loop
  } # end r loop

  return(same_yr)

} # end function

#' First year with the same size-age transition matrix
#'
#' Growth from a constant curve is the same every year. Growth that varies by year or by
#' cohort keeps every year separate, and matrices given as data are compared.
#'
#' @param growth_model Growth form, \code{0} when size at age is given as data.
#' @param growth_constant Whether the growth model gives every year the same curve.
#' @param SizeAgeTrans,SizeAgeTrans_fleet Size-age transition matrix
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes]}, and by fleet
#'   with fleets last. The first is used when the second is \code{NULL}.
#' @param n_all_yrs Number of years, including any projected years.
#'
#' @return Year index of length \code{n_all_yrs}, equal to the year itself where no
#'   earlier year has the same matrix.
#'
#' @keywords internal
get_key_same_yr = function(growth_model, growth_constant, SizeAgeTrans, SizeAgeTrans_fleet, n_all_yrs) {

  if(growth_model != 0) {
    if(growth_constant) return(rep(1, n_all_yrs))
    return(1:n_all_yrs)
  }

  key = if(is.null(SizeAgeTrans_fleet)) SizeAgeTrans else SizeAgeTrans_fleet
  same_yr = 1:n_all_yrs
  if(inherits(key, "advector") || !length(dim(key)) %in% 7:8) return(same_yr) # not data, so nothing to compare

  first_keys = list() # matrices not seen before, and the year each is from
  first_yrs = NULL
  for(y in seq_len(dim(key)[3])) {
    key_y = if(length(dim(key)) == 7) key[,,y,,,,] else key[,,y,,,,,]
    for(k in rev(seq_along(first_yrs))) { # the latest first, since blocks run together
      if(identical(key_y, first_keys[[k]])) {
        same_yr[y] = first_yrs[k]
        break
      }
    } # end k loop
    if(same_yr[y] == y) {
      first_yrs = c(first_yrs, y)
      first_keys[[length(first_yrs)]] = key_y
    }
  } # end y loop

  return(same_yr)

} # end function

#' First year with the same selectivity at age from length
#'
#' Selectivity at length gives the same selectivity and weight at age in two years when
#' both the curve and the size-age transition matrix are the same.
#'
#' @param key_same_yr Output of \code{\link{get_key_same_yr}}.
#' @param sel_same_yr,ret_same_yr Output of \code{\link{get_sel_same_yr}} for selectivity,
#'   and for retention (default = \code{NULL}, none).
#'
#' @return Year index, with the dimensions of \code{sel_same_yr}.
#'
#' @keywords internal
get_age_sel_same_yr = function(key_same_yr, sel_same_yr, ret_same_yr = NULL) {

  same_yr = sel_same_yr
  for(r in seq_len(dim(sel_same_yr)[1])) {
    for(f in seq_len(dim(sel_same_yr)[3])) {
      ret_yr = if(is.null(ret_same_yr)) 0 else ret_same_yr[r,,f]
      both = paste(key_same_yr, sel_same_yr[r,,f], ret_yr)
      same_yr[r,,f] = match(both, both)
    } # end f loop
  } # end r loop

  return(same_yr)

} # end function

# Retention at Age ----------------------------------------------------------

#' Retention at age from retention at length
#'
#' Returns the share of the fish a fleet takes at each age that it keeps. A fleet that
#' selects by length does not take the average fish of an age, so retention is averaged
#' over the lengths it takes,
#' \eqn{\sum_l P(l \mid a) s(l) r(l) / \sum_l P(l \mid a) s(l)}, and selectivity at age
#' times retention at age is then the catch kept length by length,
#' \eqn{\sum_l P(l \mid a) s(l) r(l)}. A fleet that selects by age takes the average fish
#' of each age, and its retention at age is \eqn{\sum_l P(l \mid a) r(l)}. Used by the
#' model and the simulator.
#'
#' @param key Age-length key \eqn{P(l \mid a)} \code{[n_lens x n_ages]}.
#' @param ret_l Retention at length, of length \code{n_lens}.
#' @param sel_l Selectivity at length, of length \code{n_lens} (default = \code{NULL}, for
#'   a fleet that selects by age).
#'
#' @return Retention at age, of length \code{n_ages}.
#'
#' @keywords internal
get_ret_at_age = function(key, ret_l, sel_l = NULL) {

  average = as.vector(ret_l %*% key) # over every fish of the age
  if(is.null(sel_l)) return(average) # selectivity at age takes the average fish

  taken = as.vector(sel_l %*% key) # share of the age the fleet takes
  kept = as.vector((sel_l * ret_l) %*% key) # share of the age it takes and keeps

  # the small constant leaves an age the fleet takes none of at its average, rather than zero over zero
  return((kept + 1e-20 * average) / (taken + 1e-20))

} # end function
