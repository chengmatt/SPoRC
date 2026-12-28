# Stage 3 of 3: post fit
#
# Plots and summary tables from a fitted model, read through the extraction layer in diag_fits.R and
# diag_retrospective.R. theme_sablefish is the shared ggplot2 theme.

# Time Series and Selectivity -----------------------------------------------

#' Plot time series across models
#'
#' Plots spawning biomass, dynamic unfished spawning biomass, total biomass, recruitment and
#' fishing mortality time series across one or more SPoRC models, with optional 95\%
#' confidence intervals from the \code{sdreport}.
#'
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}).
#' @param sd_rep List of length \code{n_models} of SPoRC sdreport objects
#'   (\code{RTMB::sdreport(obj)}), used for the standard errors of \code{log_SSB},
#'   \code{log_Dynamic_SSB0}, \code{log_Total_Biom} and \code{log_Rec}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legend.
#' @param do_ci Whether to plot 95\% confidence intervals (default = \code{TRUE}). These are
#'   computed on the log scale, as \code{exp(log(value) +/- 1.96 * se)}, and are not shown
#'   for fishing mortality or in plot 7.
#'
#' @return An unnamed list of seven \code{ggplot} objects:
#'   \enumerate{
#'     \item All quantities, faceted by quantity and region
#'     \item Fishing mortality by season and fleet
#'     \item Recruitment
#'     \item Spawning biomass
#'     \item Total biomass
#'     \item Dynamic unfished spawning biomass
#'     \item Spawning biomass and dynamic unfished spawning biomass on the same panel
#'   }
#'   Each plot is faceted by region, and plots 3 to 6 by population.
#'
#' @export get_ts_plot
#' @family Plotting
#'
#' @examples
#' \dontrun{
#'   plots <- get_ts_plot(
#'     rep        = list(rep1, rep2),
#'     sd_rep     = list(sdrep1, sdrep2),
#'     model_names = c("Base", "Sensitivity"),
#'     do_ci      = TRUE
#'   )
#'   plots[[4]] # SSB time series
#'   plots[[7]] # SSB vs dynamic B0
#' }
get_ts_plot <- function(rep,
                        sd_rep,
                        model_names,
                        do_ci = TRUE
                         ) {

  biom_rec_df <- data.frame() # empty dataframe to bind

  for(i in seq_along(rep)) {

    # Spawning Stock Biomass
    ssb_plot_df <- reshape2::melt(rep[[i]]$SSB) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
      dplyr::bind_cols(se = sd_rep[[i]]$sd[names(sd_rep[[i]]$value) == "log_SSB"]) %>%
      dplyr::mutate(
        lwr = exp(log(value) - 1.96 * se),
        upr = exp(log(value) + 1.96 * se),
        Region = paste("Region", Region),
        Pop = paste("Population", Pop),
        Type = paste(Pop, 'SSB'),
        Model = model_names[i]
      )

    # Dynamic Unfished Spawning Stock Biomass
    ssb0_plot_df <- reshape2::melt(rep[[i]]$Dynamic_SSB0) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
      dplyr::bind_cols(se = sd_rep[[i]]$sd[names(sd_rep[[i]]$value) == "log_Dynamic_SSB0"]) %>%
      dplyr::mutate(lwr = exp(log(value) - 1.96 * se),
                    upr = exp(log(value) + 1.96 * se),
                    Region = paste("Region", Region),
                    Pop = paste("Population", Pop),
                    Type = paste(Pop, 'Dynamic SSB0'),
                    Model = model_names[i])

    # Total Biomass
    totbiom_plot_df <- reshape2::melt(rep[[i]]$Total_Biom) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
      dplyr::bind_cols(se = sd_rep[[i]]$sd[names(sd_rep[[i]]$value) == "log_Total_Biom"]) %>%
      dplyr::mutate(lwr = exp(log(value) - 1.96 * se),
                    upr = exp(log(value) + 1.96 * se),
                    Region = paste("Region", Region),
                    Pop = paste("Population", Pop),
                    Type = paste(Pop, 'Total Biom'),
                    Model = model_names[i])

    # Recruitment
    rec_plot_df <- reshape2::melt(rep[[i]]$Rec) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3) %>%
      dplyr::bind_cols(se = sd_rep[[i]]$sd[names(sd_rep[[i]]$value) == "log_Rec"]) %>%
      dplyr::mutate(lwr = exp(log(value) - 1.96 * se),
                    upr = exp(log(value) + 1.96 * se),
                    Region = paste("Region", Region),
                    Pop = paste("Population", Pop),
                    Type = paste(Pop, 'Recruitment'),
                    Model = model_names[i])

    # Fishing Mortality
    f_plot_df <- reshape2::melt(rep[[i]]$Fmort) %>%
      dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Type = Var4) %>%
      dplyr::mutate(Region = paste("Region", Region),
                    Type = paste("Seas", Seas, "Fleet", Type, "F"),
                    Pop = NA,
                    lwr = NA,
                    upr = NA,
                    se = NA,
                    Model = model_names[i]) %>%
      dplyr::select(-Seas)

    # bind together
    biom_rec_df <- rbind(ssb_plot_df, totbiom_plot_df, rec_plot_df, f_plot_df, biom_rec_df, ssb0_plot_df)
  } # end i loop

  # Plot combined time series
  comb_ts_plot <- ggplot2::ggplot(biom_rec_df,
                             ggplot2::aes(x = Year, y = value, ymin = lwr, ymax = upr, color = factor(Model), fill = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Value', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # fishing mortality
  f_ts_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'Fleet')),
                               ggplot2::aes(x = Year, y = value, color = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Value', color = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # recruitment
  rec_ts_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'Recruitment')),
                                 ggplot2::aes(x = Year, y = value, ymin = lwr, ymax = upr, color = factor(Model), fill = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Recruitment', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # ssb
  ssb_ts_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'SSB'), !stringr::str_detect(Type, 'Dynamic')),
                               ggplot2::aes(x = Year, y = value, ymin = lwr, ymax = upr, color = factor(Model), fill = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Spawning Stock Biomass', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # total biomass
  total_biom_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'Total')),
                      ggplot2::aes(x = Year, y = value, ymin = lwr, ymax = upr, color = factor(Model), fill = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Total Biomass', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # dynamic b0
  ssb0_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'Dynamic')),
                               ggplot2::aes(x = Year, y = value, ymin = lwr, ymax = upr, color = factor(Model), fill = factor(Model))) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_grid(Type ~ Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Unfished Spawning Stock Biomass', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # dynamic b0 and SSB
  ssb_ssb0_plot <- ggplot2::ggplot(biom_rec_df %>% dplyr::filter(stringr::str_detect(Type, 'SSB')),
                               ggplot2::aes(x = Year, y = value, color = factor(Model), linetype = Type)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_wrap(~Region, scales = 'free') +
    ggplot2::labs(x = 'Year', y = 'Spawning Stock Biomass', color = 'Model', fill = 'Model') +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    theme_sablefish()

  # if using confidence intervals
  if(do_ci) {
    comb_ts_plot <- comb_ts_plot + ggplot2::geom_ribbon(alpha = 0.3, color = NA)
    rec_ts_plot <- rec_ts_plot + ggplot2::geom_ribbon(alpha = 0.3, color = NA)
    ssb_ts_plot <- ssb_ts_plot + ggplot2::geom_ribbon(alpha = 0.3, color = NA)
    total_biom_plot <- total_biom_plot + ggplot2::geom_ribbon(alpha = 0.3, color = NA)
    ssb0_plot <- ssb0_plot + ggplot2::geom_ribbon(alpha = 0.3, color = NA)
  }

  return(list(comb_ts_plot, f_ts_plot, rec_ts_plot, ssb_ts_plot, total_biom_plot, ssb0_plot, ssb_ssb0_plot))

} # end function

#' Plot fishery and survey selectivity across models
#'
#' Plots age- or length-based selectivity for all fishery and survey fleets across one or
#' more SPoRC models. When several years are plotted, curves are colored by year, so that
#' time-varying selectivity can be compared across models.
#'
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}).
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used for the linetype legend.
#' @param Selex_Type Whether to plot age- or length-based selectivity (default =
#'   \code{"age"}). Options:
#'   \itemize{
#'     \item \code{"age"}: Age-based selectivity (\code{fish_sel}, \code{srv_sel}), faceted
#'       by population and sex, and by region, fleet and season
#'     \item \code{"length"}: Length-based selectivity (\code{fish_sel_l},
#'       \code{srv_sel_l}), faceted by sex, and by region and fleet. Requires a model with
#'       length-based selectivity
#'   }
#' @param year_indx Year index, or vector of year indices, to plot (default = \code{NULL},
#'   the terminal year).
#'
#' @return An unnamed list of two \code{ggplot} objects: fishery selectivity, then survey
#'   selectivity.
#'
#' @export get_selex_plot
#' @family Plotting
#'
#' @examples
#' \dontrun{
#'   # Terminal year only
#'   plots <- get_selex_plot(list(rep1, rep2), c("Base", "Sensitivity"))
#'
#'   # All years to visualize time-varying selectivity
#'   plots <- get_selex_plot(list(rep1), "Base", Selex_Type = "age", year_indx = 1:40)
#'
#'   plots[[1]] # fishery selectivity
#'   plots[[2]] # survey selectivity
#' }
get_selex_plot <- function(rep, model_names, Selex_Type = 'age', year_indx = NULL) {

  fishsel_plot_df <- data.frame()
  srvsel_plot_df <- data.frame()
  terminal_yr <- 0 # last fitted year of any model, since selectivity also covers projected years

  for(i in seq_along(rep)) {

    terminal_yr <- max(terminal_yr, dim(rep[[i]]$SSB)[3])

    # Get appropriate selectivity components based on type
    fish_sel <- switch(Selex_Type,
                       age = rep[[i]]$fish_sel,
                       length = rep[[i]]$fish_sel_l)

    srv_sel <- switch(Selex_Type,
                      age = rep[[i]]$srv_sel,
                      length = rep[[i]]$srv_sel_l)

    # Define helper for reshaping and annotating
    reshape_and_annotate_age <- function(df, model) {
      return(reshape2::melt(df) %>%
               dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Bin = Var5, Sex = Var6, Fleet = Var7) %>%
               dplyr::mutate(Pop = paste('Pop', Pop),
                             Seas = paste('Seas', Seas),
                             Region = paste("Region", Region),
                             Fleet  = paste("Fleet", Fleet),
                             Sex    = paste("Sex", Sex),
                             Model  = model))
    }

    reshape_and_annotate_len <- function(df, model) {
      return(reshape2::melt(df) %>%
               dplyr::rename(Region = Var1, Year = Var2, Bin = Var3, Sex = Var4, Fleet = Var5) %>%
               dplyr::mutate(Region = paste("Region", Region),
                             Fleet  = paste("Fleet", Fleet),
                             Sex    = paste("Sex", Sex),
                             Model  = model))
    }

    if(Selex_Type == 'age') {
      fishsel_plot_df <- rbind(fishsel_plot_df, reshape_and_annotate_age(fish_sel, model_names[i]))
      srvsel_plot_df  <- rbind(srvsel_plot_df, reshape_and_annotate_age(srv_sel,  model_names[i]))
    } else {
      fishsel_plot_df <- rbind(fishsel_plot_df, reshape_and_annotate_len(fish_sel, model_names[i]))
      srvsel_plot_df  <- rbind(srvsel_plot_df, reshape_and_annotate_len(srv_sel,  model_names[i]))
    }
  } # end i loop

  if(is.null(year_indx)) year_indx <- terminal_yr

  # fishery selectivity plot
  # Set up facet based on selectivity type
  if(Selex_Type == 'age') facet <- ggplot2::facet_grid(Pop + Sex ~ Region + Fleet + Seas)
  if(Selex_Type == 'length') facet <- ggplot2::facet_grid(Sex ~ Region + Fleet)

  fish_sel_plot <- ggplot2::ggplot(
    fishsel_plot_df %>%
      dplyr::filter(Year %in% c(year_indx)),
    ggplot2::aes(x = Bin, y = value, group = interaction(Year, Model), color = Year)
  ) +
    ggplot2::geom_line(ggplot2::aes(linetype = factor(Model)), linewidth = 1.3, alpha = 0.8) +
    facet +
    ggplot2::scale_color_viridis_c() +
    ggplot2::labs(x = 'Bin', y = 'Fishery selectivity', linetype = 'Model', color = 'Year') +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    theme_sablefish() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))

  # survey selectivity plot
  srv_sel_plot <- ggplot2::ggplot(
    srvsel_plot_df %>%
      dplyr::filter(Year %in% c(year_indx)),
    ggplot2::aes(x = Bin, y = value, group = interaction(Year, Model), color = Year)
  ) +
    ggplot2::geom_line(ggplot2::aes(linetype = factor(Model)), linewidth = 1.3, alpha = 0.8) +
    facet +
    ggplot2::scale_color_viridis_c() +
    ggplot2::labs(x = 'Bin', y = 'Survey selectivity', linetype = 'Model', color = 'Year') +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    theme_sablefish() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))

  return(list(fish_sel_plot, srv_sel_plot))

} # end function

# Biology and Data ----------------------------------------------------------

#' Plot biological inputs across models
#'
#' Plots movement, natural mortality, spawning weight-at-age and maturity-at-age in the
#' terminal year across one or more SPoRC models.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}),
#'   used for \code{WAA}, \code{MatAA}, \code{ages}, \code{n_pop} and
#'   \code{do_recruits_move}.
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}), used
#'   for \code{Movement} and \code{natmort}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legend.
#'
#' @return An unnamed list of four elements:
#'   \enumerate{
#'     \item A list of \code{n_pop} movement plots (one per population), faceted by the
#'       region moved to, and by the region moved from and season. The first age is left out
#'       when \code{do_recruits_move = 0}
#'     \item Natural mortality at age
#'     \item Spawning weight-at-age
#'     \item Maturity-at-age
#'   }
#'   Plots 2 to 4 are faceted by region, and by sex and season, with one line type per
#'   population.
#'
#' @export get_biological_plot
#' @family Plotting
#'
#' @examples
#' \dontrun{
#'   plots <- get_biological_plot(
#'     data        = list(data1, data2),
#'     rep         = list(rep1, rep2),
#'     model_names = c("Base", "Sensitivity")
#'   )
#'
#'   plots[[1]][[1]]  # movement plot for population 1
#'   plots[[1]][[2]]  # movement plot for population 2, etc
#'   plots[[2]]       # natural mortality
#'   plots[[3]]       # weight-at-age
#'   plots[[4]]       # maturity-at-age
#' }
get_biological_plot <- function(data,
                                rep,
                                model_names) {

  move_plot_df <- data.frame()
  natmort_plot_df <- data.frame()
  waa_plot_df <- data.frame()
  mataa_plot_df <- data.frame()
  terminal_yr <- 0 # last fitted year of any model, since movement also covers projected years

  for(i in seq_along(rep)) {

    terminal_yr <- max(terminal_yr, length(data[[i]]$years))

    # old reports have no season dim
    rep[[i]]$natmort <- expand_natmort_seasons(rep[[i]]$natmort, data[[i]]$n_seas)

    # Movement
    move_plot_tmp_df <- reshape2::melt(rep[[i]]$Movement) %>%
      dplyr::rename(Pop = pop, Region_From = from, Region_To = to, Seas = seas, Year = years, Age = ages, Sex = sexes) %>%
      {if(data[[i]]$do_recruits_move == 0) dplyr::filter(., Age != min(data[[i]]$ages)) else .} %>%
      dplyr::mutate(Region_From = paste("From Region", Region_From),
                    Region_To = paste("To Region", Region_To),
                    Sex = paste("Sex", Sex),
                    Seas = paste("Seas", Seas),
                    Pop = paste('Population', Pop),
                    Model = model_names[i]
      )

    # Natural Mortality
    natmort_plot_tmp_df <- reshape2::melt(rep[[i]]$natmort) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Age = Var5, Sex = Var6) %>%
      dplyr::mutate(Region = paste("Region", Region),
                    Sex = paste("Sex", Sex),
                    Seas = paste("Seas", Seas),
                    Pop = paste('Population', Pop),
                    Model = model_names[i]
      )

    # Spawning Weight-at-age
    waa_plot_tmp_df <- reshape2::melt(data[[i]]$WAA) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Age = Var5, Sex = Var6) %>%
      dplyr::mutate(Region = paste("Region", Region),
                    Sex = paste("Sex", Sex),
                    Seas = paste("Seas", Seas),
                    Pop = paste('Population', Pop),
                    Model = model_names[i]
      )

    # Maturity at age
    mataa_plot_tmp_df <- reshape2::melt(data[[i]]$MatAA) %>%
      dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Age = Var5, Sex = Var6) %>%
      dplyr::mutate(Region = paste("Region", Region),
                    Sex = paste("Sex", Sex),
                    Seas = paste("Seas", Seas),
                    Pop = paste('Population', Pop),
                    Model = model_names[i]
      )

    # bind all
    move_plot_df <- rbind(move_plot_df, move_plot_tmp_df)
    natmort_plot_df <- rbind(natmort_plot_df, natmort_plot_tmp_df)
    waa_plot_df <- rbind(waa_plot_df, waa_plot_tmp_df)
    mataa_plot_df <- rbind(mataa_plot_df, mataa_plot_tmp_df)
  } # end i loop

  # Movement plot
  move_plot <- list()
  for(i in 1:data[[1]]$n_pop) {
    move_plot[[i]] <- ggplot2::ggplot(move_plot_df %>% dplyr::filter(Year == terminal_yr,
                                                                     Pop == paste("Population", i)),
                                      ggplot2::aes(x = Age, y = value, color = factor(Model), linetype = Sex)) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::facet_grid(Region_To ~ Region_From + Seas) +
      ggplot2::labs(
        x = 'Age',
        y = 'Movement Probabilities',
        color = 'Model',
        linetype = 'Sex',
        title = paste("Population", i)
      ) +
      ggplot2::coord_cartesian(ylim = c(0, 1)) +
      theme_sablefish() +
      ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))
  } # end i loop

  # Natural mortality plot
  natmort_plot <- ggplot2::ggplot(natmort_plot_df %>%
                                    dplyr::filter(Year == max(natmort_plot_df$Year)),
                                  ggplot2::aes(x = Age, y = value, color = factor(Model), linetype = factor(Pop))) +
    ggplot2::geom_line(linewidth = 2) +
    ggplot2::facet_grid(Region ~ Sex + Seas) +
    ggplot2::labs(x = 'Age', y = 'Natural Mortality', color = 'Model', linetype =  'Population') +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    theme_sablefish() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))

  # Weight at age plot
  waa_plot <- ggplot2::ggplot(waa_plot_df %>%
                                dplyr::filter(Year == max(waa_plot_df$Year)),
                              ggplot2::aes(x = Age, y = value, color = factor(Model), linetype = Pop)) +
    ggplot2::geom_line(linewidth = 2) +
    ggplot2::facet_grid(Region ~ Sex + Seas) +
    ggplot2::labs(x = 'Age', y = 'Spawning Weight at Age', color = 'Model', linetype = 'Population') +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    theme_sablefish() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))

  # Maturity plot
  mataa_plot <- ggplot2::ggplot(mataa_plot_df %>%
                                  dplyr::filter(Year == max(mataa_plot_df$Year)),
                                ggplot2::aes(x = Age, y = value, color = factor(Model), linetype = Pop)) +
    ggplot2::geom_line(linewidth = 2) +
    ggplot2::facet_grid(Region ~ Sex + Seas) +
    ggplot2::labs(x = 'Age', y = 'Maturity at Age', color = 'Model', linetype = 'Population') +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    theme_sablefish() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"))

  return(list(move_plot, natmort_plot, waa_plot, mataa_plot))

} # end function

#' Plot the data fitted to across models
#'
#' Plots which data sources were fitted to in each year, region and model, with one point
#' for each year where a source is used (its \code{Use*} indicator equals 1). This can be
#' used to check data availability and compare data structures across models.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}).
#'   The following indicators are read:
#'   \itemize{
#'     \item \code{UseCatch}, \code{UseFishIdx}, \code{UseSrvIdx}, \code{UseFishAgeComps},
#'       \code{UseFishLenComps}, \code{UseSrvAgeComps} and \code{UseSrvLenComps}
#'       \code{[n_regions x n_years x n_seas x n_fleets]}
#'     \item Their population-specific forms (\code{UseFishIdx_pop},
#'       \code{UseFishAgeComps_pop}, etc.), included when any element equals 1
#'     \item \code{conv_tag_release_indicator}, included when \code{use_conv_fish_tagging}
#'       has any 1s
#'   }
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used for the row facets.
#'
#' @return A \code{ggplot} object with year on the x-axis and data source (by population,
#'   season and fleet) on the y-axis, faceted by model and region.
#'
#' @export get_data_fitted_plot
#' @family Plotting
#' @examples
#' \dontrun{
#'   get_data_fitted_plot(
#'     data        = list(data1, data2),
#'     model_names = c("Base", "Sensitivity")
#'   )
#' }
get_data_fitted_plot <- function(data,
                                 model_names
                                 ) {

  data_plot_all_df <- data.frame()
  for(i in seq_along(data)) {

    # Get tag release indicator
    if(any(data[[i]]$use_conv_fish_tagging == 1)) {
      release_indicator <- data[[i]]$conv_tag_release_indicator # region, year and season of each release
      use_tag_indicator <- array(0, dim = c(max(release_indicator[,1]), max(release_indicator[,2]), max(release_indicator[,3])))
      # each release marks its own region, year and season, not every combination of them
      use_tag_indicator[cbind(release_indicator[,1], release_indicator[,2], release_indicator[,3])] <- 1
    }

    # Bind all data indicators together
    data_plot_df <- reshape2::melt(data[[i]]$UseSrvLenComps) %>% # Survey lengths
      dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
      dplyr::mutate(Type = paste('Survey Lengths', "Seas", Seas, "Fleet", Fleet)) %>%

      dplyr::bind_rows(
        # survey ages
        reshape2::melt(data[[i]]$UseSrvAgeComps) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Survey Ages', "Seas", Seas, "Fleet", Fleet)),

        # fishery lengths
        reshape2::melt(data[[i]]$UseFishLenComps) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Fishery Lengths', "Seas", Seas, "Fleet", Fleet)),

        # fishery ages
        reshape2::melt(data[[i]]$UseFishAgeComps) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Fishery Ages', "Seas", Seas, "Fleet", Fleet)),

        # fishery catches
        reshape2::melt(data[[i]]$UseCatch) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Fishery Catch', "Seas", Seas, "Fleet", Fleet)),

        # fishery indices
        reshape2::melt(data[[i]]$UseFishIdx) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Fishery Index', "Seas", Seas, "Fleet", Fleet)),

        # survey indices
        reshape2::melt(data[[i]]$UseSrvIdx) %>%
          dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4) %>%
          dplyr::mutate(Type = paste('Survey Index', "Seas", Seas, "Fleet", Fleet))
      )

    # Add tagging if used
    if(any(data[[i]]$use_conv_fish_tagging == 1)) {
      tag_df <- reshape2::melt(use_tag_indicator) %>%
        dplyr::rename(Region = Var1, Year = Var2, Seas = Var3) %>%
        dplyr::mutate(Type = paste('Tagging', "Seas", Seas), Fleet = NA)
      data_plot_df <- dplyr::bind_rows(data_plot_df, tag_df)
    }

    # Population-specific data indicators
    pop_plot_df <- data.frame()

    if(any(data[[i]]$UseFishAgeComps_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseFishAgeComps_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Fishery Ages', "Seas", Seas, "Fleet", Fleet)))
    }
    if(any(data[[i]]$UseFishLenComps_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseFishLenComps_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Fishery Lengths', "Seas", Seas, "Fleet", Fleet)))
    }
    if(any(data[[i]]$UseFishIdx_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseFishIdx_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Fishery Index', "Seas", Seas, "Fleet", Fleet)))
    }
    if(any(data[[i]]$UseSrvAgeComps_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseSrvAgeComps_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Survey Ages', "Seas", Seas, "Fleet", Fleet)))
    }
    if(any(data[[i]]$UseSrvLenComps_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseSrvLenComps_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Survey Lengths', "Seas", Seas, "Fleet", Fleet)))
    }
    if(any(data[[i]]$UseSrvIdx_pop == 1)) {
      pop_plot_df <- dplyr::bind_rows(pop_plot_df,
                                      reshape2::melt(data[[i]]$UseSrvIdx_pop) %>%
                                        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
                                        dplyr::mutate(Type = paste('Pop Survey Index', "Seas", Seas, "Fleet", Fleet)))
    }

    if(nrow(pop_plot_df) > 0) {
      pop_plot_df <- pop_plot_df %>% dplyr::select(-Pop)
      data_plot_df <- dplyr::bind_rows(data_plot_df, pop_plot_df)
    }

    # Remove data not fitted to
    data_plot_df <- data_plot_df %>%
      dplyr::filter(value != 0) %>%
      dplyr::mutate(Region = paste("Region", Region),
                    Model = model_names[i])

    data_plot_all_df <- rbind(data_plot_all_df, data_plot_df)
  } # end i loop

  data_plot <- ggplot2::ggplot(data_plot_all_df,
                               ggplot2::aes(x = Year, y = Type, fill = Type)) +
    ggplot2::geom_point(size = 3, shape = 21, color = 'black', alpha = 0.8) +
    ggplot2::facet_grid(Model ~ Region) +
    theme_sablefish() +
    ggplot2::theme(legend.position = 'none') +
    ggplot2::labs(x = 'Year', y = '')

  return(data_plot)

} # end function

# Fit Diagnostics -----------------------------------------------------------

#' Plot negative log likelihood components across models
#'
#' Plots and tabulates the negative log likelihood (nLL) components of one or more SPoRC
#' models. Likelihood weights in the data list are applied first, so values are each
#' component's contribution to the joint nLL, and components equal to zero are left out.
#' For a model with random effects, the total shown is the marginal nLL (\code{Marginal
#' nLL}) rather than \code{jnLL}, and the Laplace term (marginal minus \code{jnLL}) is shown
#' with the other components.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}),
#'   used for the likelihood weights (\code{Wt_Catch}, \code{Wt_F}, \code{Wt_Rec},
#'   \code{Wt_Init_Rec}, \code{Wt_Tagging}, \code{Wt_SrvIdx}, \code{Wt_FishIdx}, and the
#'   population-specific catch and index weights).
#' @param rep List of length \code{n_models} of SPoRC report lists. Use \code{obj$rep} from
#'   \code{\link{fit_model}}, since the marginal nLL and Laplace term are added there and
#'   are not in \code{obj$report()}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used for the facets.
#'
#' @return An unnamed list of two elements:
#'   \enumerate{
#'     \item A bar chart (\code{ggplot}) of each nLL component, faceted by model and colored
#'       by type (prior, penalty, catch, index, age, length, tagging, and the total)
#'     \item A table (\code{ggdraw}) of the same values, with one row per model and one
#'       column per component. \code{NULL} when \code{gridExtra} or \code{cowplot} is not
#'       installed
#'   }
#'
#' @export get_nLL_plot
#' @family Model Diagnostics
#'
#' @examples
#' \dontrun{
#'   out <- get_nLL_plot(
#'     data        = list(data1, data2),
#'     rep         = list(rep1, rep2),
#'     model_names = c("Base", "Sensitivity")
#'   )
#'   out[[1]]  # bar chart
#'   out[[2]]  # table
#' }
get_nLL_plot <- function(data,
                         rep,
                         model_names
                         ) {


  nLL_all_df <- data.frame() # empty dataframe
  for(i in seq_along(rep)) {

    # with random effects the fit minimizes the marginal, so show that as the total instead of jnLL at the mode
    if(is.null(rep[[i]]$marginal_nLL)) {
      total_nLL <- safe_extract(rep[[i]], "jnLL") # joint negative log likelihood
      total_name <- "jnLL"
      total_type <- 'jnLL'
    } else {
      total_nLL <- rep[[i]]$marginal_nLL # marginal negative log likelihood from fit_model
      total_name <- "Marginal nLL"
      total_type <- 'Marginal'
    } # end if random effects

    # nLL values
    nLL_df <- data.frame(

      value = c(total_nLL,
                safe_extract(rep[[i]], "laplace_nLL"), # zero without random effects, so dropped below
                safe_extract(rep[[i]], "h_nLL"),
                safe_extract(rep[[i]], "R0_nLL"),
                safe_extract(rep[[i]], "M_nLL"),
                safe_extract(rep[[i]], "rec_region_prop_nLL"),
                sum(data[[i]]$Wt_Rec * safe_extract(rep[[i]], "Rec_nLL")),
                safe_extract(rep[[i]], "sel_nLL"),
                sum(data[[i]]$Wt_Tagging * safe_extract(rep[[i]], "conv_fish_tag_nLL")),
                sum(data[[i]]$Wt_Catch * safe_extract(rep[[i]], "Catch_nLL")),
                sum(data[[i]]$Wt_F * safe_extract(rep[[i]], "Fmort_nLL")),
                safe_extract(rep[[i]], "srv_q_nLL"),
                safe_extract(rep[[i]], "fish_q_nLL"),
                sum(data[[i]]$Wt_SrvIdx * safe_extract(rep[[i]], "SrvIdx_nLL")),
                safe_extract(rep[[i]], "TagRep_nLL"),
                sum(data[[i]]$Wt_FishIdx * safe_extract(rep[[i]], "FishIdx_nLL")),
                sum(safe_extract(data[[i]], "Wt_Init_Rec") * safe_extract(rep[[i]], "Init_Rec_nLL")),
                sum(safe_extract(rep[[i]], "Init_Sex_nLL")),
                sum(safe_extract(rep[[i]], "Rec_level_nLL")),
                sum(safe_extract(rep[[i]], "SR_pen_nLL")),
                safe_extract(rep[[i]], "Movement_nLL"),
                sum(safe_extract(rep[[i]], "SrvAgeComps_nLL")),
                sum(safe_extract(rep[[i]], "FishAgeComps_nLL")),
                sum(safe_extract(rep[[i]], "SrvLenComps_nLL")),
                sum(safe_extract(rep[[i]], "FishLenComps_nLL")),
                # population-specific
                sum(data[[i]]$Wt_Catch_pop    * safe_extract(rep[[i]], "Catch_pop_nLL")),
                sum(data[[i]]$Wt_FishIdx_pop   * safe_extract(rep[[i]], "FishIdx_pop_nLL")),
                sum(data[[i]]$Wt_SrvIdx_pop    * safe_extract(rep[[i]], "SrvIdx_pop_nLL")),
                sum(safe_extract(rep[[i]], "FishAgeComps_pop_nLL")),
                sum(safe_extract(rep[[i]], "FishLenComps_pop_nLL")),
                sum(safe_extract(rep[[i]], "SrvAgeComps_pop_nLL")),
                sum(safe_extract(rep[[i]], "SrvLenComps_pop_nLL"))),

      name = c(total_name, "Laplace Term", "Steepness Prior", "R0 Prior", "M Prior", "Recruitment Prop Prior", "Recruitment Penalty",
               "Selectivity Penalty", "Conventional Tagging nLL", "Catch nLL", "Fishing Mortality Penalty",
               "Survey Q Prior and Penalty", "Fishery Q Prior and Penalty", "Survey Index nLL", "Tag Reporting Prior",
               "Fishery Index nLL", "Initial Age Penalty", "Initial Age Sex Tie", "Recruitment Level Penalty",
               "Stock-Recruit Penalty", "Movement Prior",
               "Survey Age nLL", "Fishery Age nLL", "Survey Length nLL", "Fishery Length nLL",
               "Pop Catch nLL", "Pop Fishery Index nLL", "Pop Survey Index nLL",
               "Pop Fishery Age nLL", "Pop Fishery Length nLL",
               "Pop Survey Age nLL", "Pop Survey Length nLL"),

      type = c(total_type, 'Laplace', 'Prior', "Prior", "Prior", "Prior", "Penalty", "Penalty", "Tagging",
               "Catch", "Penalty", "Prior", "Prior", "Index",
               "Prior", "Index", "Penalty", "Penalty", "Penalty", "Penalty", "Prior", "Age",
               "Age", "Length", "Length",
               "Catch", "Index", "Index",
               "Age", "Length", "Age", "Length"),

      Model = model_names[i]
    )
    nLL_all_df <- rbind(nLL_all_df, nLL_df)
  } # end i loop

  nLL_plot <- ggplot2::ggplot(nLL_all_df %>% dplyr::filter(value != 0),
                              ggplot2::aes(x = name, y = value, fill = type)) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(~Model) +
    theme_sablefish() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 0.5)) +
    ggplot2::labs(x = 'Likelihood Component', y = 'Likelihood', fill = 'Type')


  # get nLL table
  nLL_table <- nLL_all_df %>%
    dplyr::select(-type) %>%
    dplyr::filter(value != 0) %>%  # remove zeros
    tidyr::pivot_wider(names_from = name, values_from = value)

  # draw the table only when the suggested table packages are installed
  table_plot1 <- NULL
  if(requireNamespace("gridExtra", quietly = TRUE) && requireNamespace("cowplot", quietly = TRUE)) {
    table_plot <- grid::grid.grabExpr(gridExtra::grid.table(nLL_table))
    table_plot1 <- cowplot::ggdraw() + cowplot::draw_grob(table_plot)
  } else {
    message("Install gridExtra and cowplot to draw the nLL table.")
  }

  return(list(nLL_plot, table_plot1))

} # end function

#' Plot index fits across models
#'
#' Plots observed survey and fishery indices (points with 95\% confidence intervals)
#' against the predicted indices of one or more SPoRC models (lines colored by model).
#' Years where the observed index is zero are left out.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}).
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}). The
#'   observed and predicted indices are extracted with \code{\link{get_idx_fits}}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legend.
#'
#' @return A \code{ggplot} object faceted by index and region.
#'
#' @export get_idx_fits_plot
#' @family Model Diagnostics
#'
#' @examples
#' \dontrun{
#'   get_idx_fits_plot(
#'     data        = list(data1, data2),
#'     rep         = list(rep1, rep2),
#'     model_names = c("Base", "Sensitivity")
#'   )
#' }
get_idx_fits_plot <- function(data,
                              rep,
                              model_names
                              ) {

  idx_fits_all <- data.frame()
  # get index fits data
  for(i in seq_along(rep)) {
    idx_fits <- get_idx_fits(data = data[[i]], rep = rep[[i]], year_labs = data[[i]]$years) %>%
      dplyr::mutate(Model = model_names[i])
    idx_fits_all <- rbind(idx_fits_all, idx_fits) # bind
  } # end i loop

  # Plot index fits
  idx_fit_plot <- ggplot2::ggplot() +
    ggplot2::geom_line(idx_fits_all %>% dplyr::filter(obs != 0),
                       mapping = ggplot2::aes(x = Year, y = value, color = factor(Model)), linewidth = 1.3) +
    ggplot2::geom_pointrange(idx_fits_all %>% dplyr::filter(obs != 0),
                             mapping = ggplot2::aes(x = Year, y = obs, ymin = lci, ymax = uci), color = 'black') +
    ggplot2::labs(x = "Year", y = 'Index', color = 'Model') +
    theme_sablefish() +
    ggplot2::coord_cartesian(ylim = c(0,NA)) +
    ggplot2::facet_grid(Category ~ Region, scales = 'free_y')

  return(idx_fit_plot)

} # end function

#' Plot at-age observation fits across models
#'
#' Plots observed at-age data (points with 95\% intervals) against the predicted values of
#' one or more SPoRC models (lines colored by model), faceted by age, and by fleet, region
#' and sex. Intervals use the standard deviation each fleet was fit with, and are lognormal
#' or normal following the fleet's likelihood.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}),
#'   used for the at-age observations and their \code{Use*} indicators.
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}), used
#'   for the predicted at-age values and their standard deviations.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legend.
#' @param data_source At-age data source to plot (default = \code{"CatchAA"}). Options:
#'   \itemize{
#'     \item \code{"CatchAA"}: Retained catch at age
#'     \item \code{"DiscardAA"}: Discards at age
#'     \item \code{"SrvIdxAA"}: Survey index at age
#'   }
#'
#' @return A \code{ggplot} object, or \code{NULL} when no model fits that data source.
#'
#' @export
#' @family Plotting
get_at_age_fits_plot <- function(data, rep, model_names, data_source = "CatchAA") {

  valid <- c("CatchAA", "DiscardAA", "SrvIdxAA")
  if(!data_source %in% valid) stop("data source must be one of: ", paste(valid, collapse = ", "))

  obs_data_field <- paste0("Obs", data_source)
  use_data_field <- paste0("Use", data_source)

  pred_report_field <- paste0("Pred", data_source)
  sigma_report_field <- switch(
    data_source,
    CatchAA = "ln_sigmaCAA",
    DiscardAA = "ln_sigmaDAA",
    SrvIdxAA = "ln_sigmaSrvIdxAA"
  )

  rows <- list()
  for(i in seq_along(rep)) {
    use_arr <- data[[i]][[use_data_field]]
    if(is.null(use_arr) || !any(use_arr == 1)) next

    fit_cells <- which(use_arr == 1)
    idx <- arrayInd(fit_cells, dim(use_arr))          # region, year, season, age, sex, fleet
    fleet <- idx[, 6]

    # the standard deviation comes from the fleet's own error setting, so the intervals shown are the
    # ones the likelihood used
    extra <- exp(rep[[i]][[sigma_report_field]])[cbind(idx[, 4], idx[, 5], fleet)]
    form <- data[[i]][[paste0(data_source, "_sigma_form")]]
    se <- data[[i]][[paste0(obs_data_field, "_SE")]]
    sigma <- extra
    if(!is.null(form) && !is.null(se)) {
      for(f in unique(fleet)) {
        fleet_rows <- fleet == f
        if(form[f] != 0) sigma[fleet_rows] <- at_age_obs_sd(se[fit_cells][fleet_rows], extra[fleet_rows], form[f])
      } # end f loop
    }

    # a data source summed over regions or sexes is stored in the first slot, so labeling that slot
    # with a region or sex would be wrong. the setting can differ between years, so read it per row
    aa_type <- data[[i]][[paste0(data_source, "_Type")]]
    if(is.null(aa_type)) {
      code <- rep(3, length(fleet))
    } else if(is.null(dim(aa_type))) {
      code <- aa_type[fleet]
    } else {
      code <- aa_type[cbind(idx[, 2], fleet)]
    }
    split <- at_age_split(code)

    # observed ages take the model's age labels when the two sets coincide, else their observed bin number
    n_obs_ages <- dim(use_arr)[4]
    age_labels <- if(n_obs_ages == length(data[[i]]$ages)) data[[i]]$ages else seq_len(n_obs_ages)

    like <- data[[i]][[paste0(data_source, "_LikeType")]]
    rows[[length(rows) + 1]] <- data.frame(
      Year = data[[i]]$years[idx[, 2]],
      Season = idx[, 3],
      Region = ifelse(split$region, paste("Region", idx[, 1]), "All regions"),
      Age = age_labels[idx[, 4]],
      Sex = ifelse(split$sex, paste("Sex", idx[, 5]), "All sexes"),
      Fleet = fleet,
      Obs = data[[i]][[obs_data_field]][fit_cells],
      Pred = rep[[i]][[pred_report_field]][fit_cells],
      sigma = sigma,
      lognormal = if(is.null(like)) TRUE else like[fleet] == 0,
      Model = model_names[i]
    )
  } # end i loop

  if(length(rows) == 0) return(NULL)
  df <- do.call(rbind, rows)
  df$lwr <- ifelse(df$lognormal, df$Obs * exp(-1.96 * df$sigma), df$Obs - 1.96 * df$sigma)
  df$upr <- ifelse(df$lognormal, df$Obs * exp(1.96 * df$sigma), df$Obs + 1.96 * df$sigma)

  return(ggplot2::ggplot(df, ggplot2::aes(x = Year)) +
           ggplot2::geom_pointrange(ggplot2::aes(y = Obs, ymin = lwr, ymax = upr), size = 0.2, color = "gray40") +
           ggplot2::geom_line(ggplot2::aes(y = Pred, color = Model), linewidth = 0.7) +
           ggplot2::facet_grid(Age ~ Fleet + Region + Sex, scales = "free_y",
                               labeller = ggplot2::labeller(Age = function(x) paste("Age", x),
                                                            Fleet = function(x) paste("Fleet", x))) +
           ggplot2::labs(x = "Year", y = data_source, color = NULL) +
           ggplot2::theme_bw(base_size = 11) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank()))

} # end function

#' Plot catch and discard fits across models
#'
#' Plots observed catch and discards (points with 95\% lognormal intervals) against the
#' predicted values of one or more SPoRC models (lines colored by model), for both the
#' pooled and population-specific series. Pooled predictions are summed across populations,
#' and years where the observation is zero are left out.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}),
#'   used for the observed catch and discards (\code{ObsCatch}, \code{ObsDiscard} and their
#'   \code{_pop} forms) and their weights (\code{Wt_Catch}, \code{Wt_Discard}, etc.), which
#'   scale the interval widths.
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}), used
#'   for \code{PredCatch}, \code{PredDiscard} and their \code{_pop} forms
#'   \code{[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]}, and for
#'   \code{ln_sigmaC} and \code{ln_sigmaC_pop}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legend.
#'
#' @return An unnamed list of four \code{ggplot} objects:
#'   \enumerate{
#'     \item Pooled catch fits, faceted by season and fleet, and by region
#'     \item Population-specific catch fits, faceted by population, season and fleet, and
#'       by region
#'     \item Pooled discard fits
#'     \item Population-specific discard fits
#'   }
#'   An element is \code{NULL} when its data source is not used (\code{UseCatch},
#'   \code{UseCatch_pop}, \code{UseDiscard} or \code{UseDiscard_pop} has no 1s in the first
#'   model).
#'
#' @export get_catch_fits_plot
#' @family Model Diagnostics
get_catch_fits_plot <- function(data,
                                rep,
                                model_names
                                ) {

  # Plot catch fits
  catch_fit_rg_plot <- if(any(data[[1]]$UseCatch == 1)) {

    catch_fits_rg_all <- data.frame()

    # get catch fits data
    for(i in seq_along(rep)) {

      # Get catch fits
      catch_fits <- reshape2::melt(rep[[i]]$PredCatch) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
        dplyr::group_by(Region, Year, Seas, Fleet) %>%
        dplyr::summarize(value = sum(value)) %>%
        dplyr::ungroup() %>%
        dplyr::left_join(
          reshape2::melt(data[[i]]$ObsCatch) %>%
            dplyr::left_join(reshape2::melt(exp(rep[[i]]$ln_sigmaC) / data[[i]]$Wt_Catch) %>%
                               dplyr::rename(se = value),
                             by = c("Var1", "Var2", "Var3", "Var4")) %>%
            dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4, obs = value),
          by = c("Region", "Year", "Seas", "Fleet")
        ) %>%
        dplyr::mutate(Model = model_names[i],
                      Region = paste('Region', Region),
                      Seas = paste("Seas", Seas),
                      Fleet = paste('Fleet', Fleet),
                      Seas_Fleet = paste(Seas, Fleet))

      catch_fits_rg_all <- rbind(catch_fits_rg_all, catch_fits) # bind

    } # end i loop

     ggplot2::ggplot() +
      ggplot2::geom_line(catch_fits_rg_all %>% dplyr::filter(obs != 0),
                         mapping = ggplot2::aes(x = Year, y = value, color = factor(Model)), linewidth = 1.3) +
      ggplot2::geom_pointrange(catch_fits_rg_all %>% dplyr::filter(obs != 0),
                               mapping = ggplot2::aes(x = Year, y = obs, ymin = exp(log(obs) - 1.96 * se),
                                                      ymax = exp(log(obs) + 1.96 * se)), color = 'black') +
      ggplot2::labs(x = "Year", y = 'Catch', color = 'Model') +
      theme_sablefish() +
      ggplot2::coord_cartesian(ylim = c(0,NA)) +
      ggplot2::facet_grid(Seas_Fleet ~ Region, scales = 'free_y')
  } else NULL

  # Plot discards fits
  discard_fit_rg_plot <- if(any(data[[1]]$UseDiscard == 1)) {

    discard_fits_rg_all <- data.frame()

    # get discard fits data
    for(i in seq_along(rep)) {

      # Get discard fits
      discard_fits <- reshape2::melt(rep[[i]]$PredDiscard) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
        dplyr::group_by(Region, Year, Seas, Fleet) %>%
        dplyr::summarize(value = sum(value)) %>%
        dplyr::ungroup() %>%
        dplyr::left_join(
          reshape2::melt(data[[i]]$ObsDiscard) %>%
            dplyr::left_join(reshape2::melt(exp(rep[[i]]$ln_sigmaC) / data[[i]]$Wt_Discard) %>%
                               dplyr::rename(se = value),
                             by = c("Var1", "Var2", "Var3", "Var4")) %>%
            dplyr::rename(Region = Var1, Year = Var2, Seas = Var3, Fleet = Var4, obs = value),
          by = c("Region", "Year", "Seas", "Fleet")
        ) %>%
        dplyr::mutate(Model = model_names[i],
                      Region = paste('Region', Region),
                      Seas = paste("Seas", Seas),
                      Fleet = paste('Fleet', Fleet),
                      Seas_Fleet = paste(Seas, Fleet))

      discard_fits_rg_all <- rbind(discard_fits_rg_all, discard_fits) # bind

    } # end i loop

    ggplot2::ggplot() +
      ggplot2::geom_line(discard_fits_rg_all %>% dplyr::filter(obs != 0),
                         mapping = ggplot2::aes(x = Year, y = value, color = factor(Model)), linewidth = 1.3) +
      ggplot2::geom_pointrange(discard_fits_rg_all %>% dplyr::filter(obs != 0),
                               mapping = ggplot2::aes(x = Year, y = obs, ymin = exp(log(obs) - 1.96 * se),
                                                      ymax = exp(log(obs) + 1.96 * se)), color = 'black') +
      ggplot2::labs(x = "Year", y = 'Discard', color = 'Model') +
      theme_sablefish() +
      ggplot2::coord_cartesian(ylim = c(0,NA)) +
      ggplot2::facet_grid(Seas_Fleet ~ Region, scales = 'free_y')
  } else NULL

  catch_fit_pop_plot <- if(any(data[[1]]$UseCatch_pop == 1)) {

    catch_fits_pop_all <- data.frame()

    # get catch fits data
    for(i in seq_along(rep)) {

      # Get catch fits
      catch_fits <- reshape2::melt(rep[[i]]$PredCatch) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
        dplyr::left_join(
          reshape2::melt(data[[i]]$ObsCatch_pop) %>%
            dplyr::left_join(reshape2::melt(exp(rep[[i]]$ln_sigmaC_pop) / data[[i]]$Wt_Catch_pop) %>%
                               dplyr::rename(se = value),
                             by = c("Var1", "Var2", "Var3", "Var4", "Var5")) %>%
            dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5, obs = value),
          by = c("Pop", "Region", "Year", "Seas", "Fleet")
        ) %>%
        dplyr::mutate(Model = model_names[i],
                      Pop = paste('Pop', Pop),
                      Region = paste('Region', Region),
                      Seas = paste("Seas", Seas),
                      Fleet = paste('Fleet', Fleet),
                      Pop_Seas_Fleet = paste(Pop, Seas, Fleet))

      catch_fits_pop_all <- rbind(catch_fits_pop_all, catch_fits) # bind
    } # end i loop

    ggplot2::ggplot() +
      ggplot2::geom_line(catch_fits_pop_all %>% dplyr::filter(obs != 0),
                         mapping = ggplot2::aes(x = Year, y = value, color = factor(Model)), linewidth = 1.3) +
      ggplot2::geom_pointrange(catch_fits_pop_all %>% dplyr::filter(obs != 0),
                               mapping = ggplot2::aes(x = Year, y = obs, ymin = exp(log(obs) - 1.96 * se),
                                                      ymax = exp(log(obs) + 1.96 * se)), color = 'black') +
      ggplot2::labs(x = "Year", y = 'Population-Specific Catch', color = 'Model') +
      theme_sablefish() +
      ggplot2::coord_cartesian(ylim = c(0,NA)) +
      ggplot2::facet_grid(Pop_Seas_Fleet ~ Region, scales = 'free_y')
  } else NULL

  discard_fit_pop_plot <- if(any(data[[1]]$UseDiscard_pop == 1)) {

    discard_fits_pop_all <- data.frame()

    # get discard fits data
    for(i in seq_along(rep)) {

      # Get discard fits
      discard_fits <- reshape2::melt(rep[[i]]$PredDiscard) %>%
        dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5) %>%
        dplyr::left_join(
          reshape2::melt(data[[i]]$ObsDiscard_pop) %>%
            dplyr::left_join(reshape2::melt(exp(rep[[i]]$ln_sigmaC_pop) / data[[i]]$Wt_Discard_pop) %>%
                               dplyr::rename(se = value),
                             by = c("Var1", "Var2", "Var3", "Var4", "Var5")) %>%
            dplyr::rename(Pop = Var1, Region = Var2, Year = Var3, Seas = Var4, Fleet = Var5, obs = value),
          by = c("Pop", "Region", "Year", "Seas", "Fleet")
        ) %>%
        dplyr::mutate(Model = model_names[i],
                      Pop = paste('Pop', Pop),
                      Region = paste('Region', Region),
                      Seas = paste("Seas", Seas),
                      Fleet = paste('Fleet', Fleet),
                      Pop_Seas_Fleet = paste(Pop, Seas, Fleet))

      discard_fits_pop_all <- rbind(discard_fits_pop_all, discard_fits) # bind
    } # end i loop

    ggplot2::ggplot() +
      ggplot2::geom_line(discard_fits_pop_all %>% dplyr::filter(obs != 0),
                         mapping = ggplot2::aes(x = Year, y = value, color = factor(Model)), linewidth = 1.3) +
      ggplot2::geom_pointrange(discard_fits_pop_all %>% dplyr::filter(obs != 0),
                               mapping = ggplot2::aes(x = Year, y = obs, ymin = exp(log(obs) - 1.96 * se),
                                                      ymax = exp(log(obs) + 1.96 * se)), color = 'black') +
      ggplot2::labs(x = "Year", y = 'Population-Specific Discard', color = 'Model') +
      theme_sablefish() +
      ggplot2::coord_cartesian(ylim = c(0,NA)) +
      ggplot2::facet_grid(Pop_Seas_Fleet ~ Region, scales = 'free_y')
  } else NULL

  return(list(catch_fit_rg_plot, catch_fit_pop_plot, discard_fit_rg_plot, discard_fit_pop_plot))

} # end function


# Retrospective -------------------------------------------------------------

#' Plot a retrospective analysis
#'
#' Plots the relative difference of each peel from the full-data model (with Mohn's
#' rho), the SSB and recruitment estimates of each peel, and a squid plot of recruitment by
#' cohort. Calling \code{plot()} on the output of \code{\link{do_retrospective}} gives the
#' same plots.
#'
#' @param retro_output Data frame from \code{\link{do_retrospective}}, with columns
#'   \code{Year}, \code{value}, \code{peel}, \code{Type} (\code{"SSB"} or
#'   \code{"Recruitment"}), \code{Pop} and \code{Region}. \code{peel = 0} is the full-data
#'   model, and rows with \code{value = 0} are left out.
#' @param Rec_Age Age at recruitment (required), used to get the cohort of each recruitment
#'   estimate (\code{Year - Rec_Age}) for the squid plot.
#'
#' @return An unnamed list of three \code{ggplot} objects:
#'   \enumerate{
#'     \item Relative difference of each peel from the full-data model (from
#'       \code{\link{get_retrospective_relative_difference}}), with the terminal year of
#'       each peel shown as a point and Mohn's rho (the mean relative difference in those
#'       terminal years) written on each panel
#'     \item SSB and recruitment of each peel, with the full-data model as a dashed black
#'       line
#'     \item Squid plot of recruitment for the 10 most recent cohorts, against the years
#'       since each cohort was last estimated
#'   }
#'
#' @export get_retrospective_plot
#' @family Model Diagnostics
#'
#' @examples
#' \dontrun{
#'   retro <- do_retrospective(
#'     n_retro        = 7,
#'     data           = data,
#'     parameters     = parameters,
#'     mapping        = mapping,
#'     random         = NULL,
#'     do_par         = TRUE,
#'     n_cores        = 7,
#'     do_francis     = FALSE,
#'     n_francis_iter = NULL
#'   )
#'   plots <- get_retrospective_plot(retro, Rec_Age = 2)
#'   plots[[1]]  # relative difference + Mohn's rho
#'   plots[[2]]  # absolute trajectories
#'   plots[[3]]  # squid plot
#' }
get_retrospective_plot <- function(retro_output, Rec_Age) {

  # Get relative differences
  ret_df <- get_retrospective_relative_difference(retro_output)
  ret_df <- ret_df %>% dplyr::filter(!is.nan(rd)) # remove 0s

  # some quick naming
  retro_output <- retro_output %>%
    dplyr::mutate(Pop = paste('Pop', Pop),
                  Region = paste('Region', Region)) %>%
    dplyr::filter(value != 0)

  # Get mohns rho (mean relative difference for a given terminal year peel to terminal year estimates)
  mohns_rho <- ret_df %>%
    dplyr::filter(peel == (max(Year) - Year)) %>%
    dplyr::group_by(Type, Pop, Region) %>%
    dplyr::summarize(rho = mean(rd))

  # get retrospective plot
  retro_plot <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 1.3) +
    ggplot2::geom_line(ret_df,
                       mapping = ggplot2::aes(x = Year, y = rd, group = as.numeric(peel), color = as.numeric(peel)), linewidth = 1.3) +
    ggplot2::geom_point(
      ret_df %>% dplyr::filter(peel == max(Year) - Year),
      mapping = ggplot2::aes(x = Year, y = rd, group = as.numeric(peel), fill = as.numeric(peel)),
      shape = 21,
      size = 6
    ) +
    ggplot2::geom_text(
      mohns_rho,
      mapping = ggplot2::aes(x = -Inf, y = Inf, label = paste("Mohns Rho:", round(rho, 4))),
      hjust = -0.3,
      vjust = 3,
      size = 5
    ) +
    ggplot2::guides(color = ggplot2::guide_colorbar(barwidth = 15, barheight = 1.3)) +
    ggplot2::labs(
      x = 'Year',
      y = 'Relative Difference from Terminal Year',
      color = 'Retrospective Year',
      fill = 'Retrospective Year'
    ) +
    ggplot2::scale_color_viridis_c() +
    ggplot2::scale_fill_viridis_c() +
    ggplot2::facet_grid(Region ~ Type + Pop, scales = 'free') +
    theme_sablefish() +
    ggplot2::theme(legend.position = 'top')

  # get absolute retro plot
  abs_retro_plot <- ggplot2::ggplot() +
    ggplot2::geom_line(
      retro_output %>% dplyr::filter(peel != 0),
      mapping = ggplot2::aes(x = Year, y = value, group = peel, color = peel),
      linewidth = 1
    ) +
    ggplot2::geom_line(
      retro_output %>% dplyr::filter(peel == 0),
      mapping = ggplot2::aes(x = Year, y = value),
      linetype = 2,
      linewidth = 1
    ) +
    ggplot2::scale_color_viridis_c() +
    ggplot2::coord_cartesian(ylim = c(0, NA)) +
    ggplot2::facet_wrap(Region ~ Type + Pop, scales = 'free_y') +
    theme_sablefish() +
    ggplot2::labs(x = 'Year', y = 'Value', color = 'Peel')

  # get squid plot
  squid_plot <- retro_output %>%
    dplyr::mutate(
      Year = Year,
      terminal = max(retro_output$Year) - peel,
      cohort = Year - Rec_Age,
      years_est = terminal - Year
    ) %>%
    dplyr::filter(Type == 'Recruitment', cohort %in% seq(max(retro_output$Year) - 10, max(retro_output$Year), 1), terminal != Year) %>%
    ggplot2::ggplot(ggplot2::aes(x = years_est - 1, y = value, group = Year, color = factor(cohort))) +
    ggplot2::geom_line(linewidth = 1.3) +
    ggplot2::geom_point(size = 4) +
    ggplot2::facet_grid(Pop ~ Region, scales = 'free') +
    ggplot2::theme_bw(base_size = 15) +
    ggplot2::labs(
      x = 'Years since cohort was last estimated',
      y = 'Recruitment (millions)',
      color = 'Cohort'
    )

  return(list(retro_plot, abs_retro_plot, squid_plot))

} # end function

# Convenience Wrappers ------------------------------------------------------

#' Plot all basic quantities to a PDF
#'
#' Runs \code{\link{get_biological_plot}}, \code{\link{get_data_fitted_plot}},
#' \code{\link{get_ts_plot}}, \code{\link{get_selex_plot}} and
#' \code{\link{get_nLL_plot}} with their defaults, and writes every plot to a single PDF
#' (\code{plot_results.pdf}, 25 by 13 inches per page).
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}).
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}).
#' @param sd_rep List of length \code{n_models} of SPoRC sdreport objects
#'   (\code{RTMB::sdreport(obj)}), used for the confidence intervals in
#'   \code{\link{get_ts_plot}}.
#' @param model_names Character vector of length \code{n_models} with a name for each model,
#'   used in the legends and facets.
#' @param out_path Folder that \code{plot_results.pdf} is written to (required).
#'
#' @return Called for its side effect of writing \code{plot_results.pdf} to \code{out_path}.
#'
#' @export plot_all_basic
#' @family Plotting
#'
#' @examples
#' \dontrun{
#'   plot_all_basic(
#'     data        = list(data1, data2),
#'     rep         = list(rep1, rep2),
#'     sd_rep      = list(sd_rep1, sd_rep2),
#'     model_names = c("Base", "Sensitivity"),
#'     out_path    = here::here()
#'   )
#' }
plot_all_basic <- function(data,
                           rep,
                           sd_rep,
                           model_names,
                           out_path) {

  # file.path() drops a NULL, so an absent out_path leaves pdf() with a zero-length file name
  # and it writes a file called NA into the working directory
  if(length(out_path) != 1 || is.na(out_path)) {
    stop("out_path must be a single directory for plot_results.pdf to be written into, but was ",
         if(length(out_path) == 0) "empty" else paste(out_path, collapse = ", "), ".")
  }

  grDevices::pdf(file.path(out_path, "plot_results.pdf"), width = 25, height = 13)
  print(get_biological_plot(data = data, rep = rep, model_names = model_names))
  print(get_data_fitted_plot(data = data, model_names = model_names))
  print(get_ts_plot(rep = rep, sd_rep = sd_rep, model_names = model_names))
  print(get_selex_plot(rep = rep, model_names = model_names))
  print(get_nLL_plot(data = data, rep = rep, model_names = model_names))
  return(grDevices::dev.off())

} # end function

#' Get key quantities from a short projection
#'
#' Computes reference points and runs a short deterministic projection for each model,
#' giving terminal spawning biomass, catch advice and stock status by model and region, as
#' a data frame and a table plot. Note that these quantities are approximate and are not
#' catch advice. Stochastic projections should use \code{\link{Do_Population_Projection}}
#' directly.
#'
#' @param data List of length \code{n_models} of SPoRC data lists (\code{input_list$data}).
#' @param rep List of length \code{n_models} of SPoRC report lists (\code{obj$rep}).
#' @param reference_points_opt Named list of arguments passed to
#'   \code{\link{Get_Reference_Points}} (required). Must include \code{SPR_x} (which can be
#'   \code{NULL} for MSY reference points), \code{sex_ratio_f}, \code{calc_rec_st_yr},
#'   \code{rec_age}, \code{type} and \code{what}, and can include \code{calc_rec_yrs},
#'   \code{t_spawn} and \code{is_discard_fleet}. Mean recruitment in the projection uses the
#'   same recruitment years.
#' @param proj_model_opt Named list of projection settings (required). Must include:
#'   \itemize{
#'     \item \code{n_proj_yrs}: Number of projection years
#'     \item \code{n_avg_yrs}: Number of terminal years that demographic inputs are averaged
#'       over, for the reference points and for the projection (which keeps them constant)
#'     \item \code{HCR_function}: Harvest control rule, a function with arguments \code{x},
#'       \code{frp} and \code{brp} (see \code{\link{Do_Population_Projection}})
#'     \item \code{recruitment_opt}: \code{"mean_rec"}, \code{"bh_rec"},
#'       \code{"ricker_rec"}, \code{"zero"} or \code{"inv_gauss"}. \code{"inv_gauss"} gives
#'       a warning, since only one projection is run
#'     \item \code{fmort_opt}: \code{"HCR"} (control rule applied to SSB in each region),
#'       \code{"HCR_global"} (applied to SSB summed across regions, for global reference
#'       points) or \code{"Input"} (F reference point in every year, without the control
#'       rule)
#'   }
#'   It can also include the options of \code{\link{Setup_Mod_Projection}}, so that these
#'   quantities match a projection inside the model:
#'   \itemize{
#'     \item \code{rec_opt}: Recruitment in the projection (default = \code{"mean"}, no
#'       deviations). \code{"propagate"} uses the projected deviations of the fit, and
#'       \code{"terminal"} repeats the terminal year's recruitment (or its deviation from the
#'       curve under \code{"bh_rec"} and \code{"ricker_rec"}). Both require \code{pars}
#'     \item \code{sel_opt}: Fishery and retention selectivity (default = \code{"average"},
#'       the mean of the last \code{n_avg_yrs} years). \code{"propagate"} uses the projected
#'       selectivity of the fit (\code{n_proj_yrs_devs} in \code{\link{Setup_Mod_Dim}})
#'     \item \code{move_opt}: Movement (default = \code{"average"}). \code{"propagate"} uses
#'       the projected movement of the fit
#'     \item \code{growth_opt}: Weight-at-age (default = \code{"average"}).
#'       \code{"propagate"} uses the projected growth of the fit, and requires weight-at-age
#'       from a growth model (and \code{pars} under \code{growth_tv_type = "cohort"})
#'     \item \code{naa_opt}: Numbers at age under a state-space model (default =
#'       \code{"terminal"}, no process error in the projection). \code{"propagate"} uses the
#'       projected process errors of the fit, and requires \code{pars}
#'     \item \code{F_constraint}: Catch cap or stability limit from
#'       \code{\link{catch_cap}} or \code{\link{catch_stability}}, or a list of these
#'       applied in order (default = none)
#'   }
#' @param model_names Character vector of length \code{n_models} with a name for each model.
#' @param pars List of length \code{n_models} of fitted parameter lists
#'   (\code{obj$env$parList()}) (default = \code{NULL}). Required when \code{rec_opt} is
#'   \code{"propagate"} or \code{"terminal"}, \code{naa_opt = "propagate"}, or
#'   \code{growth_opt = "propagate"} under \code{growth_tv_type = "cohort"}.
#'
#' @return An unnamed list of two elements:
#'   \enumerate{
#'     \item A data frame with one row per model and region, and columns \code{Model},
#'       \code{Region}, \code{Terminal_SSB}, \code{Terminal_SSB0} (dynamic unfished SSB),
#'       \code{Terminal_F}, \code{Catch_Advice} (catch in the second projection year),
#'       \code{B_Ref_Pt}, \code{F_Ref_Pt}, \code{B_over_B_Ref}, \code{B_over_DynB_Ref} and
#'       \code{F_over_F_Ref}
#'     \item A table (\code{ggdraw}) of the same values, or \code{NULL} when
#'       \code{gridExtra} or \code{cowplot} is not installed
#'   }
#'
#' @seealso \code{\link{Get_Reference_Points}},
#'   \code{\link{Do_Population_Projection}}
#'
#' @export get_key_quants
#' @family Reference Points and Projections
#'
#' @examples
#' \dontrun{
#'   reference_points_opt <- list(
#'     SPR_x          = 0.4,
#'     sex_ratio_f    = array(0.5, dim = c(n_pop, n_regions)),
#'     calc_rec_st_yr = 20,
#'     rec_age        = 2,
#'     type           = "multi_region",
#'     what           = "global_SPR"
#'   )
#'
#'   proj_model_opt <- list(
#'     n_proj_yrs      = 2,
#'     n_avg_yrs       = 1,
#'     HCR_function    = function(x, frp, brp, alpha = 0.05) {
#'       stock_status <- x / brp
#'       if (stock_status >= 1)                            frp
#'       else if (stock_status > alpha) frp * (stock_status - alpha) / (1 - alpha)
#'       else                                              0
#'     },
#'     recruitment_opt = "mean_rec",
#'     fmort_opt       = "HCR_global"
#'   )
#'
#'   out <- get_key_quants(
#'     data                  = list(mlt_rg_sable_data),
#'     rep                   = list(mlt_rg_sable_rep),
#'     reference_points_opt  = reference_points_opt,
#'     proj_model_opt        = proj_model_opt,
#'     model_names           = "Model 1"
#'   )
#'
#'   out[[1]]  # key quantities data frame
#'   out[[2]]  # table plot
#' }
get_key_quants <- function(data,
                           rep,
                           reference_points_opt,
                           proj_model_opt,
                           model_names,
                           pars = NULL
) {

  # old reports have no season dim
  for(i in seq_along(rep)) {
    rep[[i]]$natmort <- expand_natmort_seasons(rep[[i]]$natmort, data[[i]]$n_seas)
  } # end i loop

  # required elements for reference points opt
  required <- c("SPR_x", "sex_ratio_f", "calc_rec_st_yr", "rec_age", "type", "what") # t_spawn left out reads data$t_spawn
  missing <- setdiff(required, names(reference_points_opt))

  # check to see if reference points opt has all of the required elements
  if(length(missing) > 0) {
    stop("`reference_points_opt` is missing the following required elements: ",
         paste(missing, collapse = ", "),
         ". It should include all of the following: ",
         paste(required, collapse = ", "), ".")
  }

  # required elements for catch projections opt
  required <- c("n_proj_yrs", "HCR_function", "recruitment_opt", "fmort_opt", "n_avg_yrs")
  missing <- setdiff(required, names(proj_model_opt))

  # check to see if reference points opt has all of the required elements
  if(length(missing) > 0) {
    stop("`proj_model_opt` is missing the following required elements: ",
         paste(missing, collapse = ", "),
         ". It should include all of the following: ",
         paste(required, collapse = ", "), ".")
  }

  if(proj_model_opt$n_proj_yrs < 2) stop("proj_model_opt$n_proj_yrs should be at least 2, since the first year is the terminal year and catch advice is for the second.")

  if(proj_model_opt$recruitment_opt == 'inv_gauss') {
    warning("Recruitment during the projection period is set to 'inv_gauss', but only a single simulation will be run. This is likely inappropriate. Consider using an alternative recruitment option such as zero, mean_rec, or bh_rec.")
  }

  # choices for what the fit projected itself, named as in Setup_Mod_Projection. the defaults are what this
  # function always did, which is averages over the terminal years, mean recruitment, the terminal state advanced
  rec_opt <- if(is.null(proj_model_opt$rec_opt)) "mean" else proj_model_opt$rec_opt
  sel_opt <- if(is.null(proj_model_opt$sel_opt)) "average" else proj_model_opt$sel_opt
  move_opt <- if(is.null(proj_model_opt$move_opt)) "average" else proj_model_opt$move_opt
  growth_opt <- if(is.null(proj_model_opt$growth_opt)) "average" else proj_model_opt$growth_opt
  naa_opt <- if(is.null(proj_model_opt$naa_opt)) "terminal" else proj_model_opt$naa_opt
  F_constraint <- proj_model_opt$F_constraint
  if(!rec_opt %in% c("mean", "propagate", "terminal")) stop("proj_model_opt$rec_opt should be 'mean', 'propagate' or 'terminal'")
  if(!sel_opt %in% c("average", "propagate")) stop("proj_model_opt$sel_opt should be 'average' or 'propagate'")
  if(!move_opt %in% c("average", "propagate")) stop("proj_model_opt$move_opt should be 'average' or 'propagate'")
  if(!growth_opt %in% c("average", "propagate")) stop("proj_model_opt$growth_opt should be 'average' or 'propagate'")
  if(!naa_opt %in% c("terminal", "propagate")) stop("proj_model_opt$naa_opt should be 'terminal' or 'propagate'")
  if((rec_opt != "mean" || naa_opt == "propagate") && (is.null(pars) || length(pars) != length(rep))) {
    stop("rec_opt = 'propagate' or 'terminal' and naa_opt = 'propagate' read the fit's deviations: give pars, a list with one parameter list per model, as fit$env$parList() returns.")
  }

  # the terminal year then the years the fit projected itself, for a process set to propagate
  past_years <- function(arr, yr_dim, n_yrs, n_proj_yrs, opt_name) {
    if(is.null(arr) || dim(arr)[yr_dim] < n_yrs + n_proj_yrs - 1) {
      stop(opt_name, " = 'propagate', but the fit holds ", if(is.null(arr)) 0 else dim(arr)[yr_dim] - n_yrs,
           " years past the terminal year and the projection needs ", n_proj_yrs - 1,
           ". Set n_proj_yrs_devs in Setup_Mod_Dim, or use 'average'.")
    }
    idx <- rep(list(TRUE), length(dim(arr)))
    idx[[yr_dim]] <- n_yrs + 0:(n_proj_yrs - 1)
    return(do.call("[", c(list(arr), idx, list(drop = FALSE))))
  }

  # containers
  ref_pts <- list()
  key_quants_df <- data.frame()

  for(i in seq_along(rep)) {

    # this model's data, report and sizes
    data_i <- data[[i]]
    rep_i <- rep[[i]]
    n_pop <- data_i$n_pop
    n_regions <- data_i$n_regions
    n_seas <- data_i$n_seas
    n_ages <- length(data_i$ages)
    n_sexes <- data_i$n_sexes
    n_fish_fleets <- data_i$n_fish_fleets
    n_yrs <- length(data_i$years)
    if(proj_model_opt$n_avg_yrs < 1 || proj_model_opt$n_avg_yrs > n_yrs) stop("proj_model_opt$n_avg_yrs should be between 1 and the number of model years (", n_yrs, ").")

    # get reference points
    tmp_ref_pts <- Get_Reference_Points(data = data_i,
                                        rep = rep_i,
                                        SPR_x = reference_points_opt$SPR_x,
                                        t_spawn = reference_points_opt$t_spawn,
                                        sex_ratio_f = reference_points_opt$sex_ratio_f,
                                        calc_rec_st_yr = reference_points_opt$calc_rec_st_yr,
                                        rec_age = reference_points_opt$rec_age,
                                        calc_rec_yrs = reference_points_opt$calc_rec_yrs,
                                        type = reference_points_opt$type,
                                        what = reference_points_opt$what,
                                        n_avg_yrs = proj_model_opt$n_avg_yrs, # the years the projection averages over
                                        is_discard_fleet = if(is.null(reference_points_opt$is_discard_fleet)) array(0, dim = n_fish_fleets) else reference_points_opt$is_discard_fleet
    )

    # input into list
    ref_pts[[i]] <- tmp_ref_pts

    # do population project to get catch advice
    n_proj_yrs <- proj_model_opt$n_proj_yrs # number of projection years

    # terminal estimates
    terminal_NAA <-  array(rep_i$NAA[,,n_yrs,,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)) # terminal NAA
    terminal_NAA0 <-  array(rep_i$NAA0[,,n_yrs,,,], dim = c(n_pop, n_regions, n_seas, n_ages, n_sexes)) # terminal NAA
    terminal_F <- array(rep_i$Fmort[,n_yrs,,], dim = c(n_regions, n_seas, n_fish_fleets)) # terminal F
    rec_yrs <- reference_points_opt$calc_rec_yrs # same recruitment years the reference points average over
    if(is.null(rec_yrs)) rec_yrs <- reference_points_opt$calc_rec_st_yr:(n_yrs - reference_points_opt$rec_age)
    recruitment <- array(rep_i$Rec[,,rec_yrs], dim = c(n_pop, n_regions, length(rec_yrs))) # recruitment

    # years to average the demographics over
    n_avg_yrs <- proj_model_opt$n_avg_yrs
    avg_yrs <- (n_yrs - n_avg_yrs + 1):n_yrs

    # growth followed by cohort, which the projection builds year by year from its own numbers at age
    cohort_growth <- NULL
    propagate_waa <- growth_opt == "propagate"
    propagate_sel <- sel_opt == "propagate" && (isTRUE(data_i$fish_selex_type == 1) || isTRUE(data_i$ret_selex_type == 1)) # only selectivity by length reads it
    if(isTRUE(data_i$growth_model != 0 && data_i$growth_tv_type == 1) && (propagate_waa || propagate_sel)) {
      if(is.null(pars) || length(pars) != length(rep)) stop("Growth followed by cohort is projected from the fit's parameters: give pars, a list with one parameter list per model, as fit$env$parList() returns.")
      cohort_growth <- get_proj_cohort_growth(n_yrs = n_yrs,
                                              n_proj_yrs = n_proj_yrs,
                                              n_fish_fleets = n_fish_fleets,
                                              n_srv_fleets = data_i$n_srv_fleets,
                                              propagate_waa = propagate_waa,
                                              propagate_sel = propagate_sel,
                                              growth_args = match_model_args(Get_Growth_Year, data_i, pars[[i]]),
                                              L_beg = rep_i$L_beg,
                                              NAA_bef = rep_i$NAA_bef,
                                              fish_sel = rep_i$fish_sel,
                                              ret_sel = rep_i$ret_sel,
                                              fish_sel_l = rep_i$fish_sel_l,
                                              ret_sel_l = rep_i$ret_sel_l,
                                              fish_selex_type = data_i$fish_selex_type,
                                              ret_selex_type = data_i$ret_selex_type,
                                              fish_waa_selected = data_i$fish_waa_selected,
                                              fish_sel_zero_ages = data_i$fish_sel_zero_ages)
    }

    # spawning and fishery weight at age, from the report when a growth model derives them, else the data
    WAA_src <- if(is.null(rep_i$WAA)) data_i$WAA else rep_i$WAA
    WAA_fish_src <- if(is.null(rep_i$WAA_fish)) data_i$WAA_fish else rep_i$WAA_fish
    if(growth_opt == "propagate" && is.null(cohort_growth)) {
      if(is.null(rep_i$WAA)) {
        stop("growth_opt = 'propagate' needs weight at age derived by a growth model, which this report does not hold. Use 'average'.")
      }
      WAA <- past_years(WAA_src, 3, n_yrs, n_proj_yrs, "growth_opt")
      WAA_fish <- past_years(WAA_fish_src, 3, n_yrs, n_proj_yrs, "growth_opt")
    } else {
      WAA <- average_proj_years(WAA_src, 3, avg_yrs, n_yrs, n_proj_yrs)
      WAA_fish <- average_proj_years(WAA_fish_src, 3, avg_yrs, n_yrs, n_proj_yrs)
    }
    MatAA <- average_proj_years(data_i$MatAA, 3, avg_yrs, n_yrs, n_proj_yrs) # maturity at age
    natmort <- average_proj_years(rep_i$natmort, 3, avg_yrs, n_yrs, n_proj_yrs) # natural mortality

    # fishery and retention selectivity, and the terminal year's discard mortality, as the model has them
    ret_sel_src <- if(is.null(rep_i$ret_sel)) array(1, dim = dim(rep_i$fish_sel)) else rep_i$ret_sel # full retention when the report predates it
    if(sel_opt == "propagate") {
      fish_sel <- past_years(rep_i$fish_sel, 3, n_yrs, n_proj_yrs, "sel_opt")
      ret_sel <- past_years(ret_sel_src, 3, n_yrs, n_proj_yrs, "sel_opt")
    } else {
      fish_sel <- average_proj_years(rep_i$fish_sel, 3, avg_yrs, n_yrs, n_proj_yrs)
      ret_sel <- average_proj_years(ret_sel_src, 3, avg_yrs, n_yrs, n_proj_yrs)
    }

    # split of F by season and fleet and discard mortality, as each region was last fished
    Fmort <- array(rep_i$Fmort[,1:n_yrs,,], dim = c(n_regions, n_yrs, n_seas, n_fish_fleets))
    dmr <- if(is.null(rep_i$dmr)) NULL else array(rep_i$dmr[,1:n_yrs,,], dim = dim(Fmort)) # none when the report predates it
    last_fished <- get_F_split(Fmort, dmr = dmr)
    F_split <- last_fished$F_split
    dmr_terminal <- last_fished$dmr

    # movement, averaged over the terminal years or the years the fit projected it. the movement / mortality
    # sequencing follows the fitted model, and under continuous movement the generator is averaged on the rate
    # scale, since mean(expm(Q)) != expm(mean(Q))
    proj_move_timing <- if(is.null(data_i$move_timing)) 0 else data_i$move_timing
    proj_expm_nsub <- if(is.null(data_i$move_expm_nsub)) 0 else data_i$move_expm_nsub
    proj_steps <- proj_move_timing == 2 && !is.null(rep_i$Mrate_step) && !is.null(data_i$move_step_dat) # seasons split into steps
    proj_Mrate_step <- NULL
    if(move_opt == "propagate") {
      Movement <- past_years(rep_i$Movement, 4, n_yrs, n_proj_yrs, "move_opt")
      proj_Mrate <- if(proj_move_timing == 2) past_years(rep_i$Mrate, 4, n_yrs, n_proj_yrs, "move_opt") else NULL
      if(proj_steps) proj_Mrate_step <- past_years(rep_i$Mrate_step, 4, n_yrs, n_proj_yrs, "move_opt")
    } else {
      Movement <- average_proj_years(rep_i$Movement, 4, avg_yrs, n_yrs, n_proj_yrs)
      proj_Mrate <- if(proj_move_timing == 2) average_proj_years(rep_i$Mrate, 4, avg_yrs, n_yrs, n_proj_yrs) else NULL
      if(proj_steps) proj_Mrate_step <- average_proj_years(rep_i$Mrate_step, 4, avg_yrs, n_yrs, n_proj_yrs) # each step's rates the same way
    }
    stray_rate <- average_proj_years(rep_i$stray_rate, 2, avg_yrs, n_yrs, n_proj_yrs)
    sexratio <- average_proj_years(rep_i$sexratio, 3, avg_yrs, n_yrs, n_proj_yrs)

    # spawning movement onto the natal grounds, which the projection reads with more than one population
    sgl_seas_spawning_movement <- NULL
    if(!is.null(rep_i$sgl_seas_spawning_movement)) {
      sgl_seas_spawning_movement <- average_proj_years(rep_i$sgl_seas_spawning_movement, 4, avg_yrs, n_yrs, n_proj_yrs)
    }

    # recruitment relative to its mean, either none, the fit's projected deviations or the terminal year's recruitment
    rec_devs <- NULL
    if(rec_opt != "mean") {
      n_dev_yrs <- dim(pars[[i]]$ln_RecDevs)[3]
      if(rec_opt == "propagate" && n_dev_yrs < n_yrs + n_proj_yrs - 1) {
        stop("rec_opt = 'propagate' needs the fit's recruitment deviations over ", n_proj_yrs - 1,
             " years past the terminal year, but it has ", n_dev_yrs - n_yrs,
             ". Set n_proj_yrs_devs in Setup_Mod_Dim, or use 'mean' or 'terminal'.")
      }
      rec_devs <- get_proj_rec_devs(rec_opt = if(rec_opt == "propagate") 1 else 3,
                                    n_proj_yrs = n_proj_yrs,
                                    rec_yrs = rec_yrs,
                                    Rec = rep_i$Rec,
                                    bias_ramp = rep_i$bias_ramp,
                                    dsem_margvar_grid = rep_i$dsem_margvar_grid,
                                    data = data_i,
                                    pars = pars[[i]],
                                    on_curve = proj_model_opt$recruitment_opt %in% c("bh_rec", "ricker_rec"))
    }

    # the state's projected innovations where a state-space fit has them, over the years it projected the state,
    # with none after, as in the fit's own projection
    naa_devs <- NULL
    if(naa_opt == "propagate") naa_devs <- get_proj_naa_devs(naa_opt = 1, n_proj_yrs = n_proj_yrs, data = data_i, pars = pars[[i]])

    # Now, set up inputs for reference points
    f_ref_pt = array(tmp_ref_pts$f_ref_pt, dim = c(n_regions, n_proj_yrs))
    b_ref_pt = array(tmp_ref_pts$b_ref_pt, dim = c(n_pop, n_regions, n_proj_yrs))

    # stock-recruit options when projecting under a curve. Do_Population_Projection derives the
    # curve from recruitment_opt itself, so one option list serves both forms
    if(proj_model_opt$recruitment_opt %in% c('bh_rec', 'ricker_rec')) {
      # reference year for the biologicals behind unfished spawning biomass per recruit. must match
      # what the model was fitted with, or S0 and the whole curve shift
      sr_yr <- if(is.null(data_i$SR_ref_yr)) 1 else data_i$SR_ref_yr
      srr_opt <- list(
        do_recruits_move = data_i$do_recruits_move,
        rec_dd = data_i$rec_dd,
        rec_lag = data_i$rec_lag,
        R0 = rep_i$R0,
        rec_region_prop = rep_i$rec_region_prop,
        h = rep_i$h_trans,
        SSB = rep_i$SSB,

        # Demographics for unfished SSB, taken at SR_ref_yr
        WAA = array(WAA_src[,,sr_yr,,,1,drop = FALSE], dim = c(n_pop, n_regions, n_seas, n_ages)), # the growth model's, if it gives the weights
        MatAA = array(data_i$MatAA[,,sr_yr,,,1,drop = FALSE], dim = c(n_pop, n_regions, n_seas, n_ages)) ,
        natmort = array(rep_i$natmort[,,sr_yr,,,1,drop = FALSE], dim = c(n_pop, n_regions, n_seas, n_ages)),
        sgl_seas_spawning_movement = array(rep_i$sgl_seas_spawning_movement[,,,sr_yr,,1], dim = c(n_pop, n_regions, n_regions, n_ages)),
        Movement = array(rep_i$Movement[,,,sr_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)),
        # Instantaneous rates matched to Movement above, needed by the SPR routines
        # behind Beverton-Holt when movement is continuous
        Mrate = if(proj_move_timing == 2) array(rep_i$Mrate[,,,sr_yr,,,1], dim = c(n_pop, n_regions, n_regions, n_seas, n_ages)) else NULL,
        move_steps = if(proj_steps) list(seas = data_i$move_step_dat$seas, len = data_i$move_step_dat$len, # the steps and their rates, if seasons are split
                                         Mrate = array(rep_i$Mrate_step[,,,sr_yr,,,1], dim = c(n_pop, n_regions, n_regions, nrow(data_i$move_step_dat), n_ages))) else NULL,
        stray_rate = array(rep_i$stray_rate[,sr_yr], dim = n_pop),
        stray_rate_yrs = rep_i$stray_rate,
        rec_seas_prop = avg_rec_seas_prop(rep_i$rec_seas_prop, sr_yr), # seasonal proportions in the year of the curve
        sex_ratio_f = array(if(n_sexes == 1) 0.5 else rep_i$sexratio[,,sr_yr,1], dim = c(n_pop, n_regions)),
        # unfished spawning biomass per recruit is taken at zero F, so the fleet arrays only need the right shape
        fish_sel = array(rep_i$fish_sel[,,sr_yr,,,1,], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
        ret_sel = array(ret_sel_src[,,sr_yr,,,1,], dim = c(n_pop, n_regions, n_seas, n_ages, n_fish_fleets)),
        dmr = array(0, dim = c(n_regions, n_seas, n_fish_fleets)),
        init_F = array(0, dim = c(n_regions, n_seas, n_fish_fleets))
      )
    } else {
      srr_opt <- NULL
    }

    # do population projection
    out_proj <- Do_Population_Projection(n_proj_yrs = n_proj_yrs, # Number of projection years
                                         n_regions = n_regions, # number of regions
                                         n_ages = n_ages, # number of ages
                                         n_sexes = n_sexes, # number of sexes
                                         n_pop = n_pop, # number of populations
                                         n_seas = n_seas, # number of seasons
                                         seasdur = data_i$seasdur, # seasonal duration
                                         rec_seas_prop = avg_rec_seas_prop(rep_i$rec_seas_prop, avg_yrs), # recruitment seasonal proportion
                                         rec_settle_frac = data_i$rec_settle_frac, # when in the season recruits settle
                                         rec_dd = data_i$rec_dd, # whether populations are on one stock-recruit curve
                                         spawn_seas = data_i$spawn_seas, # spawning season
                                         natal_region = data_i$natal_region, # natal regions
                                         stray_rate = stray_rate, # stray rate
                                         t_spawn = data_i$t_spawn, # spawn timing
                                         sexratio = sexratio, # sex ratio for recruitment
                                         n_fish_fleets = n_fish_fleets, # number of fishery fleets
                                         do_recruits_move = data_i$do_recruits_move, # whether recruits move
                                         recruitment = recruitment, # recruitment values to use for mean recruitment
                                         terminal_NAA = terminal_NAA, # terminal numbers at age
                                         terminal_NAA0 = terminal_NAA0, # terminal unfished numbers at age
                                         terminal_F = terminal_F, # terminal F
                                         natmort = natmort, # natural mortality values to use in projection
                                         WAA = WAA, # spawning weight at age values to use in projection
                                         WAA_fish = WAA_fish, # fishery weight at age to use in projection
                                         MatAA = MatAA, # maturity at age values to use in projection
                                         fish_sel = fish_sel, # fishery selectivity values to use in projection
                                         ret_sel = ret_sel, # retention selectivity, the model's
                                         dmr = dmr_terminal, # discard mortality, as each region was last fished
                                         Movement = Movement, # movement values
                                         sgl_seas_spawning_movement = sgl_seas_spawning_movement, # spawning movement onto natal grounds
                                         use_spawning_movement = data_i$use_spawning_movement, # whether that movement applies
                                         f_ref_pt = f_ref_pt, # fishery reference points
                                         b_ref_pt = b_ref_pt, # biological reference points
                                         HCR_function = proj_model_opt$HCR_function, # HCR function
                                         recruitment_opt = proj_model_opt$recruitment_opt, # recruitment assumption
                                         fmort_opt = proj_model_opt$fmort_opt, # Fishing mortality in projection years (whether input or HCR)
                                         srr_opt = srr_opt, # beverton holt projection options
                                         rec_devs = rec_devs, # the fit's projected recruitment deviations, when propagated
                                         naa_devs = naa_devs, # the state's projected innovations, when propagated
                                         F_constraint = F_constraint, # catch cap or stability band, when given
                                         F_split = F_split, # by season and fleet
                                         cohort_growth = cohort_growth, # growth followed by cohort, when propagated
                                         move_timing = proj_move_timing, # movement / mortality sequencing
                                         expm_nsub = proj_expm_nsub, # exact or implicit matrix exponential
                                         Mrate = proj_Mrate, # instantaneous rates (continuous movement only)
                                         move_steps = if(proj_steps) list(seas = data_i$move_step_dat$seas, len = data_i$move_step_dat$len, Mrate = proj_Mrate_step) # the steps and their rates, if seasons are split
    )

    # extract out quantities and store
    key_quants_tmp <- data.frame(Model = model_names[i],
                                 Region = 1:n_regions,
                                 Terminal_SSB = round(apply(out_proj$proj_SSB[,,1, drop = FALSE], 2, sum), 5),
                                 Terminal_SSB0 = round(apply(out_proj$proj_Dynamic_SSB0[,,1, drop = FALSE], 2, sum), 5),
                                 Terminal_F = rowSums(terminal_F),
                                 # sum across fleets, season, and populations
                                 Catch_Advice = round(apply(out_proj$proj_Catch[,,2,,,drop = FALSE], 2, sum), 5),
                                 B_Ref_Pt = apply(tmp_ref_pts$b_ref_pt, 2, sum),
                                 F_Ref_Pt = round(tmp_ref_pts$f_ref_pt, 5),
                                 B_over_B_Ref = round(apply(out_proj$proj_SSB[,,1, drop = FALSE], 2, sum) / apply(tmp_ref_pts$b_ref_pt, 2, sum), 5),
                                 B_over_DynB_Ref = round(apply(out_proj$proj_SSB[,,1, drop = FALSE], 2, sum) /
                                                           apply(out_proj$proj_Dynamic_SSB0[,,1, drop = FALSE], 2, sum), 5),
                                 F_over_F_Ref = round(rowSums(terminal_F) / tmp_ref_pts$f_ref_pt, 5)
    )

    key_quants_df <- rbind(key_quants_df, key_quants_tmp)

  } # end i

  # output table, drawn only when the suggested table packages are installed
  table_plot1 <- NULL
  if(requireNamespace("gridExtra", quietly = TRUE) && requireNamespace("cowplot", quietly = TRUE)) {
    table_plot <- grid::grid.grabExpr(gridExtra::grid.table(key_quants_df))
    table_plot1 <- cowplot::ggdraw() + cowplot::draw_grob(table_plot)
  } else {
    message("Install gridExtra and cowplot to draw the key quantities table.")
  }

  return(list(key_quants_df, table_plot1))

} # end function
#' ggplot2 theme for SPoRC plots
#'
#' The \code{ggplot2} theme used by the SPoRC plotting functions, which is
#' \code{theme_bw()} with larger text and the legend at the top.
#'
#' @return A \code{ggplot2} theme object.
#'
#' @import ggplot2
#' @export theme_sablefish
#' @family Plotting
theme_sablefish <- function() {

   return(ggplot2::theme_bw() +
           ggplot2::theme(legend.position = "top",
                          strip.text = ggplot2::element_text(size = 17),
                          title = ggplot2::element_text(size = 21, color = 'black'),
                          axis.text = ggplot2::element_text(size = 15, color = "black"),
                          axis.title = ggplot2::element_text(size = 17, color = 'black'),
                          legend.text = ggplot2::element_text(size = 15, color = "black"),
                          legend.title = ggplot2::element_text(size = 17, color = 'black')))

} # end function
