# Stage 1 of 3: model setup
#
# The generated half of the options documentation. t_model_options.Rmd says why a setting exists;
# this reads the package itself and lists every setting there is.

#' Find the package's Rd database
#'
#' Reads the help pages of the installed package. When these cannot be read (e.g., under
#' \code{pkgload::load_all}), the package source folder is used instead, searching up to
#' five folders above the working directory.
#'
#' @return A named list of parsed Rd pages, empty when none can be found.
#'
#' @keywords internal
rd_database <- function() {

  db <- tryCatch(tools::Rd_db("SPoRC"), error = function(e) NULL)
  if(!is.null(db) && length(db) > 0) return(db)

  dir <- normalizePath(getwd(), mustWork = FALSE)
  for(i in seq_len(5)) {
    if(file.exists(file.path(dir, "DESCRIPTION")) && dir.exists(file.path(dir, "man"))) {
      db <- tryCatch(tools::Rd_db(dir = dir), error = function(e) NULL)
      if(!is.null(db)) return(db)
    }
    parent <- dirname(dir)
    if(identical(parent, dir)) break
    dir <- parent
  } # end i loop
  return(list())

} # end function

#' Read argument descriptions from a help page
#'
#' Reads the arguments section of a function's Rd page. An item that documents several
#' arguments at once (e.g., \code{"a,b,c"}) gives the same text to each argument.
#'
#' @param topic Function name.
#' @param db Rd database, from \code{\link[tools]{Rd_db}}.
#'
#' @return Named character vector of descriptions, empty when the topic is not found.
#'
#' @keywords internal
rd_argument_text <- function(topic, db) {

  key <- paste0(topic, ".Rd")
  if(!key %in% names(db)) return(character(0))
  topic_rd <- db[[key]]

  # find the arguments section
  arguments_idx <- c()
  for(i in seq_along(topic_rd)) {
    if(identical(attr(topic_rd[[i]], "Rd_tag"), "\\arguments")) arguments_idx <- c(arguments_idx, i)
  } # end i loop
  if(length(arguments_idx) == 0) return(character(0))
  arguments_section <- topic_rd[[arguments_idx[1]]]

  # an Rd entry is a nested list of text, so this pastes all of it together
  flat <- function(x) paste(rapply(x, as.character, how = "unlist"), collapse = "")

  out <- character(0)
  for(arg_item in arguments_section) {
    if(!identical(attr(arg_item, "Rd_tag"), "\\item")) next # text between the arguments
    if(length(arg_item) < 2) next
    names_i <- trimws(strsplit(trimws(flat(arg_item[[1]])), ",")[[1]])
    text_i <- gsub("[[:space:]]+", " ", trimws(flat(arg_item[[2]])))
    for(arg_name in names_i[nzchar(names_i)]) {
      out[arg_name] <- text_i
    } # end arg_name loop
  } # end arg_item loop
  return(out)

} # end function

#' List every argument of the model setup functions
#'
#' Builds a table of every argument of the \code{Setup_Mod_*} functions (except
#' \code{input_list} and \code{verbose}), with its default and the description from its
#' help page. This table is used to generate the option reference vignette
#' (\code{ta_option_reference}).
#'
#' @param stages Character vector of setup functions to include (default = every
#'   \code{Setup_Mod_*} function, in the order a model is set up).
#' @param guide Path to the options vignette (e.g., \code{"t_model_options.Rmd"}), used to
#'   flag which arguments it mentions (default = \code{NULL}, no check).
#'
#' @return A data frame with one row per argument and columns \code{stage},
#'   \code{argument}, \code{default} (\code{"required"} when there is none),
#'   \code{description} and \code{in_guide} (\code{NA} when \code{guide} is not given).
#'
#' @examples
#' \dontrun{
#' ref <- option_reference()
#' subset(ref, stage == "Tagging")
#' }
#'
#' @export
option_reference <- function(stages = c("Setup_Mod_Dim", "Setup_Mod_Rec", "Setup_Mod_Biologicals", "Setup_Mod_Movement",
                                        "Setup_Mod_Tagging", "Setup_Mod_Catch_and_F", "Setup_Mod_FishIdx_and_Comps",
                                        "Setup_Mod_SrvIdx_and_Comps", "Setup_Mod_Fishsel_and_Q", "Setup_Mod_Srvsel_and_Q",
                                        "Setup_Mod_DSEM", "Setup_Mod_Weighting", "Setup_Mod_Projection"),
                             guide = NULL) {

  db <- rd_database()

  guide_text <- if(!is.null(guide) && file.exists(guide)) {
    paste(readLines(guide, warn = FALSE), collapse = "\n")
  } else NA

  out <- NULL
  for(stage in stages) {

    # get the function's arguments
    stage_formals <- tryCatch(formals(get(stage, envir = asNamespace("SPoRC"))), error = function(e) NULL)
    if(is.null(stage_formals)) next
    arg_names <- setdiff(names(stage_formals), c("input_list", "...", "verbose"))
    if(length(arg_names) == 0) next
    arg_text <- rd_argument_text(stage, db) # descriptions from the help page

    # default, description and whether the guide mentions each argument
    default <- rep("required", length(arg_names))
    description <- rep("", length(arg_names))
    in_guide <- rep(NA, length(arg_names))
    for(i in seq_along(arg_names)) {
      tmp_default <- tryCatch(paste(deparse(stage_formals[[arg_names[i]]]), collapse = " "), error = function(e) "")
      if(nzchar(tmp_default)) default[i] <- tmp_default # empty when there is no default
      if(arg_names[i] %in% names(arg_text)) description[i] <- arg_text[[arg_names[i]]]
      if(!is.na(guide_text)) in_guide[i] <- grepl(arg_names[i], guide_text, fixed = TRUE)
    } # end i loop

    tmp_stage <- data.frame(
      stage = sub("^Setup_Mod_", "", stage),
      argument = arg_names,
      default = default,
      description = description,
      in_guide = in_guide,
      stringsAsFactors = FALSE
    )
    out <- rbind(out, tmp_stage)

  } # end stage loop

  return(out[order(match(out$stage, sub("^Setup_Mod_", "", stages))), ])

} # end function
